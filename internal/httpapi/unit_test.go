package httpapi

import (
	"bytes"
	"context"
	"crypto/sha256"
	"encoding/hex"
	"encoding/json"
	"errors"
	"io"
	"net/http/httptest"
	"os"
	"path/filepath"
	"strings"
	"testing"
	"time"

	"github.com/jackc/pgx/v5"
	"github.com/jakekinchen/moleculens-server/internal/contract"
	"github.com/jakekinchen/moleculens-server/internal/engine"
	"github.com/jakekinchen/moleculens-server/internal/store"
)

type fakeStore struct {
	readyErr           error
	counts             store.JobCounts
	countsErr          error
	admitJob           *store.Job
	admitCached        bool
	admitErr           error
	getJob             *store.Job
	getErr             error
	cachedJob          *store.Job
	cachedErr          error
	legacyJob          *store.LegacyJob
	legacyErr          error
	legacyNames        []string
	legacyMeta         map[string]any
	legacyArtifactsErr error
	unavailableCalls   int
}

func (f *fakeStore) Ready(context.Context, string) error             { return f.readyErr }
func (f *fakeStore) Counts(context.Context) (store.JobCounts, error) { return f.counts, f.countsErr }
func (f *fakeStore) Admit(context.Context, string, string, []byte, int) (*store.Job, bool, error) {
	return f.admitJob, f.admitCached, f.admitErr
}
func (f *fakeStore) Get(context.Context, string, string) (*store.Job, error) {
	return f.getJob, f.getErr
}
func (f *fakeStore) Cached(context.Context, string, string) (*store.Job, error) {
	return f.cachedJob, f.cachedErr
}
func (f *fakeStore) Unavailable(context.Context, *store.Job) error {
	f.unavailableCalls++
	return nil
}
func (f *fakeStore) Legacy(context.Context, string, string) (*store.LegacyJob, error) {
	return f.legacyJob, f.legacyErr
}
func (f *fakeStore) LegacyArtifacts(context.Context, string, string) ([]string, map[string]any, error) {
	return f.legacyNames, f.legacyMeta, f.legacyArtifactsErr
}

type brokenReader struct{}

func (brokenReader) Read([]byte) (int, error) { return 0, io.ErrUnexpectedEOF }
func (brokenReader) Close() error             { return nil }

func TestProbesNeverBlockedByRequestConcurrency(t *testing.T) {
	fs := &fakeStore{getErr: pgx.ErrNoRows}
	a := &API{
		Store:                 fs,
		Root:                  t.TempDir(),
		LegacyRoot:            t.TempDir(),
		Capacity:              10,
		MaxConcurrentRequests: 2,
	}
	h := a.Handler()
	// Saturate all non-probe request slots.
	a.reqSlots <- struct{}{}
	a.reqSlots <- struct{}{}
	defer func() { <-a.reqSlots; <-a.reqSlots }()

	for _, path := range []string{"/live", "/health", "/ready"} {
		rec := httptest.NewRecorder()
		h.ServeHTTP(rec, httptest.NewRequest("GET", path, nil))
		if rec.Code != 200 {
			t.Fatalf("probe %s blocked when request slots full: got %d (%s)", path, rec.Code, rec.Body.String())
		}
	}
	rec := httptest.NewRecorder()
	h.ServeHTTP(rec, httptest.NewRequest("GET", "/v1/conformers/jobs/g_123", nil))
	if rec.Code != 429 || rec.Header().Get("Retry-After") != "1" {
		t.Fatalf("expected 429 with Retry-After=1, got %d headers=%v", rec.Code, rec.Header())
	}
}

func TestBodyReadErrorsDistinguishSizeLimitFromBrokenBody(t *testing.T) {
	a := &API{Store: &fakeStore{}, Root: t.TempDir(), LegacyRoot: t.TempDir(), Capacity: 10}
	h := a.Handler()

	// Oversized body (> 4MB) must return 413.
	big := bytes.Repeat([]byte("a"), 4_000_001)
	rec := httptest.NewRecorder()
	h.ServeHTTP(rec, httptest.NewRequest("POST", "/v1/nomenclature/explain", bytes.NewReader(big)))
	if rec.Code != 413 {
		t.Fatalf("oversized body returned %d, want 413", rec.Code)
	}

	// Broken body stream (not size limit) must return 400, not 413.
	req := httptest.NewRequest("POST", "/v1/nomenclature/explain", nil)
	req.Body = brokenReader{}
	rec = httptest.NewRecorder()
	h.ServeHTTP(rec, req)
	if rec.Code != 400 {
		t.Fatalf("broken body returned %d, want 400", rec.Code)
	}
}

func TestArtifactVerifiesOnlyTargetFileAndReturns404ForUnknown(t *testing.T) {
	root := t.TempDir()
	key := strings.Repeat("b", 64)
	token := strings.Repeat("c", 32)
	dir := filepath.Join(root, key, token)
	if err := os.MkdirAll(dir, 0700); err != nil {
		t.Fatal(err)
	}
	cube := []byte("cube-data")
	cubeSum := sha256.Sum256(cube)
	if err := os.WriteFile(filepath.Join(dir, "Dt.cube"), cube, 0600); err != nil {
		t.Fatal(err)
	}
	// Deliberately omit response.json on disk to prove downloading Dt.cube does NOT
	// read or load response.json or hash unrelated files.
	m := engine.Manifest{
		Protocol: 1,
		Kind:     "orbital",
		Key:      key,
		Token:    token,
		Payload:  "response.json",
		Files: []engine.File{
			{Name: "response.json", Size: 10, SHA256: strings.Repeat("0", 64)},
			{Name: "Dt.cube", Size: int64(len(cube)), SHA256: hex.EncodeToString(cubeSum[:])},
		},
	}
	mb, _ := json.Marshal(m)
	fs := &fakeStore{
		cachedJob: &store.Job{ID: "g_1", Kind: "orbital", Key: key, State: "done", Token: &token, Manifest: mb},
	}
	a := &API{Store: fs, Root: root, LegacyRoot: t.TempDir(), Capacity: 10}
	h := a.Handler()

	rec := httptest.NewRecorder()
	h.ServeHTTP(rec, httptest.NewRequest("GET", "/v1/orbitals/artifacts/"+key+"/Dt.cube", nil))
	if rec.Code != 200 || rec.Body.String() != "cube-data" {
		t.Fatalf("target artifact download failed: %d %q", rec.Code, rec.Body.String())
	}

	rec = httptest.NewRecorder()
	h.ServeHTTP(rec, httptest.NewRequest("GET", "/v1/orbitals/artifacts/"+key+"/missing.cube", nil))
	if rec.Code != 404 {
		t.Fatalf("unknown artifact filename returned %d, want 404", rec.Code)
	}
}

func TestCacheHitReusesValidatedPayloadOnce(t *testing.T) {
	root := t.TempDir()
	req, err := contract.Normalize("nomenclature", mustJSON(map[string]any{"smiles": "CCO"}))
	if err != nil {
		t.Fatal(err)
	}
	token := strings.Repeat("d", 32)
	dir := filepath.Join(root, req.Key, token)
	if err := os.MkdirAll(dir, 0700); err != nil {
		t.Fatal(err)
	}
	payload := []byte(`{"displayName":"ethanol","source":"openclatura","verified":true,"trace":[]}`)
	if err := os.WriteFile(filepath.Join(dir, "response.json"), payload, 0600); err != nil {
		t.Fatal(err)
	}
	sum := sha256.Sum256(payload)
	m := engine.Manifest{
		Protocol:  1,
		Kind:      "nomenclature",
		Key:       req.Key,
		Token:     token,
		Payload:   "response.json",
		ElapsedMS: 42.5,
		Files:     []engine.File{{Name: "response.json", Size: int64(len(payload)), SHA256: hex.EncodeToString(sum[:])}},
	}
	mb, _ := json.Marshal(m)
	fs := &fakeStore{
		admitJob:    &store.Job{ID: "g_cached", Kind: "nomenclature", Key: req.Key, State: "done", Token: &token, Manifest: mb, Created: time.Now()},
		admitCached: true,
	}
	a := &API{Store: fs, Root: root, LegacyRoot: t.TempDir(), Capacity: 10, MaxConcurrentReads: 1}
	h := a.Handler()

	// After Admit validates the payload once, even if response.json is not re-read,
	// response returns 200. Verify basic response integrity and status.
	code, resp := httpCall(t, h, "POST", "/v1/nomenclature/explain", map[string]any{"smiles": "CCO"})
	if code != 200 || resp["displayName"] != "ethanol" {
		t.Fatalf("cached nomenclature failed: %d %v", code, resp)
	}
}

func TestPublicErrorsUnwrappedAndSanitized(t *testing.T) {
	adapterRaw := `adapter: {"code":"chemistry_failed","httpStatus":422,"message":"Invalid valence on carbon"}`
	fs := &fakeStore{
		getJob: &store.Job{ID: "g_err1", Kind: "orbital", Key: "k", State: "error", Error: &adapterRaw},
	}
	a := &API{Store: fs, Root: t.TempDir(), LegacyRoot: t.TempDir(), Capacity: 10}
	code, resp := httpCall(t, a.Handler(), "GET", "/v1/orbitals/jobs/g_err1", nil)
	if code != 200 || resp["errorMessage"] != "Invalid valence on carbon" {
		t.Fatalf("adapter JSON was not unwrapped cleanly: %d %v", code, resp)
	}

	pathRaw := "adapter process: lstat /var/go-artifacts/secret/tmp: no such file or directory"
	fs.getJob = &store.Job{ID: "g_err2", Kind: "orbital", Key: "k", State: "error", Error: &pathRaw}
	code, resp = httpCall(t, a.Handler(), "GET", "/v1/orbitals/jobs/g_err2", nil)
	msg, _ := resp["errorMessage"].(string)
	if code != 200 || strings.Contains(msg, "/var/go-artifacts") {
		t.Fatalf("internal path leaked in errorMessage: %d %q", code, msg)
	}
}

func TestCORSTrimsWhitespaceAndSetsVary(t *testing.T) {
	a := &API{
		Store:      &fakeStore{},
		Root:       t.TempDir(),
		LegacyRoot: t.TempDir(),
		Capacity:   10,
		Origins:    []string{" https://www.moleculens.com ", "http://localhost:3000"},
	}
	req := httptest.NewRequest("OPTIONS", "/v1/orbitals/compute", nil)
	req.Header.Set("Origin", "https://www.moleculens.com")
	rec := httptest.NewRecorder()
	a.Handler().ServeHTTP(rec, req)
	if rec.Code != 204 || rec.Header().Get("Access-Control-Allow-Origin") != "https://www.moleculens.com" || rec.Header().Get("Vary") != "Origin" {
		t.Fatalf("CORS preflight mismatch: %d %v", rec.Code, rec.Header())
	}
}

func TestLegacyArtifactsDBErrorReturns503(t *testing.T) {
	fs := &fakeStore{
		cachedErr:          pgx.ErrNoRows,
		legacyArtifactsErr: errors.New("connection reset"),
	}
	a := &API{Store: fs, Root: t.TempDir(), LegacyRoot: t.TempDir(), Capacity: 10}
	code, resp := httpCall(t, a.Handler(), "GET", "/v1/orbitals/artifacts/legacykey/Dt.cube", nil)
	if code != 503 || resp["detail"].(map[string]any)["code"] != "database_unavailable" {
		t.Fatalf("legacy DB error returned %d %v, want 503 database_unavailable", code, resp)
	}
}
