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
	"sync/atomic"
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
	activeWorkers      int
	activeWorkersErr   error
	panicOnReady       bool
	unavailableCalls   atomic.Int64
	touchCalls         atomic.Int64
}

func (f *fakeStore) Ready(context.Context, string) error {
	if f.panicOnReady {
		panic("boom")
	}
	return f.readyErr
}
func (f *fakeStore) Counts(context.Context) (store.JobCounts, error) { return f.counts, f.countsErr }
func (f *fakeStore) ActiveWorkers(context.Context) (int, error) {
	return f.activeWorkers, f.activeWorkersErr
}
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
	f.unavailableCalls.Add(1)
	return nil
}
func (f *fakeStore) TouchAccess(context.Context, string) error {
	f.touchCalls.Add(1)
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

func TestRateLimitingAndSpoofedXFFProtection(t *testing.T) {
	a := &API{
		Store:            &fakeStore{getErr: pgx.ErrNoRows},
		Root:             t.TempDir(),
		LegacyRoot:       t.TempDir(),
		Capacity:         10,
		SubmitRatePerMin: 6,
		SubmitBurst:      2,
	}
	h := a.Handler()
	post := func(xff string) int {
		req := httptest.NewRequest("POST", "/v1/nomenclature/explain", bytes.NewReader([]byte(`{}`)))
		req.RemoteAddr = "127.0.0.1:43210"
		req.Header.Set("X-Forwarded-For", xff)
		rec := httptest.NewRecorder()
		h.ServeHTTP(rec, req)
		return rec.Code
	}
	// First two requests consume burst; third request with spoofed prefix must still be blocked
	// because clientIP selects the right-most non-private IP (203.0.113.5).
	if code := post("198.51.100.1, 203.0.113.5"); code == 429 {
		t.Fatalf("burst request 1 unexpectedly rate limited")
	}
	if code := post("198.51.100.2, 203.0.113.5"); code == 429 {
		t.Fatalf("burst request 2 unexpectedly rate limited")
	}
	if code := post("198.51.100.3, 203.0.113.5"); code != 429 {
		t.Fatalf("expected 429 on 3rd request from same real IP despite spoofed XFF prefix, got %d", code)
	}
	// Probes must stay unaffected by rate limiting.
	rec := httptest.NewRecorder()
	h.ServeHTTP(rec, httptest.NewRequest("GET", "/live", nil))
	if rec.Code != 200 {
		t.Fatalf("/live blocked by rate limiter: %d", rec.Code)
	}
}

func TestAdmissionTokenProtectsPostRoutes(t *testing.T) {
	a := &API{
		Store:          &fakeStore{getErr: pgx.ErrNoRows},
		Root:           t.TempDir(),
		LegacyRoot:     t.TempDir(),
		Capacity:       10,
		AdmissionToken: "super-secret-token",
	}
	h := a.Handler()
	req := httptest.NewRequest("POST", "/v1/nomenclature/explain", bytes.NewReader([]byte(`{}`)))
	rec := httptest.NewRecorder()
	h.ServeHTTP(rec, req)
	if rec.Code != 401 {
		t.Fatalf("missing bearer token returned %d, want 401", rec.Code)
	}

	req = httptest.NewRequest("POST", "/v1/nomenclature/explain", bytes.NewReader([]byte(`{}`)))
	req.Header.Set("Authorization", "Bearer wrong")
	rec = httptest.NewRecorder()
	h.ServeHTTP(rec, req)
	if rec.Code != 401 {
		t.Fatalf("wrong bearer token returned %d, want 401", rec.Code)
	}

	req = httptest.NewRequest("POST", "/v1/nomenclature/explain", bytes.NewReader([]byte(`{}`)))
	req.Header.Set("Authorization", "Bearer super-secret-token")
	rec = httptest.NewRecorder()
	h.ServeHTTP(rec, req)
	if rec.Code != 422 {
		t.Fatalf("valid bearer token should reach validation (422), got %d", rec.Code)
	}

	// GET endpoints remain public even when admission token is configured.
	rec = httptest.NewRecorder()
	h.ServeHTTP(rec, httptest.NewRequest("GET", "/v1/orbitals/jobs/g_missing", nil))
	if rec.Code != 404 {
		t.Fatalf("GET job returned %d, want 404", rec.Code)
	}
}

func TestPrometheusMetricsRequestIDAndPanicRecovery(t *testing.T) {
	fs := &fakeStore{
		counts:        store.JobCounts{Pending: 1, Running: 2, Done: 10, Error: 3},
		activeWorkers: 2,
	}
	a := &API{Store: fs, Root: t.TempDir(), LegacyRoot: t.TempDir(), Capacity: 10}
	h := a.Handler()

	req := httptest.NewRequest("GET", "/metrics", nil)
	req.Header.Set("X-Request-Id", "req-check-123")
	rec := httptest.NewRecorder()
	h.ServeHTTP(rec, req)
	if rec.Code != 200 || rec.Header().Get("X-Request-Id") != "req-check-123" {
		t.Fatalf("metrics/request-id mismatch: %d headers=%v", rec.Code, rec.Header())
	}
	body := rec.Body.String()
	for _, want := range []string{
		`moleculens_jobs{state="done"} 10`,
		`moleculens_workers_active 2`,
		`moleculens_storage_free_bytes`,
	} {
		if !strings.Contains(body, want) {
			t.Fatalf("prometheus metrics missing %q:\n%s", want, body)
		}
	}

	fs.panicOnReady = true
	rec = httptest.NewRecorder()
	h.ServeHTTP(rec, httptest.NewRequest("GET", "/ready", nil))
	if rec.Code != 500 || !strings.Contains(rec.Body.String(), "internal_error") || rec.Header().Get("X-Request-Id") == "" {
		t.Fatalf("panic recovery failed: %d headers=%v body=%s", rec.Code, rec.Header(), rec.Body.String())
	}
}

func TestArtifactETag304AndJobPollSkipsCubeHashing(t *testing.T) {
	root := t.TempDir()
	key := strings.Repeat("e", 64)
	token := strings.Repeat("f", 32)
	dir := filepath.Join(root, key, token)
	if err := os.MkdirAll(dir, 0700); err != nil {
		t.Fatal(err)
	}
	respPayload := []byte(`{"orbitals":{},"meta":{}}`)
	respSum := sha256.Sum256(respPayload)
	if err := os.WriteFile(filepath.Join(dir, "response.json"), respPayload, 0600); err != nil {
		t.Fatal(err)
	}
	cube := []byte("cube-bytes")
	cubeSum := sha256.Sum256(cube)
	cubeHex := hex.EncodeToString(cubeSum[:])
	// Omit Dt.cube initially to verify GET /jobs/{id} uses LoadPayload (only checks response.json).
	m := engine.Manifest{
		Protocol:  1,
		Kind:      "orbital",
		Key:       key,
		Token:     token,
		Payload:   "response.json",
		ElapsedMS: 12.5,
		Files: []engine.File{
			{Name: "response.json", Size: int64(len(respPayload)), SHA256: hex.EncodeToString(respSum[:])},
			{Name: "Dt.cube", Size: int64(len(cube)), SHA256: cubeHex},
		},
	}
	mb, _ := json.Marshal(m)
	job := &store.Job{ID: "g_orb1", Kind: "orbital", Key: key, State: "done", Token: &token, Manifest: mb, Created: time.Now()}
	fs := &fakeStore{getJob: job, cachedJob: job}
	a := &API{Store: fs, Root: root, LegacyRoot: t.TempDir(), Capacity: 10}
	h := a.Handler()

	code, body := httpCall(t, h, "GET", "/v1/orbitals/jobs/g_orb1", nil)
	if code != 200 || body["status"] != "done" {
		t.Fatalf("GET job poll should skip auxiliary .cube hashing: %d %v", code, body)
	}

	// Now test 304 Not Modified on matching ETag without even reading disk!
	req := httptest.NewRequest("GET", "/v1/orbitals/artifacts/"+key+"/Dt.cube", nil)
	req.Header.Set("If-None-Match", `"`+cubeHex+`"`)
	rec := httptest.NewRecorder()
	h.ServeHTTP(rec, req)
	if rec.Code != 304 || rec.Header().Get("ETag") != `"`+cubeHex+`"` {
		t.Fatalf("expected 304 Not Modified on ETag match, got %d headers=%v", rec.Code, rec.Header())
	}
}
