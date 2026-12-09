package httpapi

import (
	"bytes"
	"compress/gzip"
	"context"
	"crypto/sha256"
	"encoding/hex"
	"encoding/json"
	"io"
	"net/http"
	"net/http/httptest"
	"os"
	"path/filepath"
	"strings"
	"sync/atomic"
	"testing"
	"time"

	"github.com/jakekinchen/moleculens-server/internal/contract"
	"github.com/jakekinchen/moleculens-server/internal/engine"
	"github.com/jakekinchen/moleculens-server/internal/store"
)

const testHTTPMiniPDB = `ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 20.00           N
ATOM      2  CA  ALA A   1       1.458   0.000   0.000  1.00 20.00           C
ATOM      3  C   ALA A   1       2.009   1.420   0.000  1.00 20.00           C
ATOM      4  O   ALA A   1       1.251   2.390   0.000  1.00 20.00           O
END
`

const testValidSDF = `methane
  MolecuLens          3D

  1  0  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
M  END
$$$$
`

func writeCachedArtifact(t *testing.T, root, kind, key, token string, payload []byte) *store.Job {
	t.Helper()
	dir := filepath.Join(root, key, token)
	if err := os.MkdirAll(dir, 0700); err != nil {
		t.Fatal(err)
	}
	if err := os.WriteFile(filepath.Join(dir, "response.json"), payload, 0600); err != nil {
		t.Fatal(err)
	}
	sum := sha256.Sum256(payload)
	m := engine.Manifest{
		Protocol:  1,
		Kind:      kind,
		Key:       key,
		Token:     token,
		Payload:   "response.json",
		ElapsedMS: 14.2,
		Files: []engine.File{
			{Name: "response.json", Size: int64(len(payload)), SHA256: hex.EncodeToString(sum[:])},
		},
	}
	mb, _ := json.Marshal(m)
	tok := token
	return &store.Job{
		ID:       "g_" + kind + "_1",
		Kind:     kind,
		Key:      key,
		State:    "done",
		Token:    &tok,
		Manifest: mb,
		Created:  time.Now(),
	}
}

func TestProteinRoutesCachedFastPathErrorsAndTimeout(t *testing.T) {
	root := t.TempDir()
	req, err := contract.Normalize("protein_analyze", mustJSON(map[string]any{
		"structureContent": testHTTPMiniPDB,
	}))
	if err != nil {
		t.Fatal(err)
	}
	payload := []byte(`{"meta":{"sourceFormat":"pdb","structureSha256":"abc"},"chains":[],"residues":[],"buffers":{"atomCount":4}}`)
	cachedJob := writeCachedArtifact(t, root, "protein_analyze", req.Key, strings.Repeat("a", 32), payload)

	fs := &fakeStore{admitJob: cachedJob, admitCached: true}
	a := &API{Store: fs, Root: root, LegacyRoot: t.TempDir(), Capacity: 10}
	h := a.Handler()

	code, resp := httpCall(t, h, "POST", "/v1/proteins/analyze", map[string]any{
		"structureContent": testHTTPMiniPDB,
	})
	if code != 200 || resp["meta"].(map[string]any)["sourceFormat"] != "pdb" {
		t.Fatalf("cached protein_analyze failed: %d %v", code, resp)
	}

	// Story not found error unwraps to HTTP 404.
	notFoundErr := `adapter: {"code":"story_not_found","httpStatus":404,"message":"Unknown story"}`
	fs.admitCached = false
	fs.admitJob = &store.Job{ID: "g_story_err", Kind: "protein_story_resolve", Key: "k", State: "error", Error: &notFoundErr}
	code, resp = httpCall(t, h, "POST", "/v1/proteins/stories/resolve", map[string]any{
		"storyId":          "missing_story",
		"structureContent": testHTTPMiniPDB,
	})
	if code != 404 || resp["detail"].(map[string]any)["code"] != "story_not_found" {
		t.Fatalf("story_not_found expected 404, got %d %v", code, resp)
	}

	// Pending job past ProteinWaitTimeout returns 503 protein_busy with Retry-After: 2.
	pendingJob := &store.Job{ID: "g_pending", Kind: "protein_pockets", Key: "k", State: "pending"}
	aSlow := &API{
		Store:              &fakeStore{admitJob: pendingJob, getJob: pendingJob},
		Root:               root,
		LegacyRoot:         t.TempDir(),
		Capacity:           10,
		ProteinWaitTimeout: 40 * time.Millisecond,
	}
	rec := httptest.NewRecorder()
	aSlow.Handler().ServeHTTP(rec, httptest.NewRequest("POST", "/v1/proteins/pockets/detect", bytes.NewReader(mustJSON(map[string]any{
		"structureContent": testHTTPMiniPDB,
	}))))
	if rec.Code != 503 || rec.Header().Get("Retry-After") != "2" || !strings.Contains(rec.Body.String(), "protein_busy") {
		t.Fatalf("expected 503 protein_busy with Retry-After=2, got %d headers=%v body=%s", rec.Code, rec.Header(), rec.Body.String())
	}
}

func TestProteinAndSmallMoleculeBodyLimits(t *testing.T) {
	a := &API{Store: &fakeStore{}, Root: t.TempDir(), LegacyRoot: t.TempDir(), Capacity: 10}
	h := a.Handler()
	body := bytes.Repeat([]byte(" "), int(maxSubmitBodyBytes)+1)
	for _, path := range []string{"/v1/proteins/analyze", "/v1/proteins/align", "/v1/proteins/qm-zoom/compute", "/v1/orbitals/compute"} {
		rec := httptest.NewRecorder()
		h.ServeHTTP(rec, httptest.NewRequest("POST", path, bytes.NewReader(body)))
		if rec.Code != http.StatusRequestEntityTooLarge {
			t.Errorf("%s: oversized body returned %d, expected 413", path, rec.Code)
		}
	}
	for len(a.proteinPostSlots) < cap(a.proteinPostSlots) {
		a.proteinPostSlots <- struct{}{}
	}
	rec := httptest.NewRecorder()
	h.ServeHTTP(rec, httptest.NewRequest("POST", "/v1/proteins/analyze", nil))
	if rec.Code != http.StatusTooManyRequests || rec.Header().Get("Retry-After") == "" {
		t.Fatalf("protein slots saturated: expected a retryable 429, got %d", rec.Code)
	}
	rec = httptest.NewRecorder()
	h.ServeHTTP(rec, httptest.NewRequest("POST", "/v1/orbitals/compute", bytes.NewReader(body)))
	if rec.Code != http.StatusRequestEntityTooLarge {
		t.Fatalf("protein slots interfered with small-molecule requests: %d", rec.Code)
	}
}

type multiKindStore struct {
	fakeStore
	byKind       map[string]*store.Job
	cachedByKind map[string]bool
	admittedReq  map[string][]byte
}

func (m *multiKindStore) Admit(_ context.Context, kind, _ string, request []byte, _ int) (*store.Job, bool, error) {
	if m.admittedReq == nil {
		m.admittedReq = make(map[string][]byte)
	}
	m.admittedReq[kind] = append([]byte(nil), request...)
	return m.byKind[kind], m.cachedByKind[kind], nil
}

func TestQMZoomComputeChainsExtractionToOrbitalAndElectrostatics(t *testing.T) {
	root := t.TempDir()

	// 1. Test electrostatics target with espMethod="xtb" normalized to "xtb-gfn2".
	extReq, err := contract.Normalize("protein_qm_zoom_extract", mustJSON(map[string]any{
		"structureContent": testHTTPMiniPDB,
		"residueIndices":   []int{0},
		"targetKind":       "electrostatics",
	}))
	if err != nil {
		t.Fatal(err)
	}
	extPayload, _ := json.Marshal(map[string]any{
		"targetKind":   "electrostatics",
		"sdf3d":        testValidSDF,
		"atomCount":    1,
		"totalCharge":  0,
		"multiplicity": 1,
	})
	extJob := writeCachedArtifact(t, root, "protein_qm_zoom_extract", extReq.Key, strings.Repeat("1", 32), extPayload)
	espJob := &store.Job{ID: "g_esp_99", Kind: "electrostatics", Key: "espkey", State: "pending", Created: time.Now()}

	ms := &multiKindStore{
		byKind: map[string]*store.Job{
			"protein_qm_zoom_extract": extJob,
			"electrostatics":          espJob,
		},
		cachedByKind: map[string]bool{
			"protein_qm_zoom_extract": true,
			"electrostatics":          false,
		},
	}
	a := &API{Store: ms, Root: root, LegacyRoot: t.TempDir(), Capacity: 10}
	h := a.Handler()

	code, resp := httpCall(t, h, "POST", "/v1/proteins/qm-zoom/compute", map[string]any{
		"structureContent": testHTTPMiniPDB,
		"residueIndices":   []int{0},
		"targetKind":       "electrostatics",
		"espMethod":        "xtb",
		"gridSpacing":      0.3,
	})
	if code != 200 {
		t.Fatalf("qm-zoom/compute electrostatics failed: %d %v", code, resp)
	}
	if resp["targetKind"] != "electrostatics" || resp["pollUrl"] != "/v1/electrostatics/jobs/g_esp_99" || resp["electrostaticsJob"] == nil || resp["orbitalJob"] != nil {
		t.Fatalf("unexpected qm-zoom/compute response: %v", resp)
	}
	var admittedDown contract.Request
	if err := json.Unmarshal(ms.admittedReq["electrostatics"], &admittedDown); err != nil {
		t.Fatal(err)
	}
	if admittedDown.Params["method"] != "xtb-gfn2" || admittedDown.Input != testValidSDF {
		t.Fatalf("unexpected downstream electrostatics request: %+v", admittedDown)
	}

	// 2. Test orbital target.
	orbExtReq, _ := contract.Normalize("protein_qm_zoom_extract", mustJSON(map[string]any{
		"structureContent": testHTTPMiniPDB,
		"residueIndices":   []int{0},
		"targetKind":       "orbital",
	}))
	orbExtPayload, _ := json.Marshal(map[string]any{
		"targetKind":   "orbital",
		"sdf3d":        testValidSDF,
		"atomCount":    1,
		"totalCharge":  0,
		"multiplicity": 1,
	})
	orbExtJob := writeCachedArtifact(t, root, "protein_qm_zoom_extract", orbExtReq.Key, strings.Repeat("2", 32), orbExtPayload)
	orbJob := &store.Job{ID: "g_orb_77", Kind: "orbital", Key: "orbkey", State: "pending", Created: time.Now()}
	ms.byKind["protein_qm_zoom_extract"] = orbExtJob
	ms.byKind["orbital"] = orbJob

	code, resp = httpCall(t, h, "POST", "/v1/proteins/qm-zoom/compute", map[string]any{
		"structureContent": testHTTPMiniPDB,
		"residueIndices":   []int{0},
		"targetKind":       "orbital",
		"basis":            "6-31G*",
		"orbitals":         []string{"homo", "lumo"},
	})
	if code != 200 || resp["targetKind"] != "orbital" || resp["pollUrl"] != "/v1/orbitals/jobs/g_orb_77" || resp["orbitalJob"] == nil {
		t.Fatalf("qm-zoom/compute orbital failed: %d %v", code, resp)
	}

	// 3. Reject unknown fields fail-closed.
	code, _ = httpCall(t, h, "POST", "/v1/proteins/qm-zoom/compute", map[string]any{
		"structureContent": testHTTPMiniPDB,
		"residueIndices":   []int{0},
		"rogueParam":       true,
	})
	if code != 422 {
		t.Fatalf("unknown field on qm-zoom/compute returned %d, want 422", code)
	}
}

type roundTripFunc func(*http.Request) (*http.Response, error)

func (f roundTripFunc) RoundTrip(r *http.Request) (*http.Response, error) { return f(r) }

func jsonHTTPResp(status int, body string) *http.Response {
	return &http.Response{
		StatusCode: status,
		Header:     http.Header{"Content-Type": []string{"application/json"}},
		Body:       io.NopCloser(strings.NewReader(body)),
	}
}

func TestProteinAnnotationsProxyOfflineAndCaching(t *testing.T) {
	var upstreamCalls atomic.Int64
	mockClient := &http.Client{
		Transport: roundTripFunc(func(req *http.Request) (*http.Response, error) {
			upstreamCalls.Add(1)
			switch req.URL.String() {
			case "https://data.rcsb.org/rest/v1/core/entry/4CHA":
				return jsonHTTPResp(200, `{
					"struct": {"title": "BOVINE ALPHA-CHYMOTRYPSIN"},
					"exptl": [{"method": "X-RAY DIFFRACTION"}],
					"rcsb_entry_info": {"resolution_combined": [1.68]},
					"rcsb_entry_container_identifiers": {
						"polymer_entity_ids": ["1"],
						"nonpolymer_entity_ids": ["2"]
					}
				}`), nil
			case "https://data.rcsb.org/rest/v1/core/polymer_entity/4CHA/1":
				return jsonHTTPResp(200, `{
					"rcsb_polymer_entity_container_identifiers": {"uniprot_ids": ["P00766"]},
					"rcsb_entity_source_organism": [{"ncbi_scientific_name": "Bos taurus"}]
				}`), nil
			case "https://data.rcsb.org/rest/v1/core/nonpolymer_entity/4CHA/2":
				return jsonHTTPResp(200, `{
					"rcsb_nonpolymer_entity_container_identifiers": {"nonpolymer_comp_id": "SO4"},
					"rcsb_nonpolymer_entity": {"pdbx_description": "SULFATE ION", "formula_weight": 96.063},
					"chem_comp": {"formula": "O4 S -2"}
				}`), nil
			case "https://rest.uniprot.org/uniprotkb/P00766.json":
				var body bytes.Buffer
				zipped := gzip.NewWriter(&body)
				if _, err := io.WriteString(zipped, `{
					"genes": [{"geneName": {"value": "CTRA"}}],
					"sequence": {"length": 245},
					"features": [
						{"type": "Active site", "description": "Charge relay system", "location": {"start": {"value": 57}, "end": {"value": 57}}},
						{"type": "Natural variant", "description": "in disease syndrome", "location": {"start": {"value": 195}, "end": {"value": 195}}, "alternativeSequence": {"originalSequence": "S", "alternativeSequences": ["A"]}}
					]
				}`); err != nil {
					t.Fatal(err)
				}
				if err := zipped.Close(); err != nil {
					t.Fatal(err)
				}
				res := jsonHTTPResp(200, "")
				res.Body = io.NopCloser(&body)
				return res, nil
			case "https://alphafold.ebi.ac.uk/api/prediction/P00766":
				return jsonHTTPResp(200, `[{"cifUrl":"https://alphafold.ebi.ac.uk/files/AF-P00766-F1-model_v4.cif","paeDocUrl":"https://alphafold.ebi.ac.uk/files/AF-P00766-F1-predicted_aligned_error_v4.json","globalMetricValue":94.12}]`), nil
			default:
				return jsonHTTPResp(404, `{}`), nil
			}
		}),
	}

	a := &API{
		Store:            &fakeStore{},
		Root:             t.TempDir(),
		LegacyRoot:       t.TempDir(),
		Capacity:         10,
		AnnotationClient: mockClient,
	}
	h := a.Handler()

	// Invalid ID rejected with 422.
	code, resp := httpCall(t, h, "GET", "/v1/proteins/annotations/not_valid!!", nil)
	if code != 422 || resp["detail"].(map[string]any)["code"] != "invalid_identifier" {
		t.Fatalf("invalid identifier returned %d %v", code, resp)
	}

	// First fetch hits all 5 upstream calls.
	code, resp = httpCall(t, h, "GET", "/v1/proteins/annotations/4cha", nil)
	if code != 200 || resp["queryId"] != "4CHA" || resp["uniprotAccession"] != "P00766" || resp["cached"] != false {
		t.Fatalf("annotation fetch failed: %d %v", code, resp)
	}
	if upstreamCalls.Load() != 5 {
		t.Fatalf("expected 5 upstream calls, got %d", upstreamCalls.Load())
	}
	feats := resp["features"].([]any)
	ligs := resp["ligands"].([]any)
	if len(feats) != 2 || len(ligs) != 1 || resp["alphafoldMeanPlddt"].(float64) != 94.12 {
		t.Fatalf("unexpected annotation details: features=%v ligands=%v", feats, ligs)
	}

	// Second call hits in-memory cache with 0 additional upstream calls.
	code, resp = httpCall(t, h, "GET", "/v1/proteins/annotations/4CHA", nil)
	if code != 200 || resp["cached"] != true || upstreamCalls.Load() != 5 {
		t.Fatalf("annotation cache miss: %d cached=%v calls=%d", code, resp["cached"], upstreamCalls.Load())
	}

	// Public callers cannot bypass the annotation cache.
	code, resp = httpCall(t, h, "GET", "/v1/proteins/annotations/4CHA?refresh=true", nil)
	if code != 200 || resp["cached"] != true || upstreamCalls.Load() != 5 {
		t.Fatalf("annotation refresh bypassed cache: %d cached=%v calls=%d", code, resp["cached"], upstreamCalls.Load())
	}
}

func TestProteinStoriesCatalogAndMetricsRouteNormalization(t *testing.T) {
	a := &API{Store: &fakeStore{}, Root: t.TempDir(), LegacyRoot: t.TempDir(), Capacity: 10}
	h := a.Handler()

	code, listResp := httpCall(t, h, "GET", "/v1/proteins/stories", nil)
	if code != 200 {
		t.Fatalf("GET /v1/proteins/stories failed: %d %v", code, listResp)
	}
	stories := listResp["stories"].([]any)
	if len(stories) != 5 {
		t.Fatalf("expected 5 guided stories, got %d", len(stories))
	}

	code, oneResp := httpCall(t, h, "GET", "/v1/proteins/stories/chymotrypsin-catalytic-triad", nil)
	if code != 200 || oneResp["id"] != "chymotrypsin-catalytic-triad" {
		t.Fatalf("GET single story failed: %d %v", code, oneResp)
	}

	code, missingResp := httpCall(t, h, "GET", "/v1/proteins/stories/does_not_exist", nil)
	if code != 404 || missingResp["detail"].(map[string]any)["code"] != "story_not_found" {
		t.Fatalf("missing story expected 404 story_not_found, got %d %v", code, missingResp)
	}

	// Verify Prometheus route label normalization prevents cardinality explosion.
	routeChecks := map[string]string{
		"/v1/proteins/analyze":                       "/v1/proteins/analyze",
		"/v1/proteins/qm-zoom/extract":               "/v1/proteins/qm-zoom/extract",
		"/v1/proteins/qm-zoom/compute":               "/v1/proteins/qm-zoom/compute",
		"/v1/proteins/pockets/detect":                "/v1/proteins/pockets/detect",
		"/v1/proteins/electrostatics/compute":        "/v1/proteins/electrostatics/compute",
		"/v1/proteins/align":                         "/v1/proteins/align",
		"/v1/proteins/mutate-preview":                "/v1/proteins/mutate-preview",
		"/v1/proteins/ribbon/compute":                "/v1/proteins/ribbon/compute",
		"/v1/proteins/stories":                       "/v1/proteins/stories",
		"/v1/proteins/stories/resolve":               "/v1/proteins/stories/resolve",
		"/v1/proteins/stories/ubiquitin_k48_surface": "/v1/proteins/stories/{id}",
		"/v1/proteins/annotations/4CHA":              "/v1/proteins/annotations/{id}",
		"/v1/proteins/annotations/AF-P00766-F1":      "/v1/proteins/annotations/{id}",
	}
	for rawPath, want := range routeChecks {
		if got := normalizeRoute(rawPath); got != want {
			t.Fatalf("normalizeRoute(%q) = %q, want %q", rawPath, got, want)
		}
	}
}
