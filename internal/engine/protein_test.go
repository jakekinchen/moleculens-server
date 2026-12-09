package engine

import (
	"context"
	"encoding/json"
	"fmt"
	"math"
	"os"
	"path/filepath"
	"strings"
	"testing"
	"time"

	"github.com/jakekinchen/moleculens-server/internal/contract"
)

func TestWarmKindsAndProteinTimeouts(t *testing.T) {
	shortKinds := []string{
		"conformer",
		"nomenclature",
		"protein_analyze",
		"protein_qm_zoom_extract",
		"protein_align",
		"protein_mutate_preview",
		"protein_ribbon",
		"protein_story_resolve",
	}
	if err := validateWarmKinds(shortKinds); err != nil {
		t.Fatalf("valid warm short+protein kinds rejected: %v", err)
	}
	for _, isolated := range []string{"orbital", "electrostatics", "protein_pockets", "protein_electrostatics"} {
		if err := validateWarmKinds([]string{isolated}); err == nil {
			t.Fatalf("isolated kind %q unexpectedly allowed in warm mode", isolated)
		}
	}

	r := Runner{Timeout: 2 * time.Hour}
	for _, warmKind := range []string{"protein_analyze", "protein_qm_zoom_extract", "protein_align", "protein_mutate_preview", "protein_ribbon", "protein_story_resolve"} {
		if got := r.timeoutFor(warmKind); got != 20*time.Second {
			t.Fatalf("%s default timeout = %v, want 20s", warmKind, got)
		}
	}
	for _, heavyKind := range []string{"protein_pockets", "protein_electrostatics"} {
		if got := r.timeoutFor(heavyKind); got != 60*time.Second {
			t.Fatalf("%s default timeout = %v, want 60s", heavyKind, got)
		}
	}
	r.KindTimeouts = map[string]time.Duration{"protein_pockets": 90 * time.Second}
	if got := r.timeoutFor("protein_pockets"); got != 90*time.Second {
		t.Fatalf("override timeout = %v, want 90s", got)
	}
}

func TestProteinPayloadValidationFailClosed(t *testing.T) {
	cases := []struct {
		kind    string
		payload string
	}{
		{"protein_analyze", `{"meta":{"structureSha256":"abc"},"chains":[],"residues":[],"buffers":{"atomCount":0,"bondCount":0}}`},
		{"protein_qm_zoom_extract", `{"sdf3d":"not-an-sdf","atomCount":3,"electronCount":10,"totalCharge":0,"multiplicity":1}`},
		{"protein_pockets", `{"structureSha256":"abc","pockets":[{"rank":1,"volumeAngstrom3":-5}]}`},
		{"protein_electrostatics", `{"mesh":{"vertexCount":1,"triangleCount":0},"coordsUnit":"bohr","potentialUnit":"kcal/mol/e"}`},
		{"protein_align", `{"alignedPairCount":2,"caRmsdAngstrom":0.5,"rotationMatrix3x3":[1,0,0,0,1,0,0,0,1],"transformMatrix4x4":[1,0,0,0,0,1,0,0,0,0,1,0,0,0,0,1]}`},
		{"protein_mutate_preview", `{"wtResName":"ALA","targetResName":"VAL","rotamers":[]}`},
		{"protein_ribbon", `{"segmentCount":0,"mesh":{}}`},
		{"protein_story_resolve", `{"story":{"id":"x"},"structureSha256":"abc","resolvedSteps":[]}`},
	}
	for _, tc := range cases {
		t.Run(tc.kind, func(t *testing.T) {
			req := &contract.Request{Kind: tc.kind}
			if err := ValidatePayload(req, []byte(tc.payload)); err == nil {
				t.Fatalf("malformed %s payload was accepted", tc.kind)
			}
		})
	}
}

// buildSyntheticHelixPDB builds a deterministic 8-residue alpha-helix PDB with
// a ligand near the helix so every protein adapter operation has real geometry.
func buildSyntheticHelixPDB() string {
	var b strings.Builder
	b.WriteString("HEADER    HYDROLASE                               01-JAN-26   9TST\n")
	b.WriteString("TITLE     SYNTHETIC TEST HELIX WITH BENZENE LIGAND\n")
	names := []string{"ALA", "HIS", "ASP", "SER", "LEU", "LYS", "PHE", "GLU"}
	serial := 1
	for i, resName := range names {
		resSeq := i + 1
		angle := float64(i) * (100.0 * math.Pi / 180.0)
		r := 2.3
		z := float64(i) * 1.5
		caX, caY, caZ := r*math.Cos(angle), r*math.Sin(angle), z
		nX, nY, nZ := caX-0.9, caY-0.5, caZ-0.8
		cX, cY, cZ := caX+0.8, caY+0.5, caZ+0.8
		oX, oY, oZ := cX+0.6, cY+0.3, cZ+1.0
		cbX, cbY, cbZ := (r+1.5)*math.Cos(angle), (r+1.5)*math.Sin(angle), z
		atoms := []struct {
			name, elem string
			x, y, z    float64
		}{
			{" N  ", "N", nX, nY, nZ},
			{" CA ", "C", caX, caY, caZ},
			{" C  ", "C", cX, cY, cZ},
			{" O  ", "O", oX, oY, oZ},
			{" CB ", "C", cbX, cbY, cbZ},
		}
		for _, a := range atoms {
			fmt.Fprintf(&b, "ATOM  %5d %4s %3s A%4d    %8.3f%8.3f%8.3f  1.00 20.00          %2s\n",
				serial, a.name, resName, resSeq, a.x, a.y, a.z, a.elem)
			serial++
		}
	}
	// Add a simple 6-carbon planar ligand (BNZ) nearby at z ~ 4.5
	for i := 0; i < 6; i++ {
		theta := float64(i) * math.Pi / 3.0
		x := 6.5 + 1.4*math.Cos(theta)
		y := 1.4 * math.Sin(theta)
		z := 4.5
		fmt.Fprintf(&b, "HETATM%5d  C%d  BNZ A 201    %8.3f%8.3f%8.3f  1.00 18.00           C\n",
			serial, i+1, x, y, z)
		serial++
	}
	b.WriteString("END\n")
	return b.String()
}

func TestGoRunnerExecutesRealPythonProteinAdapterEndToEnd(t *testing.T) {
	repoRoot, err := filepath.Abs(filepath.Join("..", ".."))
	if err != nil {
		t.Fatal(err)
	}
	venvPython := filepath.Join(repoRoot, ".venv", "bin", "python")
	if _, err := os.Stat(venvPython); err != nil {
		t.Skipf("local .venv python unavailable at %s: %v", venvPython, err)
	}
	srcPath := filepath.Join(repoRoot, "src")
	pdb := buildSyntheticHelixPDB()

	root := t.TempDir()
	r := Runner{
		Python:     venvPython,
		PythonPath: srcPath,
		Root:       root,
		Path:       os.Getenv("PATH"),
		Build:      "test-protein-e2e",
		Timeout:    45 * time.Second,
		Provenance: map[string]string{"build": "test-protein-e2e", "python": "3.11"},
		Warm:       true,
	}

	// 1. Run warm protein kinds through a single persistent warm stdio adapter process.
	warm := newWarmSession(r)
	defer warm.Close()

	warmJobs := []struct {
		kind string
		body map[string]any
	}{
		{"protein_analyze", map[string]any{"structureContent": pdb, "formatHint": "pdb"}},
		{"protein_qm_zoom_extract", map[string]any{"structureContent": pdb, "residueIndices": []int{8}, "targetKind": "electrostatics"}},
		{"protein_align", map[string]any{"mobileStructureContent": pdb, "targetStructureContent": pdb, "morphFrames": 3}},
		{"protein_mutate_preview", map[string]any{"structureContent": pdb, "residueIndex": 0, "targetResName": "VAL"}},
		{"protein_ribbon", map[string]any{"structureContent": pdb, "subdivisionsPerResidue": 3, "ringSides": 6}},
		{"protein_story_resolve", map[string]any{"storyId": "chymotrypsin-catalytic-triad", "structureContent": pdb}},
	}

	for i, tc := range warmJobs {
		raw, _ := json.Marshal(tc.body)
		req, err := contract.Normalize(tc.kind, raw)
		if err != nil {
			t.Fatalf("normalize %s: %v", tc.kind, err)
		}
		tok := fmt.Sprintf("warmtok%025d", i+1)
		m, err := r.executeAttempt(context.Background(), req, tok, warm)
		if err != nil {
			t.Fatalf("warm execute %s failed: %v", tc.kind, err)
		}
		if m.Kind != tc.kind || m.Payload != "response.json" {
			t.Fatalf("unexpected manifest for %s: %+v", tc.kind, m)
		}
	}
	if warm.jobs != len(warmJobs) {
		t.Fatalf("expected warm session to process all %d jobs in one process, got %d", len(warmJobs), warm.jobs)
	}

	// 2. Run isolated mesh/grid protein kinds via one-shot subprocesses.
	isolatedJobs := []struct {
		kind string
		body map[string]any
	}{
		{"protein_pockets", map[string]any{"structureContent": pdb, "gridSpacing": 1.6, "minVolumeAngstrom3": 10.0}},
		{"protein_electrostatics", map[string]any{"structureContent": pdb, "gridSpacing": 1.2, "focusResidueIndices": []int{1, 2, 3}}},
	}
	for i, tc := range isolatedJobs {
		raw, _ := json.Marshal(tc.body)
		req, err := contract.Normalize(tc.kind, raw)
		if err != nil {
			t.Fatalf("normalize %s: %v", tc.kind, err)
		}
		tok := fmt.Sprintf("isotok%026d", i+1)
		m, err := r.Execute(context.Background(), req, tok)
		if err != nil {
			t.Fatalf("isolated execute %s failed: %v", tc.kind, err)
		}
		if m.Kind != tc.kind || len(m.Files) == 0 {
			t.Fatalf("unexpected manifest for %s: %+v", tc.kind, m)
		}
	}
}
