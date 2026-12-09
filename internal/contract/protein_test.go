package contract

import (
	"encoding/json"
	"strings"
	"testing"
)

const sampleMiniPDB = `ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 20.00           N
ATOM      2  CA  ALA A   1       1.458   0.000   0.000  1.00 20.00           C
ATOM      3  C   ALA A   1       2.009   1.420   0.000  1.00 20.00           C
ATOM      4  O   ALA A   1       1.251   2.390   0.000  1.00 20.00           O
END
`

func mustMarshal(t *testing.T, v any) []byte {
	t.Helper()
	b, err := json.Marshal(v)
	if err != nil {
		t.Fatal(err)
	}
	return b
}

func TestProteinKindsAndWarmClassification(t *testing.T) {
	warmProtein := []string{
		"protein_analyze",
		"protein_qm_zoom_extract",
		"protein_align",
		"protein_mutate_preview",
		"protein_ribbon",
		"protein_story_resolve",
	}
	isolatedProtein := []string{
		"protein_pockets",
		"protein_electrostatics",
	}

	for _, kind := range warmProtein {
		if !IsProteinKind(kind) {
			t.Fatalf("%s must be classified as protein kind", kind)
		}
		if !IsWarmKind(kind) {
			t.Fatalf("%s must be permitted in warm worker mode", kind)
		}
		if Versions[kind] == "" {
			t.Fatalf("%s missing compatibility version", kind)
		}
	}
	for _, kind := range isolatedProtein {
		if !IsProteinKind(kind) {
			t.Fatalf("%s must be classified as protein kind", kind)
		}
		if IsWarmKind(kind) {
			t.Fatalf("%s must NOT be permitted in warm worker mode", kind)
		}
		if Versions[kind] == "" {
			t.Fatalf("%s missing compatibility version", kind)
		}
	}
	for _, nonProtein := range []string{"orbital", "electrostatics", "conformer", "nomenclature"} {
		if IsProteinKind(nonProtein) {
			t.Fatalf("%s must not be classified as protein kind", nonProtein)
		}
	}
}

func TestProteinNormalizeAllKindsAndAliases(t *testing.T) {
	// 1. protein_analyze camelCase vs snake_case yields identical cache key.
	r1, err := Normalize("protein_analyze", mustMarshal(t, map[string]any{
		"structureContent":      sampleMiniPDB,
		"formatHint":            "cif",
		"ph":                    7.0,
		"pocketRadiusAngstrom":  6.0,
		"includeWaters":         true,
		"hydrophobicScope":      "all",
		"includeBackboneHbonds": false,
	}))
	if err != nil {
		t.Fatalf("protein_analyze camelCase failed: %v", err)
	}
	r2, err := Normalize("protein_analyze", mustMarshal(t, map[string]any{
		"structure_content":       sampleMiniPDB,
		"format_hint":             "MMCIF",
		"ph":                      7.0,
		"pocket_radius_angstrom":  6.0,
		"include_waters":          true,
		"hydrophobic_scope":       "all",
		"include_backbone_hbonds": false,
	}))
	if err != nil {
		t.Fatalf("protein_analyze snake_case failed: %v", err)
	}
	if r1.Key != r2.Key || r1.Params["formatHint"] != "mmcif" {
		t.Fatalf("protein_analyze alias key mismatch: %s vs %s (hint=%v)", r1.Key, r2.Key, r1.Params["formatHint"])
	}

	// Conflicting aliases must fail closed.
	if _, err := Normalize("protein_analyze", mustMarshal(t, map[string]any{
		"structureContent": sampleMiniPDB,
		"formatHint":       "pdb",
		"format_hint":      "mmcif",
	})); err == nil || !strings.Contains(err.Error(), "conflicting aliases") {
		t.Fatalf("expected conflicting alias error, got %v", err)
	}

	// 2. protein_qm_zoom_extract deduplicates & sorts residueIndices for stable identity.
	q1, err := Normalize("protein_qm_zoom_extract", mustMarshal(t, map[string]any{
		"structureContent": sampleMiniPDB,
		"residueIndices":   []int{5, 2, 5},
		"targetKind":       "orbital",
	}))
	if err != nil {
		t.Fatalf("protein_qm_zoom_extract failed: %v", err)
	}
	q2, err := Normalize("protein_qm_zoom_extract", mustMarshal(t, map[string]any{
		"structure_content": sampleMiniPDB,
		"residue_indices":   []int{2, 5},
		"target_kind":       "orbital",
	}))
	if err != nil {
		t.Fatalf("protein_qm_zoom_extract alias failed: %v", err)
	}
	if q1.Key != q2.Key {
		t.Fatalf("residueIndices deduplication/sorting did not stabilize key: %s vs %s", q1.Key, q2.Key)
	}

	// 3. protein_pockets
	if _, err := Normalize("protein_pockets", mustMarshal(t, map[string]any{
		"structureContent": sampleMiniPDB,
		"gridSpacing":      1.4,
		"maxPockets":       5,
	})); err != nil {
		t.Fatalf("protein_pockets failed: %v", err)
	}

	// 4. protein_electrostatics
	if _, err := Normalize("protein_electrostatics", mustMarshal(t, map[string]any{
		"structureContent":    sampleMiniPDB,
		"focusResidueIndices": []int{3, 1},
		"ionicStrengthMolar":  0.15,
	})); err != nil {
		t.Fatalf("protein_electrostatics failed: %v", err)
	}

	// 5. protein_align
	if _, err := Normalize("protein_align", mustMarshal(t, map[string]any{
		"mobileStructureContent": sampleMiniPDB,
		"targetStructureContent": sampleMiniPDB,
		"morphFrames":            5,
	})); err != nil {
		t.Fatalf("protein_align failed: %v", err)
	}

	// 6. protein_mutate_preview normalizes lowercase amino acid name
	mut, err := Normalize("protein_mutate_preview", mustMarshal(t, map[string]any{
		"structureContent": sampleMiniPDB,
		"residueIndex":     0,
		"targetResName":    "trp",
	}))
	if err != nil || mut.Params["targetResName"] != "TRP" {
		t.Fatalf("protein_mutate_preview failed: %v (params=%v)", err, mut)
	}

	// 7. protein_ribbon sorts & deduplicates chainIds
	rib1, err := Normalize("protein_ribbon", mustMarshal(t, map[string]any{
		"structureContent": sampleMiniPDB,
		"chainIds":         []string{"B", "A", "B"},
	}))
	if err != nil {
		t.Fatalf("protein_ribbon failed: %v", err)
	}
	rib2, err := Normalize("protein_ribbon", mustMarshal(t, map[string]any{
		"structureContent": sampleMiniPDB,
		"chainIds":         []string{"A", "B"},
	}))
	if err != nil || rib1.Key != rib2.Key {
		t.Fatalf("protein_ribbon chainIds canonicalization failed: %v", err)
	}

	// 8. protein_story_resolve
	if _, err := Normalize("protein_story_resolve", mustMarshal(t, map[string]any{
		"storyId":          "chymotrypsin-catalytic-triad",
		"structureContent": sampleMiniPDB,
	})); err != nil {
		t.Fatalf("protein_story_resolve failed: %v", err)
	}
}

func TestProteinNormalizeRejectsInvalidInputs(t *testing.T) {
	cases := []struct {
		name string
		kind string
		body map[string]any
	}{
		{"unknown field", "protein_analyze", map[string]any{"structureContent": sampleMiniPDB, "bogus": 1}},
		{"short structure", "protein_analyze", map[string]any{"structureContent": "too short"}},
		{"ph out of range", "protein_analyze", map[string]any{"structureContent": sampleMiniPDB, "ph": 15.0}},
		{"bad formatHint", "protein_analyze", map[string]any{"structureContent": sampleMiniPDB, "formatHint": "mol2"}},
		{"empty residueIndices", "protein_qm_zoom_extract", map[string]any{"structureContent": sampleMiniPDB, "residueIndices": []int{}}},
		{"bad targetResName", "protein_mutate_preview", map[string]any{"structureContent": sampleMiniPDB, "residueIndex": 0, "targetResName": "XYZ"}},
		{"missing residueIndex", "protein_mutate_preview", map[string]any{"structureContent": sampleMiniPDB, "targetResName": "ALA"}},
		{"morphFrames too high", "protein_align", map[string]any{"mobileStructureContent": sampleMiniPDB, "targetStructureContent": sampleMiniPDB, "morphFrames": 50}},
		{"empty storyId", "protein_story_resolve", map[string]any{"storyId": "   ", "structureContent": sampleMiniPDB}},
	}
	for _, tc := range cases {
		t.Run(tc.name, func(t *testing.T) {
			if _, err := Normalize(tc.kind, mustMarshal(t, tc.body)); err == nil {
				t.Fatalf("expected %s to fail validation", tc.name)
			}
		})
	}
}
