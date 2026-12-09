package contract

import (
	"errors"
	"fmt"
	"math"
	"sort"
	"strings"
)

const MaxProteinInput = 4_000_000

var proteinAliases = map[string]string{
	"structure_content":            "structureContent",
	"format_hint":                  "formatHint",
	"model_index":                  "modelIndex",
	"assembly_id":                  "assemblyId",
	"pocket_radius_angstrom":       "pocketRadiusAngstrom",
	"include_waters":               "includeWaters",
	"hydrophobic_scope":            "hydrophobicScope",
	"include_backbone_hbonds":      "includeBackboneHbonds",
	"residue_indices":              "residueIndices",
	"target_kind":                  "targetKind",
	"residue_scope":                "residueScope",
	"add_missing_hydrogens":        "addMissingHydrogens",
	"charge_override":              "chargeOverride",
	"multiplicity_override":        "multiplicityOverride",
	"min_enclosure_axes":           "minEnclosureAxes",
	"min_volume_angstrom3":         "minVolumeAngstrom3",
	"max_pockets":                  "maxPockets",
	"include_meshes":               "includeMeshes",
	"ionic_strength_molar":         "ionicStrengthMolar",
	"focus_residue_indices":        "focusResidueIndices",
	"region_margin_angstrom":       "regionMarginAngstrom",
	"include_ligands_in_surface":   "includeLigandsInSurface",
	"include_ligands_in_potential": "includeLigandsInPotential",
	"mobile_structure_content":     "mobileStructureContent",
	"target_structure_content":     "targetStructureContent",
	"mobile_format_hint":           "mobileFormatHint",
	"target_format_hint":           "targetFormatHint",
	"mobile_chain_id":              "mobileChainId",
	"target_chain_id":              "targetChainId",
	"morph_frames":                 "morphFrames",
	"residue_index":                "residueIndex",
	"target_res_name":              "targetResName",
	"max_rotamers":                 "maxRotamers",
	"subdivisions_per_residue":     "subdivisionsPerResidue",
	"ring_sides":                   "ringSides",
	"chain_ids":                    "chainIds",
	"story_id":                     "storyId",
}

var (
	proteinAnalyzeFields        = fieldSet("structureContent formatHint modelIndex assemblyId ph pocketRadiusAngstrom includeWaters hydrophobicScope includeBackboneHbonds")
	proteinQMZoomExtractFields  = fieldSet("structureContent residueIndices targetKind residueScope formatHint modelIndex assemblyId ph addMissingHydrogens chargeOverride multiplicityOverride")
	proteinPocketsFields        = fieldSet("structureContent formatHint modelIndex assemblyId gridSpacing minEnclosureAxes minVolumeAngstrom3 maxPockets includeMeshes")
	proteinElectrostaticsFields = fieldSet("structureContent formatHint modelIndex assemblyId ph ionicStrengthMolar dielectric gridSpacing probeRadius softeningEpsilon focusResidueIndices regionMarginAngstrom includeLigandsInSurface includeLigandsInPotential")
	proteinAlignFields          = fieldSet("mobileStructureContent targetStructureContent mobileFormatHint targetFormatHint mobileChainId targetChainId morphFrames")
	proteinMutateFields         = fieldSet("structureContent residueIndex targetResName formatHint modelIndex assemblyId ph maxRotamers")
	proteinRibbonFields         = fieldSet("structureContent formatHint modelIndex assemblyId subdivisionsPerResidue ringSides chainIds")
	proteinStoryResolveFields   = fieldSet("storyId structureContent formatHint modelIndex assemblyId")
)

const canonicalAminoAcids = "|ALA|ARG|ASN|ASP|CYS|GLN|GLU|GLY|HIS|ILE|LEU|LYS|MET|PHE|PRO|SER|THR|TRP|TYR|VAL|"

// IsProteinKind reports whether kind is one of the macromolecular protein operations.
func IsProteinKind(kind string) bool {
	switch kind {
	case "protein_analyze",
		"protein_qm_zoom_extract",
		"protein_pockets",
		"protein_electrostatics",
		"protein_align",
		"protein_mutate_preview",
		"protein_ribbon",
		"protein_story_resolve":
		return true
	default:
		return false
	}
}

// IsWarmKind reports whether kind is permitted in bounded persistent warm stdio workers.
func IsWarmKind(kind string) bool {
	switch kind {
	case "conformer",
		"nomenclature",
		"protein_analyze",
		"protein_qm_zoom_extract",
		"protein_align",
		"protein_mutate_preview",
		"protein_ribbon",
		"protein_story_resolve":
		return true
	default:
		return false
	}
}

func applyProteinAliases(m map[string]any) error {
	for k, v := range m {
		if target, ok := proteinAliases[k]; ok {
			if old, exists := m[target]; exists && canonical(old) != canonical(v) {
				return fmt.Errorf("conflicting aliases: %s and %s", k, target)
			}
			m[target] = v
			delete(m, k)
		}
	}
	return nil
}

func optFormatHint(m map[string]any, key string) (any, error) {
	v, ok := m[key]
	if !ok || v == nil {
		return nil, nil
	}
	s, ok := v.(string)
	if !ok {
		return nil, fmt.Errorf("invalid %s", key)
	}
	s = strings.ToLower(strings.TrimSpace(s))
	if s == "" {
		return nil, nil
	}
	if s == "cif" {
		s = "mmcif"
	}
	if s != "pdb" && s != "mmcif" {
		return nil, fmt.Errorf("unsupported %s", key)
	}
	return s, nil
}

func optString(m map[string]any, key string, maxLen int) (any, error) {
	v, ok := m[key]
	if !ok || v == nil {
		return nil, nil
	}
	s, ok := v.(string)
	if !ok || len(s) > maxLen {
		return nil, fmt.Errorf("invalid %s", key)
	}
	s = strings.TrimSpace(s)
	if s == "" {
		return nil, nil
	}
	return s, nil
}

func optIntList(m map[string]any, key string, required bool, minLen, maxLen, lo, hi int) (any, error) {
	v, ok := m[key]
	if !ok || v == nil {
		if required {
			return nil, fmt.Errorf("%s required", key)
		}
		return nil, nil
	}
	arr, ok := v.([]any)
	if !ok || len(arr) < minLen || len(arr) > maxLen {
		return nil, fmt.Errorf("invalid %s", key)
	}
	seen := make(map[int]bool, len(arr))
	ints := make([]int, 0, len(arr))
	for _, elem := range arr {
		f, ok := elem.(float64)
		if !ok || math.IsNaN(f) || math.IsInf(f, 0) || math.Trunc(f) != f {
			return nil, fmt.Errorf("invalid %s element", key)
		}
		iv := int(f)
		if iv < lo || iv > hi {
			return nil, fmt.Errorf("%s element out of range", key)
		}
		if !seen[iv] {
			seen[iv] = true
			ints = append(ints, iv)
		}
	}
	sort.Ints(ints)
	out := make([]any, len(ints))
	for i, iv := range ints {
		out[i] = float64(iv)
	}
	return out, nil
}

func optStringList(m map[string]any, key string, maxLen, maxElemLen int) (any, error) {
	v, ok := m[key]
	if !ok || v == nil {
		return nil, nil
	}
	arr, ok := v.([]any)
	if !ok || len(arr) > maxLen {
		return nil, fmt.Errorf("invalid %s", key)
	}
	seen := make(map[string]bool, len(arr))
	vals := make([]string, 0, len(arr))
	for _, elem := range arr {
		s, ok := elem.(string)
		if !ok || len(s) == 0 || len(s) > maxElemLen {
			return nil, fmt.Errorf("invalid %s element", key)
		}
		if !seen[s] {
			seen[s] = true
			vals = append(vals, s)
		}
	}
	sort.Strings(vals)
	out := make([]any, len(vals))
	for i, s := range vals {
		out[i] = s
	}
	return out, nil
}

func requireStructureText(m map[string]any, key string) (string, error) {
	s, err := str(m, key, "", MaxProteinInput)
	if err != nil {
		return "", err
	}
	if len(strings.TrimSpace(s)) < 16 {
		return "", fmt.Errorf("%s required", key)
	}
	return s, nil
}

func normalizeProtein(kind string, m map[string]any, r *Request) error {
	if err := applyProteinAliases(m); err != nil {
		return err
	}
	p := r.Params

	var err error
	setn := func(key string, def, lo, hi float64, integer bool) {
		if err != nil {
			return
		}
		p[key], err = number(m, key, def, lo, hi, integer)
	}
	setb := func(key string, def bool) {
		if err != nil {
			return
		}
		p[key], err = boolean(m, key, def)
	}
	setCommon := func() {
		if err != nil {
			return
		}
		if p["formatHint"], err = optFormatHint(m, "formatHint"); err != nil {
			return
		}
		setn("modelIndex", 0, 0, 999, true)
		if err != nil {
			return
		}
		p["assemblyId"], err = optString(m, "assemblyId", 32)
	}

	switch kind {
	case "protein_analyze":
		if err = allowed(m, proteinAnalyzeFields); err != nil {
			return err
		}
		if r.Input, err = requireStructureText(m, "structureContent"); err != nil {
			return err
		}
		setCommon()
		setn("ph", 7.4, 0, 14, false)
		setn("pocketRadiusAngstrom", 5.0, 2, 12, false)
		setb("includeWaters", false)
		setb("includeBackboneHbonds", true)
		if err != nil {
			return err
		}
		scope, e := str(m, "hydrophobicScope", "ligand_and_interface", 32)
		if e != nil {
			return e
		}
		if scope != "ligand_only" && scope != "ligand_and_interface" && scope != "all" {
			return errors.New("unsupported hydrophobicScope")
		}
		p["hydrophobicScope"] = scope

	case "protein_qm_zoom_extract":
		if err = allowed(m, proteinQMZoomExtractFields); err != nil {
			return err
		}
		if r.Input, err = requireStructureText(m, "structureContent"); err != nil {
			return err
		}
		setCommon()
		if err != nil {
			return err
		}
		if p["residueIndices"], err = optIntList(m, "residueIndices", true, 1, 12, 0, 100000); err != nil {
			return err
		}
		tk, e := str(m, "targetKind", "electrostatics", 20)
		if e != nil || (tk != "electrostatics" && tk != "orbital") {
			return errors.New("invalid targetKind")
		}
		p["targetKind"] = tk
		rs, e := str(m, "residueScope", "sidechain_cap", 24)
		if e != nil || (rs != "sidechain_cap" && rs != "full_residue_cap") {
			return errors.New("invalid residueScope")
		}
		p["residueScope"] = rs
		setn("ph", 7.4, 0, 14, false)
		setb("addMissingHydrogens", true)
		if err != nil {
			return err
		}
		if v, ok := m["chargeOverride"]; ok && v != nil {
			if p["chargeOverride"], err = number(m, "chargeOverride", 0, -10, 10, true); err != nil {
				return err
			}
		} else {
			p["chargeOverride"] = nil
		}
		if v, ok := m["multiplicityOverride"]; ok && v != nil {
			if p["multiplicityOverride"], err = number(m, "multiplicityOverride", 1, 1, 10, true); err != nil {
				return err
			}
		} else {
			p["multiplicityOverride"] = nil
		}

	case "protein_pockets":
		if err = allowed(m, proteinPocketsFields); err != nil {
			return err
		}
		if r.Input, err = requireStructureText(m, "structureContent"); err != nil {
			return err
		}
		setCommon()
		setn("gridSpacing", 1.2, 0.6, 2.5, false)
		setn("minEnclosureAxes", 5, 3, 12, true)
		setn("minVolumeAngstrom3", 50.0, 10, 5000, false)
		setn("maxPockets", 8, 1, 25, true)
		setb("includeMeshes", true)

	case "protein_electrostatics":
		if err = allowed(m, proteinElectrostaticsFields); err != nil {
			return err
		}
		if r.Input, err = requireStructureText(m, "structureContent"); err != nil {
			return err
		}
		setCommon()
		setn("ph", 7.4, 0, 14, false)
		setn("ionicStrengthMolar", 0.15, 0, 2, false)
		setn("dielectric", 4.0, 1, 80, false)
		setn("gridSpacing", 0.8, 0.25, 2.5, false)
		setn("probeRadius", 1.4, 0, 4, false)
		setn("softeningEpsilon", 0.5, 0.1, 2.5, false)
		setn("regionMarginAngstrom", 6.0, 2, 20, false)
		setb("includeLigandsInSurface", false)
		setb("includeLigandsInPotential", true)
		if err != nil {
			return err
		}
		if p["focusResidueIndices"], err = optIntList(m, "focusResidueIndices", false, 1, 500, 0, 100000); err != nil {
			return err
		}

	case "protein_align":
		if err = allowed(m, proteinAlignFields); err != nil {
			return err
		}
		if r.Input, err = requireStructureText(m, "mobileStructureContent"); err != nil {
			return err
		}
		targetText, e := requireStructureText(m, "targetStructureContent")
		if e != nil {
			return e
		}
		p["targetStructureContent"] = targetText
		if p["mobileFormatHint"], err = optFormatHint(m, "mobileFormatHint"); err != nil {
			return err
		}
		if p["targetFormatHint"], err = optFormatHint(m, "targetFormatHint"); err != nil {
			return err
		}
		if p["mobileChainId"], err = optString(m, "mobileChainId", 16); err != nil {
			return err
		}
		if p["targetChainId"], err = optString(m, "targetChainId", 16); err != nil {
			return err
		}
		setn("morphFrames", 0, 0, 30, true)

	case "protein_mutate_preview":
		if err = allowed(m, proteinMutateFields); err != nil {
			return err
		}
		if r.Input, err = requireStructureText(m, "structureContent"); err != nil {
			return err
		}
		setCommon()
		if _, ok := m["residueIndex"]; !ok {
			return errors.New("residueIndex required")
		}
		setn("residueIndex", 0, 0, 100000, true)
		if err != nil {
			return err
		}
		resName, e := str(m, "targetResName", "", 8)
		if e != nil {
			return e
		}
		resName = strings.ToUpper(strings.TrimSpace(resName))
		if resName == "" || !strings.Contains(canonicalAminoAcids, "|"+resName+"|") {
			return errors.New("invalid targetResName")
		}
		p["targetResName"] = resName
		setn("ph", 7.4, 0, 14, false)
		setn("maxRotamers", 3, 1, 8, true)

	case "protein_ribbon":
		if err = allowed(m, proteinRibbonFields); err != nil {
			return err
		}
		if r.Input, err = requireStructureText(m, "structureContent"); err != nil {
			return err
		}
		setCommon()
		setn("subdivisionsPerResidue", 4, 2, 8, true)
		setn("ringSides", 8, 6, 16, true)
		if err != nil {
			return err
		}
		if p["chainIds"], err = optStringList(m, "chainIds", 64, 16); err != nil {
			return err
		}

	case "protein_story_resolve":
		if err = allowed(m, proteinStoryResolveFields); err != nil {
			return err
		}
		if r.Input, err = requireStructureText(m, "structureContent"); err != nil {
			return err
		}
		storyID, e := str(m, "storyId", "", 80)
		if e != nil || strings.TrimSpace(storyID) == "" {
			return errors.New("storyId required")
		}
		p["storyId"] = strings.TrimSpace(storyID)
		setCommon()

	default:
		return errors.New("unsupported protein operation")
	}

	return err
}
