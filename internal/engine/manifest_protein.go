package engine

import (
	"bytes"
	"encoding/json"
	"errors"
	"fmt"
	"math"

	"github.com/jakekinchen/moleculens-server/internal/contract"
)

type proteinMeshPayload struct {
	VertexCount          *float64 `json:"vertexCount"`
	TriangleCount        *float64 `json:"triangleCount"`
	Vertices             *string  `json:"vertices"`
	Normals              *string  `json:"normals"`
	Indices              *string  `json:"indices"`
	Potential            *string  `json:"potential"`
	VertexResidueIndices *string  `json:"vertexResidueIndices"`
}

type proteinAnalyzeBuffersPayload struct {
	AtomCount      *float64 `json:"atomCount"`
	BondCount      *float64 `json:"bondCount"`
	Coords         *string  `json:"coords"`
	Bfactors       *string  `json:"bfactors"`
	ResidueIndices *string  `json:"residueIndices"`
	AtomicNumbers  *string  `json:"atomicNumbers"`
	Serials        *string  `json:"serials"`
	BondIndices    *string  `json:"bondIndices"`
	AtomNames      []string `json:"atomNames"`
}

type proteinAnalyzeMetaPayload struct {
	StructureSHA256 *string `json:"structureSha256"`
	SourceFormat    *string `json:"sourceFormat"`
}

type proteinAnalyzePayload struct {
	Meta     *proteinAnalyzeMetaPayload    `json:"meta"`
	Chains   []json.RawMessage             `json:"chains"`
	Residues []json.RawMessage             `json:"residues"`
	Buffers  *proteinAnalyzeBuffersPayload `json:"buffers"`
}

type proteinQMZoomExtractPayload struct {
	SDF3D         *string  `json:"sdf3d"`
	AtomCount     *float64 `json:"atomCount"`
	ElectronCount *float64 `json:"electronCount"`
	TotalCharge   *float64 `json:"totalCharge"`
	Multiplicity  *float64 `json:"multiplicity"`
}

type detectedPocketPayload struct {
	Rank            *float64         `json:"rank"`
	VolumeAngstrom3 *float64         `json:"volumeAngstrom3"`
	Mesh            *json.RawMessage `json:"mesh"`
}

type proteinPocketsPayload struct {
	StructureSHA256 *string                 `json:"structureSha256"`
	Pockets         []detectedPocketPayload `json:"pockets"`
}

type proteinElectrostaticsRangePayload struct {
	Min *float64 `json:"min"`
	Max *float64 `json:"max"`
	P05 *float64 `json:"p05"`
	P95 *float64 `json:"p95"`
}

type proteinElectrostaticsPayload struct {
	Mesh          *proteinMeshPayload                `json:"mesh"`
	Range         *proteinElectrostaticsRangePayload `json:"range"`
	CoordsUnit    *string                            `json:"coordsUnit"`
	PotentialUnit *string                            `json:"potentialUnit"`
}

type proteinMorphPayload struct {
	AtomCount      *float64 `json:"atomCount"`
	BondCount      *float64 `json:"bondCount"`
	FrameCount     *float64 `json:"frameCount"`
	ResidueIndices *string  `json:"residueIndices"`
	AtomicNumbers  *string  `json:"atomicNumbers"`
	BondIndices    *string  `json:"bondIndices"`
	FrameCoords    []string `json:"frameCoords"`
}

type proteinAlignPayload struct {
	AlignedPairCount     *float64             `json:"alignedPairCount"`
	CaRmsdAngstrom       *float64             `json:"caRmsdAngstrom"`
	RotationMatrix3x3    []float64            `json:"rotationMatrix3x3"`
	TransformMatrix4x4   []float64            `json:"transformMatrix4x4"`
	MobilePerResidueRmsd *string              `json:"mobilePerResidueRmsd"`
	AlignedMobileCoords  *string              `json:"alignedMobileCoords"`
	Morph                *proteinMorphPayload `json:"morph"`
}

type rotamerPayload struct {
	ClashScore  *float64 `json:"clashScore"`
	AtomNames   []string `json:"atomNames"`
	Coords      *string  `json:"coords"`
	BondIndices *string  `json:"bondIndices"`
}

type proteinMutatePreviewPayload struct {
	WtResName     *string          `json:"wtResName"`
	TargetResName *string          `json:"targetResName"`
	Rotamers      []rotamerPayload `json:"rotamers"`
}

type proteinRibbonPayload struct {
	SegmentCount *float64            `json:"segmentCount"`
	Mesh         *proteinMeshPayload `json:"mesh"`
}

type storyHeaderPayload struct {
	ID *string `json:"id"`
}

type proteinStoryResolvePayload struct {
	Story           *storyHeaderPayload `json:"story"`
	StructureSHA256 *string             `json:"structureSha256"`
	ResolvedSteps   []json.RawMessage   `json:"resolvedSteps"`
}

func validateProteinMesh(m *proteinMeshPayload, requirePotential, requireResidues bool) error {
	if m == nil {
		return errors.New("mesh object required")
	}
	base := &meshPayload{
		VertexCount:   m.VertexCount,
		TriangleCount: m.TriangleCount,
		Vertices:      m.Vertices,
		Normals:       m.Normals,
		Indices:       m.Indices,
		Potential:     m.Potential,
	}
	if err := validateMesh(base, requirePotential); err != nil {
		return err
	}
	if requireResidues {
		nv, _ := validCount(m.VertexCount, "vertexCount", 2_000_000)
		if m.VertexResidueIndices == nil {
			return errors.New("vertexResidueIndices missing")
		}
		if err := buffer(*m.VertexResidueIndices, nv, true, 1_000_000); err != nil {
			return fmt.Errorf("vertexResidueIndices: %w", err)
		}
	}
	return nil
}

func validateFiniteSlice(vals []float64, wantLen int, name string) error {
	if len(vals) != wantLen {
		return fmt.Errorf("%s must have length %d", name, wantLen)
	}
	for _, f := range vals {
		if !finite(f) {
			return fmt.Errorf("nonfinite value in %s", name)
		}
	}
	return nil
}

func validateProteinPayload(r *contract.Request, data []byte) error {
	switch r.Kind {
	case "protein_analyze":
		var p proteinAnalyzePayload
		if err := json.Unmarshal(data, &p); err != nil {
			return err
		}
		if p.Meta == nil || p.Meta.StructureSHA256 == nil || *p.Meta.StructureSHA256 == "" || p.Buffers == nil {
			return errors.New("incomplete protein analysis metadata")
		}
		nAtoms, err := validCount(p.Buffers.AtomCount, "atomCount", 100_000)
		if err != nil || nAtoms == 0 {
			return errors.New("invalid protein atomCount")
		}
		nBonds, err := validCount(p.Buffers.BondCount, "bondCount", 500_000)
		if err != nil {
			return err
		}
		if len(p.Buffers.AtomNames) != nAtoms {
			return errors.New("atomNames length mismatch")
		}
		if p.Buffers.Coords == nil || p.Buffers.Bfactors == nil || p.Buffers.ResidueIndices == nil || p.Buffers.AtomicNumbers == nil || p.Buffers.Serials == nil || p.Buffers.BondIndices == nil {
			return errors.New("missing protein atom buffer")
		}
		if err = buffer(*p.Buffers.Coords, nAtoms*3, false, 0); err != nil {
			return fmt.Errorf("coords: %w", err)
		}
		if err = buffer(*p.Buffers.Bfactors, nAtoms, false, 0); err != nil {
			return fmt.Errorf("bfactors: %w", err)
		}
		if err = buffer(*p.Buffers.ResidueIndices, nAtoms, true, len(p.Residues)); err != nil {
			return fmt.Errorf("residueIndices: %w", err)
		}
		if err = buffer(*p.Buffers.AtomicNumbers, nAtoms, true, 120); err != nil {
			return fmt.Errorf("atomicNumbers: %w", err)
		}
		if err = buffer(*p.Buffers.Serials, nAtoms, true, math.MaxInt32); err != nil {
			return fmt.Errorf("serials: %w", err)
		}
		if err = buffer(*p.Buffers.BondIndices, nBonds*2, true, nAtoms); err != nil {
			return fmt.Errorf("bondIndices: %w", err)
		}
		return nil

	case "protein_qm_zoom_extract":
		var p proteinQMZoomExtractPayload
		if err := json.Unmarshal(data, &p); err != nil {
			return err
		}
		if p.SDF3D == nil {
			return errors.New("qm zoom sdf3d missing")
		}
		if err := contract.ValidateSDF(*p.SDF3D); err != nil {
			return err
		}
		if _, err := validCount(p.AtomCount, "atomCount", 120); err != nil {
			return err
		}
		if _, err := validCount(p.ElectronCount, "electronCount", 10_000); err != nil {
			return err
		}
		if p.TotalCharge == nil || !finite(*p.TotalCharge) || p.Multiplicity == nil || *p.Multiplicity < 1 {
			return errors.New("invalid qm zoom charge or multiplicity")
		}
		return nil

	case "protein_pockets":
		var p proteinPocketsPayload
		if err := json.Unmarshal(data, &p); err != nil {
			return err
		}
		if p.StructureSHA256 == nil || *p.StructureSHA256 == "" || p.Pockets == nil {
			return errors.New("invalid pockets payload")
		}
		for _, pk := range p.Pockets {
			if pk.Rank == nil || pk.VolumeAngstrom3 == nil || !finite(*pk.VolumeAngstrom3) || *pk.VolumeAngstrom3 < 0 {
				return errors.New("invalid pocket metrics")
			}
			if pk.Mesh != nil {
				trimmed := bytes.TrimSpace(*pk.Mesh)
				if !bytes.Equal(trimmed, []byte("null")) {
					var m proteinMeshPayload
					if err := json.Unmarshal(trimmed, &m); err != nil {
						return err
					}
					if err := validateProteinMesh(&m, false, false); err != nil {
						return err
					}
				}
			}
		}
		return nil

	case "protein_electrostatics":
		var p proteinElectrostaticsPayload
		if err := json.Unmarshal(data, &p); err != nil {
			return err
		}
		if err := validateProteinMesh(p.Mesh, true, true); err != nil {
			return err
		}
		if !matchStr(p.CoordsUnit, "angstrom") || !matchStr(p.PotentialUnit, "kcal/mol/e") {
			return errors.New("unsupported protein electrostatics units")
		}
		if p.Range == nil || p.Range.Min == nil || p.Range.Max == nil || p.Range.P05 == nil || p.Range.P95 == nil {
			return errors.New("missing potential range")
		}
		if !finite(*p.Range.Min) || !finite(*p.Range.Max) || !finite(*p.Range.P05) || !finite(*p.Range.P95) {
			return errors.New("nonfinite potential range")
		}
		return nil

	case "protein_align":
		var p proteinAlignPayload
		if err := json.Unmarshal(data, &p); err != nil {
			return err
		}
		nPairs, err := validCount(p.AlignedPairCount, "alignedPairCount", 100_000)
		if err != nil || nPairs < 3 {
			return errors.New("invalid alignedPairCount")
		}
		if p.CaRmsdAngstrom == nil || !finite(*p.CaRmsdAngstrom) || *p.CaRmsdAngstrom < 0 {
			return errors.New("invalid caRmsdAngstrom")
		}
		if err = validateFiniteSlice(p.RotationMatrix3x3, 9, "rotationMatrix3x3"); err != nil {
			return err
		}
		if err = validateFiniteSlice(p.TransformMatrix4x4, 16, "transformMatrix4x4"); err != nil {
			return err
		}
		if p.MobilePerResidueRmsd == nil || p.AlignedMobileCoords == nil {
			return errors.New("missing aligned buffers")
		}
		if p.Morph != nil {
			nAtoms, err := validCount(p.Morph.AtomCount, "morph.atomCount", 100_000)
			if err != nil || nAtoms == 0 {
				return errors.New("invalid morph atomCount")
			}
			nFrames, err := validCount(p.Morph.FrameCount, "morph.frameCount", 30)
			if err != nil || nFrames < 2 || len(p.Morph.FrameCoords) != nFrames {
				return errors.New("invalid morph frameCount")
			}
			for _, fc := range p.Morph.FrameCoords {
				if err := buffer(fc, nAtoms*3, false, 0); err != nil {
					return fmt.Errorf("morph frame: %w", err)
				}
			}
		}
		return nil

	case "protein_mutate_preview":
		var p proteinMutatePreviewPayload
		if err := json.Unmarshal(data, &p); err != nil {
			return err
		}
		if p.WtResName == nil || p.TargetResName == nil || len(p.Rotamers) == 0 {
			return errors.New("invalid mutation preview payload")
		}
		for _, rot := range p.Rotamers {
			if rot.ClashScore == nil || !finite(*rot.ClashScore) || rot.Coords == nil || rot.BondIndices == nil {
				return errors.New("invalid rotamer candidate")
			}
			if len(rot.AtomNames) == 0 {
				return errors.New("empty rotamer atoms")
			}
			if err := buffer(*rot.Coords, len(rot.AtomNames)*3, false, 0); err != nil {
				return fmt.Errorf("rotamer coords: %w", err)
			}
		}
		return nil

	case "protein_ribbon":
		var p proteinRibbonPayload
		if err := json.Unmarshal(data, &p); err != nil {
			return err
		}
		if nSeg, err := validCount(p.SegmentCount, "segmentCount", 10_000); err != nil || nSeg == 0 {
			return errors.New("invalid segmentCount")
		}
		return validateProteinMesh(p.Mesh, false, true)

	case "protein_story_resolve":
		var p proteinStoryResolvePayload
		if err := json.Unmarshal(data, &p); err != nil {
			return err
		}
		if p.Story == nil || p.Story.ID == nil || *p.Story.ID == "" || p.StructureSHA256 == nil || len(p.ResolvedSteps) == 0 {
			return errors.New("invalid resolved story payload")
		}
		return nil

	default:
		return errors.New("unknown protein result kind")
	}
}
