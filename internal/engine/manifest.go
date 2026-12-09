package engine

import (
	"bytes"
	"compress/gzip"
	"crypto/sha256"
	"encoding/base64"
	"encoding/binary"
	"encoding/hex"
	"encoding/json"
	"errors"
	"fmt"
	"io"
	"math"
	"os"
	"path/filepath"
	"strings"

	"github.com/jakekinchen/moleculens-server/internal/contract"
)

const MaxResult = 32 << 20
const MaxArtifacts = 256 << 20

type File struct {
	Name   string `json:"name"`
	Size   int64  `json:"size"`
	SHA256 string `json:"sha256"`
}

type Manifest struct {
	Protocol      int               `json:"protocol"`
	Kind          string            `json:"kind"`
	Key           string            `json:"key"`
	Token         string            `json:"token"`
	Compatibility string            `json:"compatibility"`
	InputSHA256   string            `json:"inputSha256"`
	Provenance    map[string]string `json:"provenance"`
	Files         []File            `json:"files"`
	Payload       string            `json:"payload"`
	ElapsedMS     float64           `json:"elapsedMs"`
}

type meshPayload struct {
	VertexCount   *float64 `json:"vertexCount"`
	TriangleCount *float64 `json:"triangleCount"`
	Vertices      *string  `json:"vertices"`
	Normals       *string  `json:"normals"`
	Indices       *string  `json:"indices"`
	Potential     *string  `json:"potential"`
}

type orbitalMetaPayload struct {
	Method              *string  `json:"method"`
	Basis               *string  `json:"basis"`
	GridSpacingAngstrom *float64 `json:"gridSpacingAngstrom"`
	Charge              *float64 `json:"charge"`
	Multiplicity        *float64 `json:"multiplicity"`
	DensityIsovalue     *float64 `json:"densityIsovalue"`
}

type orbitalEntryPayload struct {
	Isovalue *float64         `json:"isovalue"`
	EnergyEv *float64         `json:"energyEv"`
	Positive *json.RawMessage `json:"positive"`
	Negative *json.RawMessage `json:"negative"`
}

type orbitalPayload struct {
	Meta     *orbitalMetaPayload            `json:"meta"`
	Orbitals map[string]orbitalEntryPayload `json:"orbitals"`
	Density  *json.RawMessage               `json:"density"`
}

type electrostaticsUnitsPayload struct {
	Coords    *string `json:"coords"`
	Potential *string `json:"potential"`
}

type electrostaticsSurfacePayload struct {
	Mesh  *meshPayload                `json:"mesh"`
	Units *electrostaticsUnitsPayload `json:"units"`
}

type dipolePayload struct {
	OriginAngstrom []float64 `json:"originAngstrom"`
	VectorDebye    []float64 `json:"vectorDebye"`
	MagnitudeDebye *float64  `json:"magnitudeDebye"`
	Convention     *string   `json:"convention"`
}

type electrostaticsMetaPayload struct {
	Method          *string  `json:"method"`
	MolecularCharge *float64 `json:"molecularCharge"`
	Multiplicity    *float64 `json:"multiplicity"`
}

type electrostaticsPayload struct {
	Surface *electrostaticsSurfacePayload `json:"surface"`
	Dipole  *dipolePayload                `json:"dipole"`
	Meta    *electrostaticsMetaPayload    `json:"meta"`
}

type conformerMetaPayload struct {
	GeomVersion *string `json:"geomVersion"`
	Method      *string `json:"method"`
}

type conformerPayload struct {
	SDF3D    *string               `json:"sdf3d"`
	Meta     *conformerMetaPayload `json:"meta"`
	TimingMs map[string]any        `json:"timingMs"`
}

type nomenclaturePayload struct {
	DisplayName *string           `json:"displayName"`
	Source      *string           `json:"source"`
	Verified    *bool             `json:"verified"`
	Trace       []json.RawMessage `json:"trace"`
}

func validName(s string) bool {
	return s != "" && s != "." && s != ".." && filepath.Base(s) == s && !strings.ContainsAny(s, "/\\")
}

func readBounded(path string, max int64) ([]byte, error) {
	info, err := os.Lstat(path)
	if err != nil {
		return nil, err
	}
	if !info.Mode().IsRegular() || info.Size() > max {
		return nil, errors.New("artifact not a bounded regular file")
	}
	f, err := os.Open(path)
	if err != nil {
		return nil, err
	}
	defer f.Close()
	b, err := io.ReadAll(io.LimitReader(f, max+1))
	if int64(len(b)) > max {
		return nil, errors.New("artifact exceeds limit")
	}
	return b, err
}

// VerifyFile validates a single manifest file entry's path, regular-file mode,
// exact byte size, and SHA-256 digest without reading unrelated artifacts.
func VerifyFile(root string, f File) error {
	if !validName(f.Name) || f.Size <= 0 || f.Size > MaxArtifacts {
		return errors.New("invalid artifact entry")
	}
	path := filepath.Join(root, f.Name)
	info, err := os.Lstat(path)
	if err != nil {
		return err
	}
	if !info.Mode().IsRegular() || info.Size() != f.Size {
		return errors.New("artifact size/type mismatch")
	}
	stream, err := os.Open(path)
	if err != nil {
		return err
	}
	defer stream.Close()
	hash := sha256.New()
	n, err := io.Copy(hash, io.LimitReader(stream, f.Size+1))
	if err != nil {
		return err
	}
	if n != f.Size || hex.EncodeToString(hash.Sum(nil)) != f.SHA256 {
		return errors.New("artifact integrity failure")
	}
	return nil
}

func validateManifestFiles(m *Manifest) (*File, error) {
	if len(m.Files) == 0 || len(m.Files) > 64 || m.Payload != "response.json" {
		return nil, errors.New("invalid artifact manifest")
	}
	seen := make(map[string]bool, len(m.Files))
	var total int64
	var payloadFile *File
	for i := range m.Files {
		f := &m.Files[i]
		if !validName(f.Name) || seen[f.Name] || f.Size <= 0 {
			return nil, errors.New("invalid artifact entry")
		}
		seen[f.Name] = true
		if f.Size > MaxArtifacts-total {
			return nil, errors.New("artifact budget exceeded")
		}
		total += f.Size
		if f.Name == m.Payload {
			payloadFile = f
		}
	}
	if payloadFile == nil {
		return nil, errors.New("payload absent")
	}
	return payloadFile, nil
}

// LoadPayload verifies manifest invariants and integrity-checks ONLY the
// JSON response payload (skipping large auxiliary files like .cube, which are
// verified lazily on artifact download and eagerly on worker publication).
func LoadPayload(root string, m *Manifest) ([]byte, error) {
	f, err := validateManifestFiles(m)
	if err != nil {
		return nil, err
	}
	data, err := readBounded(filepath.Join(root, f.Name), MaxResult)
	if err != nil {
		return nil, err
	}
	h := sha256.Sum256(data)
	if int64(len(data)) != f.Size || hex.EncodeToString(h[:]) != f.SHA256 {
		return nil, errors.New("artifact integrity failure")
	}
	return data, nil
}

// Load verifies every file referenced by the manifest (used prior to sealing
// and publication on the worker).
func Load(root string, m *Manifest) ([]byte, error) {
	if _, err := validateManifestFiles(m); err != nil {
		return nil, err
	}
	var payload []byte
	for _, f := range m.Files {
		if f.Name != m.Payload {
			if err := VerifyFile(root, f); err != nil {
				return nil, err
			}
			continue
		}
		data, err := readBounded(filepath.Join(root, f.Name), MaxResult)
		if err != nil {
			return nil, err
		}
		h := sha256.Sum256(data)
		if int64(len(data)) != f.Size || hex.EncodeToString(h[:]) != f.SHA256 {
			return nil, errors.New("artifact integrity failure")
		}
		payload = data
	}
	if payload == nil {
		return nil, errors.New("payload absent")
	}
	return payload, nil
}

func Validate(root string, r *contract.Request, token string) (*Manifest, []byte, error) {
	data, err := readBounded(filepath.Join(root, "manifest.json"), 128<<10)
	if err != nil {
		return nil, nil, err
	}
	var m Manifest
	if err = json.Unmarshal(data, &m); err != nil {
		return nil, nil, err
	}
	if m.Protocol != contract.Protocol || m.Kind != r.Kind || m.Key != r.Key || m.Token != token || m.Compatibility != r.Compatibility || m.InputSHA256 != r.InputSHA256 {
		return nil, nil, errors.New("manifest identity mismatch")
	}
	if m.ElapsedMS < 0 || !finite(m.ElapsedMS) || m.Provenance["build"] == "" || m.Provenance["python"] == "" {
		return nil, nil, errors.New("missing build provenance")
	}
	if r.Kind == "orbital" && m.Provenance["psi4"] == "" {
		return nil, nil, errors.New("Psi4 provenance absent")
	}
	payload, err := Load(root, &m)
	if err != nil {
		return nil, nil, err
	}
	if err = ValidatePayload(r, payload); err != nil {
		return nil, nil, err
	}
	return &m, payload, nil
}

func finite(f float64) bool { return !math.IsInf(f, 0) && !math.IsNaN(f) }

func validCount(v *float64, name string, max int) (int, error) {
	if v == nil || !finite(*v) || *v < 0 || *v > float64(max) || *v != math.Trunc(*v) {
		return 0, fmt.Errorf("invalid %s", name)
	}
	return int(*v), nil
}

func buffer(v any, n int, isIndex bool, vertices int) error {
	s, ok := v.(string)
	if !ok || len(s) > MaxResult {
		return errors.New("missing or oversized buffer")
	}
	compressed, err := base64.StdEncoding.DecodeString(s)
	if err != nil {
		return err
	}
	z, err := gzip.NewReader(bytes.NewReader(compressed))
	if err != nil {
		return err
	}
	defer z.Close()
	data, err := io.ReadAll(io.LimitReader(z, int64(n)*4+1))
	if err != nil {
		return err
	}
	if len(data) != n*4 {
		return errors.New("buffer length mismatch")
	}
	for i := 0; i < len(data); i += 4 {
		u := binary.LittleEndian.Uint32(data[i : i+4])
		if isIndex {
			if uint64(u) >= uint64(vertices) {
				return errors.New("mesh index out of range")
			}
		} else if !finite(float64(math.Float32frombits(u))) {
			return errors.New("nonfinite mesh value")
		}
	}
	return nil
}

func validateMesh(m *meshPayload, potential bool) error {
	if m == nil {
		return errors.New("object required")
	}
	nv, err := validCount(m.VertexCount, "vertexCount", 2_000_000)
	if err != nil {
		return err
	}
	nt, err := validCount(m.TriangleCount, "triangleCount", 4_000_000)
	if err != nil {
		return err
	}
	if nv == 0 || nt == 0 {
		return errors.New("empty mesh must be explicit null")
	}
	if m.Vertices == nil {
		return errors.New("vertices: missing or oversized buffer")
	}
	if err = buffer(*m.Vertices, nv*3, false, 0); err != nil {
		return fmt.Errorf("vertices: %w", err)
	}
	if m.Normals == nil {
		return errors.New("normals: missing or oversized buffer")
	}
	if err = buffer(*m.Normals, nv*3, false, 0); err != nil {
		return fmt.Errorf("normals: %w", err)
	}
	if m.Indices == nil {
		return errors.New("missing or oversized buffer")
	}
	if err = buffer(*m.Indices, nt*3, true, nv); err != nil {
		return err
	}
	if potential {
		if m.Potential == nil {
			return errors.New("missing or oversized buffer")
		}
		return buffer(*m.Potential, nv, false, 0)
	}
	return nil
}

func validateNullableMesh(raw *json.RawMessage) error {
	trimmed := bytes.TrimSpace(*raw)
	if bytes.Equal(trimmed, []byte("null")) {
		return nil
	}
	var m meshPayload
	if err := json.Unmarshal(trimmed, &m); err != nil {
		return err
	}
	return validateMesh(&m, false)
}

func validateVector(v []float64) error {
	if len(v) != 3 {
		return errors.New("three vector components required")
	}
	for _, f := range v {
		if !finite(f) {
			return errors.New("invalid vector")
		}
	}
	return nil
}

func matchStr(ptr *string, want any) bool {
	s, ok := want.(string)
	return ptr != nil && ok && *ptr == s
}

func matchFloat(ptr *float64, want any) bool {
	f, ok := want.(float64)
	return ptr != nil && ok && *ptr == f
}

func ValidatePayload(r *contract.Request, data []byte) error {
	if len(bytes.TrimSpace(data)) == 0 {
		return errors.New("empty result")
	}
	switch r.Kind {
	case "orbital":
		var p orbitalPayload
		if err := json.Unmarshal(data, &p); err != nil {
			return err
		}
		if p.Meta == nil {
			return errors.New("object required")
		}
		if !matchStr(p.Meta.Method, r.Params["method"]) ||
			!matchStr(p.Meta.Basis, r.Params["basis"]) ||
			!matchFloat(p.Meta.GridSpacingAngstrom, r.Params["gridSpacing"]) ||
			!matchFloat(p.Meta.Charge, r.Params["charge"]) ||
			!matchFloat(p.Meta.Multiplicity, r.Params["multiplicity"]) ||
			!matchFloat(p.Meta.DensityIsovalue, r.Params["densityIsovalue"]) {
			return errors.New("orbital metadata mismatch")
		}
		if p.Orbitals == nil {
			return errors.New("object required")
		}
		orbs, ok := r.Params["orbitals"].([]any)
		if !ok {
			return errors.New("invalid requested orbitals")
		}
		for _, v := range orbs {
			name, ok := v.(string)
			if !ok {
				return errors.New("invalid requested orbital")
			}
			if name == "density" {
				if p.Density == nil {
					return errors.New("density field missing")
				}
				if err := validateNullableMesh(p.Density); err != nil {
					return err
				}
				continue
			}
			o, exists := p.Orbitals[name]
			if !exists {
				return fmt.Errorf("requested orbital missing: %s", name)
			}
			if !matchFloat(o.Isovalue, r.Params["isovalue"]) {
				return errors.New("orbital isovalue mismatch")
			}
			if o.EnergyEv == nil || !finite(*o.EnergyEv) {
				return errors.New("orbital energy missing")
			}
			if o.Positive == nil || o.Negative == nil {
				return errors.New("orbital lobe missing")
			}
			if err := validateNullableMesh(o.Positive); err != nil {
				return err
			}
			if err := validateNullableMesh(o.Negative); err != nil {
				return err
			}
		}
	case "electrostatics":
		var p electrostaticsPayload
		if err := json.Unmarshal(data, &p); err != nil {
			return err
		}
		if p.Surface == nil || p.Surface.Units == nil {
			return errors.New("object required")
		}
		if err := validateMesh(p.Surface.Mesh, true); err != nil {
			return err
		}
		if !matchStr(p.Surface.Units.Coords, "angstrom") || !matchStr(p.Surface.Units.Potential, "kcal/mol/e") {
			return errors.New("unsupported result units")
		}
		if p.Dipole == nil {
			return errors.New("object required")
		}
		if err := validateVector(p.Dipole.OriginAngstrom); err != nil {
			return err
		}
		if err := validateVector(p.Dipole.VectorDebye); err != nil {
			return err
		}
		if p.Dipole.MagnitudeDebye == nil || *p.Dipole.MagnitudeDebye < 0 || !finite(*p.Dipole.MagnitudeDebye) || !matchStr(p.Dipole.Convention, "physics") {
			return errors.New("invalid dipole")
		}
		var sum float64
		for _, x := range p.Dipole.VectorDebye {
			sum += x * x
		}
		if math.Abs(math.Sqrt(sum)-*p.Dipole.MagnitudeDebye) > 1e-5 {
			return errors.New("dipole magnitude mismatch")
		}
		if p.Meta == nil {
			return errors.New("object required")
		}
		if !matchStr(p.Meta.Method, r.Params["method"]) ||
			!matchFloat(p.Meta.MolecularCharge, r.Params["charge"]) ||
			!matchFloat(p.Meta.Multiplicity, r.Params["multiplicity"]) {
			return errors.New("electrostatics metadata mismatch")
		}
	case "conformer":
		var p conformerPayload
		if err := json.Unmarshal(data, &p); err != nil {
			return err
		}
		if p.SDF3D == nil {
			return errors.New("conformer SDF missing")
		}
		if err := contract.ValidateSDF(*p.SDF3D); err != nil {
			return err
		}
		if p.Meta == nil {
			return errors.New("object required")
		}
		if !matchStr(p.Meta.GeomVersion, r.Params["geomVersion"]) || !matchStr(p.Meta.Method, r.Params["method"]) {
			return errors.New("conformer metadata mismatch")
		}
		if p.TimingMs == nil {
			return errors.New("object required")
		}
	case "nomenclature":
		var p nomenclaturePayload
		if err := json.Unmarshal(data, &p); err != nil {
			return err
		}
		if p.DisplayName == nil || *p.DisplayName == "" || !matchStr(p.Source, "openclatura") {
			return errors.New("invalid naming result")
		}
		if p.Verified == nil {
			return errors.New("missing naming verification")
		}
		if p.Trace == nil {
			return errors.New("missing naming trace")
		}
	default:
		if contract.IsProteinKind(r.Kind) {
			return validateProteinPayload(r, data)
		}
		return errors.New("unknown result kind")
	}
	return nil
}

// Seal only after the process group was reaped. Files are immutable thereafter.
func Seal(root string, m *Manifest) error {
	for _, f := range m.Files {
		p := filepath.Join(root, f.Name)
		fd, e := os.Open(p)
		if e != nil {
			return e
		}
		e = fd.Sync()
		fd.Close()
		if e != nil {
			return e
		}
		if e = os.Chmod(p, 0444); e != nil {
			return e
		}
	}
	d, e := os.Open(root)
	if e != nil {
		return e
	}
	defer d.Close()
	return d.Sync()
}
