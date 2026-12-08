package engine

import (
	"bytes"
	"compress/gzip"
	"context"
	"crypto/sha256"
	"encoding/base64"
	"encoding/hex"
	"encoding/json"
	"errors"
	"fmt"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
	"time"

	"github.com/jakekinchen/moleculens-server/internal/contract"
	"github.com/jakekinchen/moleculens-server/internal/store"
)

func TestManifestIntegrityAndRequiredPayload(t *testing.T) {
	root := t.TempDir()
	request := &contract.Request{Protocol: 1, Kind: "nomenclature", Key: "key", Compatibility: "name-1", InputSHA256: "input"}
	payload := []byte(`{"displayName":"ethanol","source":"openclatura","verified":true,"trace":[]}`)
	hash := sha256.Sum256(payload)
	m := Manifest{Protocol: 1, Kind: request.Kind, Key: request.Key, Token: "attempt", Compatibility: request.Compatibility, InputSHA256: request.InputSHA256, Payload: "response.json", Files: []File{{Name: "response.json", Size: int64(len(payload)), SHA256: hex.EncodeToString(hash[:])}}, Provenance: map[string]string{"build": "test", "python": "3"}}
	b, _ := json.Marshal(m)
	os.WriteFile(filepath.Join(root, "manifest.json"), b, 0600)
	os.WriteFile(filepath.Join(root, "response.json"), payload, 0600)
	if _, _, e := Validate(root, request, "attempt"); e != nil {
		t.Fatal(e)
	}
	if _, _, e := Validate(root, request, "stale"); e == nil {
		t.Fatal("wrong attempt accepted")
	}
	os.WriteFile(filepath.Join(root, "response.json"), []byte(`{}`), 0600)
	if _, e := Load(root, &m); e == nil {
		t.Fatal("corruption accepted")
	}
	os.Remove(filepath.Join(root, "response.json"))
	os.Symlink(filepath.Join(root, "manifest.json"), filepath.Join(root, "response.json"))
	if _, e := Load(root, &m); e == nil {
		t.Fatal("symlink accepted")
	}
	if e := ValidatePayload(request, []byte(`{}`)); e == nil {
		t.Fatal("empty JSON accepted")
	}
}
func zipped(data []byte) string {
	var b bytes.Buffer
	z := gzip.NewWriter(&b)
	z.Write(data)
	z.Close()
	return base64.StdEncoding.EncodeToString(b.Bytes())
}
func TestMeshRejectsBadBuffersAndBoundedExpansion(t *testing.T) {
	if e := buffer(zipped(make([]byte, 4<<20)), 3, false, 0); e == nil {
		t.Fatal("oversized expansion accepted")
	}
	if e := buffer(zipped([]byte{0, 0, 128, 127}), 1, false, 0); e == nil {
		t.Fatal("infinity accepted")
	}
	if e := buffer(zipped([]byte{3, 0, 0, 0}), 1, true, 3); e == nil {
		t.Fatal("out of range index accepted")
	}
}
func TestCancellationReapsDescendantsAndStripsCredentials(t *testing.T) {
	python, e := exec.LookPath("python3")
	if e != nil {
		t.Skip("python3 unavailable")
	}
	src := t.TempDir()
	pkg := filepath.Join(src, "moleculens", "adapter")
	os.MkdirAll(pkg, 0700)
	script := `import os, subprocess, sys, time
assert 'DATABASE_URL' not in os.environ
subprocess.Popen([sys.executable, '-c', "import time; time.sleep(1); open('late-write','w').write('bad')"])
open('started','w').write('yes')
time.sleep(100)
`
	os.WriteFile(filepath.Join(pkg, "__main__.py"), []byte(script), 0600)
	root := t.TempDir()
	r := Runner{Python: python, PythonPath: src, Root: root, Path: os.Getenv("PATH"), Build: "test"}
	t.Setenv("DATABASE_URL", "secret-should-not-propagate")
	ctx, cancel := context.WithCancel(context.Background())
	defer cancel()
	done := make(chan error, 1)
	go func() { done <- r.command(ctx, root) }()
	deadline := time.Now().Add(3 * time.Second)
	for {
		if _, e = os.Stat(filepath.Join(root, "started")); e == nil {
			break
		}
		if time.Now().After(deadline) {
			t.Fatal("helper never started")
		}
		time.Sleep(10 * time.Millisecond)
	}
	cancel()
	select {
	case e = <-done:
		if !errors.Is(e, context.Canceled) {
			t.Fatal(e)
		}
	case <-time.After(3 * time.Second):
		t.Fatal("process not reaped")
	}
	time.Sleep(1200 * time.Millisecond)
	if _, e = os.Stat(filepath.Join(root, "late-write")); e == nil {
		t.Fatal("descendant survived cancellation")
	}
}

func TestAttemptScratchDoesNotExpandPublicationBudget(t *testing.T) {
	python, err := exec.LookPath("python3")
	if err != nil {
		t.Skip("python3 unavailable")
	}
	for _, tc := range []struct {
		name      string
		size      int64
		budget    int64
		wantError bool
	}{{"512-MiB temporary scratch", 512 << 20, 0, false}, {"scratch over default 1 GiB", MaxAttemptDisk + 1, 0, true}, {"measured historical scratch within production budget", 4495376302, 8 << 30, false}, {"configured large workspace", 2 << 30, MaxConfiguredAttemptDisk, false}, {"scratch over configured limit", MaxConfiguredAttemptDisk + 1, MaxConfiguredAttemptDisk, true}} {
		t.Run(tc.name, func(t *testing.T) {
			src := t.TempDir()
			pkg := filepath.Join(src, "moleculens", "adapter")
			if err := os.MkdirAll(pkg, 0700); err != nil {
				t.Fatal(err)
			}
			script := fmt.Sprintf("import time\nwith open('scratch', 'wb') as f:\n    f.truncate(%d)\ntime.sleep(1.2)\n", tc.size)
			if err := os.WriteFile(filepath.Join(pkg, "__main__.py"), []byte(script), 0600); err != nil {
				t.Fatal(err)
			}
			root := t.TempDir()
			r := Runner{Python: python, PythonPath: src, Root: root, Path: os.Getenv("PATH"), Build: "test", AttemptDisk: tc.budget}
			ctx, cancel := context.WithTimeout(context.Background(), 4*time.Second)
			defer cancel()
			err := r.command(ctx, root)
			if tc.wantError {
				if err == nil || !strings.Contains(err.Error(), "disk budget exceeded") {
					t.Fatalf("wanted scratch-budget rejection, got %v", err)
				}
			} else if err != nil {
				t.Fatalf("temporary scratch within its own budget was rejected: %v", err)
			}
		})
	}
	_, err = Load(t.TempDir(), &Manifest{Payload: "response.json", Files: []File{{Name: "response.json", Size: MaxArtifacts + 1}}})
	if err == nil || !strings.Contains(err.Error(), "artifact budget exceeded") {
		t.Fatalf("published artifacts must retain their smaller budget: %v", err)
	}
}

func TestWalkDirIgnoresTransientScratchUnlink(t *testing.T) {
	python, err := exec.LookPath("python3")
	if err != nil {
		t.Skip("python3 unavailable")
	}
	src := t.TempDir()
	pkg := filepath.Join(src, "moleculens", "adapter")
	if err := os.MkdirAll(pkg, 0700); err != nil {
		t.Fatal(err)
	}
	// Rapidly create and unlink files in scratch/ across multiple 500ms WalkDir ticks.
	script := `import os, pathlib, time
scratch = pathlib.Path('scratch')
scratch.mkdir(exist_ok=True)
end = time.monotonic() + 1.4
i = 0
while time.monotonic() < end:
    p = scratch / f'tmp_{i}.dat'
    p.write_bytes(b'x' * 64)
    p.unlink()
    i += 1
`
	if err := os.WriteFile(filepath.Join(pkg, "__main__.py"), []byte(script), 0600); err != nil {
		t.Fatal(err)
	}
	root := t.TempDir()
	r := Runner{Python: python, PythonPath: src, Root: root, Path: os.Getenv("PATH"), Build: "test"}
	ctx, cancel := context.WithTimeout(context.Background(), 5*time.Second)
	defer cancel()
	if err := r.command(ctx, root); err != nil {
		t.Fatalf("transient scratch unlink killed healthy adapter: %v", err)
	}
}

func TestFailedAttemptReclaimsScratchImmediately(t *testing.T) {
	python, err := exec.LookPath("python3")
	if err != nil {
		t.Skip("python3 unavailable")
	}
	src := t.TempDir()
	pkg := filepath.Join(src, "moleculens", "adapter")
	if err := os.MkdirAll(pkg, 0700); err != nil {
		t.Fatal(err)
	}
	script := `import pathlib, sys
scratch = pathlib.Path('scratch')
scratch.mkdir(exist_ok=True)
(scratch / 'big.tmp').write_bytes(b'0' * 4096)
sys.exit(2)
`
	if err := os.WriteFile(filepath.Join(pkg, "__main__.py"), []byte(script), 0600); err != nil {
		t.Fatal(err)
	}
	root := t.TempDir()
	r := Runner{Python: python, PythonPath: src, Root: root, Path: os.Getenv("PATH"), Build: "test", Timeout: 5 * time.Second}
	req := &contract.Request{Protocol: 1, Kind: "orbital", Key: strings.Repeat("a", 64), Compatibility: "psi4-2", InputSHA256: "in"}
	token := strings.Repeat("1", 32)
	_, err = r.Execute(context.Background(), req, token)
	if err == nil {
		t.Fatal("expected failure")
	}
	dir := filepath.Join(root, req.Key, token)
	if _, statErr := os.Stat(filepath.Join(dir, "scratch")); !os.IsNotExist(statErr) {
		t.Fatalf("failed attempt left scratch behind: %v", statErr)
	}
	if _, statErr := os.Stat(filepath.Join(dir, "request.json")); statErr != nil {
		t.Fatalf("request.json should be retained for forensics: %v", statErr)
	}
}

func TestWarmSessionReusesProcessAndRecoversFromTimeout(t *testing.T) {
	if err := validateWarmKinds(nil); err == nil {
		t.Fatal("empty kinds accepted for warm mode")
	}
	if err := validateWarmKinds([]string{"orbital"}); err == nil {
		t.Fatal("orbital kind accepted for warm mode")
	}
	if err := validateWarmKinds([]string{"conformer", "nomenclature"}); err != nil {
		t.Fatalf("short kinds rejected for warm mode: %v", err)
	}
	python, err := exec.LookPath("python3")
	if err != nil {
		t.Skip("python3 unavailable")
	}
	src := t.TempDir()
	pkg := filepath.Join(src, "moleculens", "adapter")
	if err := os.MkdirAll(pkg, 0700); err != nil {
		t.Fatal(err)
	}
	script := `import hashlib, json, os, pathlib, sys, time
assert 'DATABASE_URL' not in os.environ
proto_fd = os.dup(1)
os.dup2(2, 1)
sys.stdout = sys.stderr
out = os.fdopen(proto_fd, 'w', buffering=1)
for raw in sys.stdin:
    job = json.loads(raw)
    req = json.loads(pathlib.Path(job['request']).read_text())
    if req['input'] == 'hang':
        time.sleep(60)
    prov = json.loads(pathlib.Path(job['provenance']).read_text())
    prov['pid'] = str(os.getpid())
    odir = pathlib.Path(job['output'])
    payload = json.dumps({'displayName': 'ethanol', 'source': 'openclatura', 'verified': True, 'trace': []}).encode()
    (odir / 'response.json').write_bytes(payload)
    manifest = {
        'protocol': 1, 'kind': req['kind'], 'key': req['key'], 'token': job['token'],
        'compatibility': req['compatibility'], 'inputSha256': req['inputSha256'],
        'provenance': prov, 'payload': 'response.json', 'elapsedMs': 1.0,
        'files': [{'name': 'response.json', 'size': len(payload), 'sha256': hashlib.sha256(payload).hexdigest()}],
    }
    (odir / 'manifest.json').write_text(json.dumps(manifest))
    print('stray stdout print must not break protocol')
    out.write(json.dumps({'ok': True}) + '\n')
    out.flush()
`
	if err := os.WriteFile(filepath.Join(pkg, "__main__.py"), []byte(script), 0600); err != nil {
		t.Fatal(err)
	}
	t.Setenv("DATABASE_URL", "secret-must-not-leak")
	root := t.TempDir()
	r := Runner{
		Python:     python,
		PythonPath: src,
		Root:       root,
		Path:       os.Getenv("PATH"),
		Build:      "test",
		Timeout:    5 * time.Second,
		Kinds:      []string{"conformer", "nomenclature"},
		Provenance: map[string]string{"build": "test", "python": "3"},
		Warm:       true,
	}
	warm := newWarmSession(r)
	defer warm.Close()

	req1 := &contract.Request{Protocol: 1, Kind: "nomenclature", Key: strings.Repeat("b", 64), Compatibility: "openclatura-1", Input: "CCO", InputSHA256: "in1"}
	m1, err := r.executeAttempt(context.Background(), req1, strings.Repeat("1", 32), warm)
	if err != nil {
		t.Fatal(err)
	}
	m2, err := r.executeAttempt(context.Background(), req1, strings.Repeat("2", 32), warm)
	if err != nil {
		t.Fatal(err)
	}
	if m1.Provenance["pid"] == "" || m1.Provenance["pid"] != m2.Provenance["pid"] {
		t.Fatalf("warm worker did not reuse process: pid1=%q pid2=%q", m1.Provenance["pid"], m2.Provenance["pid"])
	}

	// Hanging job must timeout, SIGKILL warm process, and let next job respawn cleanly.
	hangReq := &contract.Request{Protocol: 1, Kind: "nomenclature", Key: strings.Repeat("c", 64), Compatibility: "openclatura-1", Input: "hang", InputSHA256: "in2"}
	shortCtx, cancel := context.WithTimeout(context.Background(), 600*time.Millisecond)
	defer cancel()
	if _, err = r.executeAttempt(shortCtx, hangReq, strings.Repeat("3", 32), warm); err == nil {
		t.Fatal("hanging warm job should have timed out")
	}

	m3, err := r.executeAttempt(context.Background(), req1, strings.Repeat("4", 32), warm)
	if err != nil {
		t.Fatalf("warm worker did not recover after kill: %v", err)
	}
	if m3.Provenance["pid"] == m1.Provenance["pid"] {
		t.Fatalf("expected new PID after timeout kill, still got %q", m3.Provenance["pid"])
	}
}

func TestPerKindTimeoutsAndCapabilities(t *testing.T) {
	r := Runner{Timeout: 2 * time.Hour}
	if got := r.timeoutFor("orbital"); got != 2*time.Hour {
		t.Fatalf("orbital timeout = %v, want 2h", got)
	}
	if got := r.timeoutFor("conformer"); got != 45*time.Second {
		t.Fatalf("conformer default timeout = %v, want 45s", got)
	}
	if got := r.timeoutFor("nomenclature"); got != 8*time.Second {
		t.Fatalf("nomenclature default timeout = %v, want 8s", got)
	}
	if got := r.timeoutFor("electrostatics"); got != 15*time.Minute {
		t.Fatalf("electrostatics default timeout = %v, want 15m", got)
	}
	r.KindTimeouts = map[string]time.Duration{"conformer": 30 * time.Second}
	if got := r.timeoutFor("conformer"); got != 30*time.Second {
		t.Fatalf("conformer override timeout = %v, want 30s", got)
	}

	shortCaps := requiredCapabilities(map[string]string{"conformer": "v", "nomenclature": "v"})
	if strings.Join(shortCaps, ",") != "rdkit,openclatura,java" {
		t.Fatalf("unexpected short capabilities: %v", shortCaps)
	}
	qmCaps := requiredCapabilities(map[string]string{"orbital": "v", "electrostatics": "v"})
	if strings.Join(qmCaps, ",") != "psi4,rdkit,xtb" {
		t.Fatalf("unexpected qm capabilities: %v", qmCaps)
	}
}

type fakeEvictStore struct {
	jobs        []*store.Job
	unavailable []string
}

func (f *fakeEvictStore) HeldAttempts(context.Context) (map[string]bool, error) {
	return map[string]bool{}, nil
}
func (f *fakeEvictStore) IsAttemptHeld(context.Context, string, string) (bool, error) {
	return false, nil
}
func (f *fakeEvictStore) ColdAvailableJobs(context.Context, time.Duration, int) ([]*store.Job, error) {
	return f.jobs, nil
}
func (f *fakeEvictStore) Unavailable(_ context.Context, j *store.Job) error {
	f.unavailable = append(f.unavailable, j.ID)
	return nil
}

func TestEvictColdMarksUnavailableAndRespectsPublicationUncertain(t *testing.T) {
	root := t.TempDir()
	k1, t1 := strings.Repeat("1", 64), strings.Repeat("a", 32)
	k2, t2 := strings.Repeat("2", 64), strings.Repeat("b", 32)
	p1 := filepath.Join(root, k1, t1)
	p2 := filepath.Join(root, k2, t2)
	if err := os.MkdirAll(p1, 0700); err != nil {
		t.Fatal(err)
	}
	if err := os.MkdirAll(p2, 0700); err != nil {
		t.Fatal(err)
	}
	os.WriteFile(filepath.Join(p1, "response.json"), []byte("cold"), 0600)
	os.WriteFile(filepath.Join(p2, "publication-uncertain"), []byte("uncertain"), 0600)

	fs := &fakeEvictStore{
		jobs: []*store.Job{
			{ID: "g_cold", Key: k1, Token: &t1},
			{ID: "g_uncertain", Key: k2, Token: &t2},
		},
	}
	// Request an impossible free target (1 EiB) so eviction runs against the test dir.
	evicted, err := EvictCold(context.Background(), fs, root, 1<<60, time.Hour, false)
	if err != nil || len(evicted) != 1 || evicted[0] != k1+"/"+t1 || len(fs.unavailable) != 0 {
		t.Fatalf("dry-run eviction mismatch: evicted=%v unavail=%v err=%v", evicted, fs.unavailable, err)
	}
	evicted, err = EvictCold(context.Background(), fs, root, 1<<60, time.Hour, true)
	if err != nil || len(evicted) != 1 || len(fs.unavailable) != 1 || fs.unavailable[0] != "g_cold" {
		t.Fatalf("apply eviction mismatch: evicted=%v unavail=%v err=%v", evicted, fs.unavailable, err)
	}
	if _, statErr := os.Stat(p1); !os.IsNotExist(statErr) {
		t.Fatalf("cold artifact dir was not removed: %v", statErr)
	}
	if _, statErr := os.Stat(p2); statErr != nil {
		t.Fatalf("publication-uncertain dir was improperly removed: %v", statErr)
	}
}
