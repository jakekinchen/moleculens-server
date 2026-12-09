package engine

import (
	"context"
	"encoding/json"
	"errors"
	"fmt"
	"io/fs"
	"log/slog"
	"os"
	"os/exec"
	"path/filepath"
	"strconv"
	"strings"
	"sync"
	"sync/atomic"
	"syscall"
	"time"

	"github.com/jackc/pgx/v5"
	"github.com/jakekinchen/moleculens-server/internal/contract"
	"github.com/jakekinchen/moleculens-server/internal/store"
)

type ProcessFailure struct {
	Err       error
	Retryable bool
}

// Temporary engine scratch has its own bound; published artifacts stay smaller.
const MaxAttemptDisk = 1 << 30
const MaxConfiguredAttemptDisk = 16 << 30

func (e *ProcessFailure) Error() string { return "adapter process: " + e.Err.Error() }

func (e *ProcessFailure) Unwrap() error { return e.Err }

type Runner struct {
	Python       string
	PythonPath   string
	Root         string
	Build        string
	Path         string
	Timeout      time.Duration
	KindTimeouts map[string]time.Duration
	Kinds        []string
	AttemptDisk  int64
	Psi4Threads  int
	Psi4MemoryMB int
	Provenance   map[string]string
	Warm         bool
	Notifier     *store.Notifier
}

func (r Runner) timeoutFor(kind string) time.Duration {
	if d := r.KindTimeouts[kind]; d > 0 {
		return d
	}
	switch kind {
	case "nomenclature":
		return 8 * time.Second
	case "conformer":
		if r.Timeout > 0 && r.Timeout < 45*time.Second {
			return r.Timeout
		}
		return 45 * time.Second
	case "electrostatics":
		if r.Timeout > 0 && r.Timeout < 15*time.Minute {
			return r.Timeout
		}
		return 15 * time.Minute
	case "protein_pockets", "protein_electrostatics":
		if r.Timeout > 0 && r.Timeout < 60*time.Second {
			return r.Timeout
		}
		return 60 * time.Second
	case "protein_analyze", "protein_qm_zoom_extract", "protein_align", "protein_mutate_preview", "protein_ribbon", "protein_story_resolve":
		if r.Timeout > 0 && r.Timeout < 20*time.Second {
			return r.Timeout
		}
		return 20 * time.Second
	default:
		if r.Timeout > 0 {
			return r.Timeout
		}
		return 5 * time.Minute
	}
}

func requiredCapabilities(selected map[string]string) []string {
	need := map[string]bool{}
	for kind := range selected {
		switch kind {
		case "orbital":
			need["psi4"] = true
			need["rdkit"] = true
		case "electrostatics":
			need["rdkit"] = true
			need["xtb"] = true
		case "conformer":
			need["rdkit"] = true
		case "nomenclature":
			need["rdkit"] = true
			need["openclatura"] = true
			need["java"] = true
		}
	}
	var out []string
	for _, key := range []string{"psi4", "rdkit", "openclatura", "java", "xtb"} {
		if need[key] {
			out = append(out, key)
		}
	}
	return out
}

func (r Runner) attemptDisk() int64 {
	if r.AttemptDisk == 0 {
		return MaxAttemptDisk
	}
	return r.AttemptDisk
}

func (r Runner) psi4Threads() int {
	if r.Psi4Threads > 0 {
		return r.Psi4Threads
	}
	return 1
}

func (r Runner) psi4MemoryMB() int {
	if r.Psi4MemoryMB > 0 {
		return r.Psi4MemoryMB
	}
	return 1024
}

func workerVersions(kinds []string) (map[string]string, error) {
	selected := make(map[string]string)
	if len(kinds) == 0 {
		for kind, version := range contract.Versions {
			selected[kind] = version
		}
		return selected, nil
	}
	for _, value := range kinds {
		kind := strings.TrimSpace(value)
		version, ok := contract.Versions[kind]
		if !ok {
			return nil, fmt.Errorf("unknown worker kind %q", value)
		}
		selected[kind] = version
	}
	return selected, nil
}

type cappedLog struct {
	mu sync.Mutex
	f  *os.File
	n  int
}

func (w *cappedLog) Write(p []byte) (int, error) {
	w.mu.Lock()
	defer w.mu.Unlock()
	n := len(p)
	if w.n < 1<<20 {
		take := n
		if take > (1<<20)-w.n {
			take = (1 << 20) - w.n
		}
		_, e := w.f.Write(p[:take])
		if e != nil {
			return 0, e
		}
		w.n += take
	}
	return n, nil
}

func (r Runner) environment(root string) []string {
	threads := strconv.Itoa(r.psi4Threads())
	memMB := strconv.Itoa(r.psi4MemoryMB())
	return []string{
		"PATH=" + r.Path,
		"PYTHONPATH=" + r.PythonPath,
		"HOME=" + root,
		"TMPDIR=" + root,
		"LANG=C.UTF-8",
		"PYTHONNOUSERSITE=1",
		"PYTHONDONTWRITEBYTECODE=1",
		"ENGINE_BUILD=" + r.Build,
		"OMP_NUM_THREADS=" + threads,
		"OPENBLAS_NUM_THREADS=" + threads,
		"PSI4_NUM_THREADS=" + threads,
		"PSI4_MEMORY_MB=" + memMB,
	}
}

// checkDirBudget walks an active attempt directory to enforce the scratch disk
// limit and prohibit symlinks. Transient fs.ErrNotExist errors are ignored
// because chemistry subprocesses routinely unlink temp/scratch files during a run.
func checkDirBudget(dir string, limit int64) error {
	var size int64
	return filepath.WalkDir(dir, func(path string, d fs.DirEntry, e error) error {
		if e != nil {
			if errors.Is(e, fs.ErrNotExist) {
				return nil
			}
			return e
		}
		if d.Type()&os.ModeSymlink != 0 {
			return errors.New("adapter symlink prohibited")
		}
		if d.IsDir() {
			return nil
		}
		info, e := d.Info()
		if e != nil {
			if errors.Is(e, fs.ErrNotExist) {
				return nil
			}
			return e
		}
		size += info.Size()
		if size > limit {
			return errors.New("attempt disk budget exceeded")
		}
		return nil
	})
}

func (r Runner) command(ctx context.Context, dir string, args ...string) error {
	cmd := exec.Command(r.Python, append([]string{"-m", "moleculens.adapter"}, args...)...)
	cmd.Env = r.environment(dir)
	cmd.Dir = dir
	cmd.SysProcAttr = processAttributes()
	log, err := os.OpenFile(filepath.Join(dir, "adapter.log"), os.O_CREATE|os.O_EXCL|os.O_WRONLY, 0600)
	if err != nil {
		return err
	}
	defer log.Close()
	out := &cappedLog{f: log}
	cmd.Stdout = out
	cmd.Stderr = out
	if err = cmd.Start(); err != nil {
		return err
	}
	done := make(chan error, 1)
	go func() { done <- cmd.Wait() }()
	ticker := time.NewTicker(500 * time.Millisecond)
	defer ticker.Stop()
	// Always kill descendants before publishing, including after a successful leader exit.
	defer syscall.Kill(-cmd.Process.Pid, syscall.SIGKILL)
	for {
		select {
		case err = <-done:
			return err
		case <-ctx.Done():
			syscall.Kill(-cmd.Process.Pid, syscall.SIGKILL)
			<-done
			return ctx.Err()
		case <-ticker.C:
			if walkErr := checkDirBudget(dir, r.attemptDisk()); walkErr != nil {
				syscall.Kill(-cmd.Process.Pid, syscall.SIGKILL)
				<-done
				return walkErr
			}
		}
	}
}

func (r Runner) Probe(ctx context.Context) ([]byte, error) {
	dir, err := os.MkdirTemp(r.Root, "probe-")
	if err != nil {
		return nil, err
	}
	defer os.RemoveAll(dir)
	err = r.command(ctx, dir, "--probe", filepath.Join(dir, "probe.json"))
	if err != nil {
		return nil, err
	}
	return readBounded(filepath.Join(dir, "probe.json"), 128<<10)
}

func (r Runner) Execute(ctx context.Context, req *contract.Request, token string) (*Manifest, error) {
	return r.executeAttempt(ctx, req, token, nil)
}

func (r Runner) executeAttempt(ctx context.Context, req *contract.Request, token string, warm *warmSession) (*Manifest, error) {
	dir := filepath.Join(r.Root, req.Key, token)
	if err := os.MkdirAll(filepath.Dir(dir), 0700); err != nil {
		return nil, err
	}
	if err := os.Mkdir(dir, 0700); err != nil {
		return nil, err
	}
	b, err := json.Marshal(req)
	if err != nil {
		return nil, err
	}
	input := filepath.Join(dir, "request.json")
	if err = os.WriteFile(input, b, 0400); err != nil {
		return nil, err
	}
	var provenancePath string
	if len(r.Provenance) > 0 {
		pb, err := json.Marshal(r.Provenance)
		if err != nil {
			return nil, err
		}
		provenancePath = filepath.Join(dir, "provenance.json")
		if err = os.WriteFile(provenancePath, pb, 0400); err != nil {
			return nil, err
		}
	}
	deadline := r.timeoutFor(req.Kind)
	ctx, cancel := context.WithTimeout(ctx, deadline)
	defer cancel()
	if warm != nil {
		err = warm.Run(ctx, dir, input, token, provenancePath)
	} else {
		args := []string{"--request", input, "--output", dir, "--token", token}
		if provenancePath != "" {
			args = append(args, "--provenance", provenancePath)
		}
		err = r.command(ctx, dir, args...)
	}
	if err != nil {
		// Process group is already dead/reaped. Read any error detail, then reclaim
		// temporary scratch immediately so killed large jobs do not strand multi-GiB
		// files for 24h while request.json, adapter.log and error.json remain intact.
		detail, e := readBounded(filepath.Join(dir, "error.json"), 4096)
		_ = os.RemoveAll(filepath.Join(dir, "scratch"))
		if e == nil {
			return nil, fmt.Errorf("adapter: %s", detail)
		}
		var pf *ProcessFailure
		if errors.As(err, &pf) {
			return nil, pf
		}
		var exitError *exec.ExitError
		retryable := errors.Is(err, context.Canceled) || errors.As(err, &exitError)
		return nil, &ProcessFailure{Err: err, Retryable: retryable}
	}
	m, _, err := Validate(dir, req, token)
	if err != nil {
		return nil, err
	}
	if err = Seal(dir, m); err != nil {
		return nil, err
	}
	return m, nil
}

func (r Runner) Worker(ctx context.Context, s *store.Store, lease time.Duration) error {
	if r.attemptDisk() < MaxAttemptDisk || r.attemptDisk() > MaxConfiguredAttemptDisk {
		return errors.New("attempt disk budget must be 1..16 GiB")
	}
	selected, err := workerVersions(r.Kinds)
	if err != nil {
		return err
	}
	if r.Warm {
		if err = validateWarmKinds(r.Kinds); err != nil {
			return err
		}
	}
	if lease < 15*time.Second {
		return errors.New("lease must be at least 15 seconds")
	}
	if err := os.MkdirAll(r.Root, 0700); err != nil {
		return err
	}
	c, cancel := context.WithTimeout(ctx, 30*time.Second)
	caps, err := r.Probe(c)
	cancel()
	if err != nil {
		return fmt.Errorf("engine capability probe: %w", err)
	}
	var capmap map[string]string
	if err = json.Unmarshal(caps, &capmap); err != nil {
		return err
	}
	for _, key := range requiredCapabilities(selected) {
		if capmap[key] == "" || capmap[key] == "unavailable" {
			return fmt.Errorf("required chemistry capability missing: %s", key)
		}
	}
	// Cache the immutable startup provenance for per-attempt manifests so the
	// adapter does not re-import Psi4 or spawn java/xtb probes on every job.
	prov := make(map[string]string, len(capmap))
	for k, v := range capmap {
		prov[k] = v
	}
	r.Provenance = prov

	versions, _ := json.Marshal(selected)
	capmap["compatibility"] = string(versions)
	caps, _ = json.Marshal(capmap)
	owner := "worker-" + store.ID()
	heartbeatCtx, stop := context.WithCancel(ctx)
	defer stop()
	if err = s.Heartbeat(ctx, owner, caps); err != nil {
		return err
	}
	defer func() {
		cleanCtx, cleanCancel := context.WithTimeout(context.Background(), 2*time.Second)
		defer cleanCancel()
		if err := s.RemoveWorker(cleanCtx, owner); err != nil {
			slog.Warn("worker deregister failed", "owner", owner, "error", err)
		}
	}()
	go func() {
		t := time.NewTicker(5 * time.Second)
		defer t.Stop()
		for {
			select {
			case <-heartbeatCtx.Done():
				return
			case <-t.C:
				c, done := context.WithTimeout(heartbeatCtx, 5*time.Second)
				if err := s.Heartbeat(c, owner, caps); err != nil {
					slog.Warn("worker heartbeat failed", "error", err)
				}
				done()
			}
		}
	}()

	var warm *warmSession
	if r.Warm {
		warm = newWarmSession(r)
		defer warm.Close()
	}

	wakeCh, unsubscribe := r.Notifier.Subscribe("")
	defer unsubscribe()
	pollInterval := 250 * time.Millisecond
	if r.Notifier != nil {
		pollInterval = 2 * time.Second
	}

	var dbBackoff time.Duration
	lastPrune := time.Time{}

	for ctx.Err() == nil {
		if err = checkSpace(r.Root, uint64(r.attemptDisk())+StorageReserve); err != nil {
			slog.Warn("worker pausing claim: insufficient storage", "error", err)
			if !waitCtx(ctx, time.Second) {
				return nil
			}
			continue
		}
		if time.Since(lastPrune) >= 5*time.Minute {
			if err = s.PruneWorkers(ctx, time.Hour); err != nil {
				slog.Warn("stale worker prune failed", "error", err)
			} else {
				lastPrune = time.Now()
			}
		}
		if err = s.Reap(ctx, 3); err != nil {
			if ctx.Err() != nil {
				return nil
			}
			dbBackoff = nextBackoff(dbBackoff)
			slog.Warn("worker reap failed; retrying", "backoff", dbBackoff, "error", err)
			if !waitCtx(ctx, dbBackoff) {
				return nil
			}
			continue
		}
		j, e := s.ClaimCompatible(ctx, owner, lease, versions)
		if errors.Is(e, pgx.ErrNoRows) {
			dbBackoff = 0
			timer := time.NewTimer(pollInterval)
			select {
			case <-ctx.Done():
				timer.Stop()
				return nil
			case <-wakeCh:
				timer.Stop()
				continue
			case <-timer.C:
				continue
			}
		}
		if e != nil {
			if ctx.Err() != nil {
				return nil
			}
			dbBackoff = nextBackoff(dbBackoff)
			slog.Warn("worker claim failed; retrying", "backoff", dbBackoff, "error", e)
			if !waitCtx(ctx, dbBackoff) {
				return nil
			}
			continue
		}
		dbBackoff = 0
		var req contract.Request
		if e = json.Unmarshal(j.Request, &req); e != nil || req.Protocol != contract.Protocol || req.Key != j.Key || req.Kind != j.Kind || req.Key != req.Identity() {
			if failErr := s.Fail(ctx, j, "invalid stored request"); failErr != nil {
				slog.Error("failed marking invalid request", "job", j.ID, "error", failErr)
			}
			continue
		}

		attempt, cancelAttempt := context.WithCancel(ctx)
		var leaseLost atomic.Bool
		stopRenew := make(chan struct{})
		renewDone := make(chan struct{})
		go func() {
			defer close(renewDone)
			leaseExpiry := time.Now().Add(lease)
			normalInterval := lease / 3
			retryInterval := 2 * time.Second
			safetyMargin := 5 * time.Second
			timer := time.NewTimer(normalInterval)
			defer timer.Stop()
			for {
				select {
				case <-stopRenew:
					return
				case <-attempt.Done():
					return
				case <-timer.C:
					c, done := context.WithTimeout(attempt, 5*time.Second)
					e := s.Renew(c, j, lease)
					done()
					if e == nil {
						leaseExpiry = time.Now().Add(lease)
						timer.Reset(normalInterval)
						continue
					}
					if errors.Is(e, store.ErrFenced) || time.Until(leaseExpiry) <= safetyMargin {
						slog.Warn("lease lost; cancelling attempt", "job", j.ID, "error", e)
						leaseLost.Store(true)
						cancelAttempt()
						return
					}
					slog.Warn("transient lease renew failed; retrying before expiry", "job", j.ID, "remaining", time.Until(leaseExpiry).Round(time.Millisecond), "error", e)
					timer.Reset(retryInterval)
				}
			}
		}()

		m, runErr := r.executeAttempt(attempt, &req, *j.Token, warm)
		// Keep renewing through validation/sealing above; publication is immediate.
		if runErr == nil {
			b, marshalErr := json.Marshal(m)
			if marshalErr != nil {
				slog.Error("manifest marshal failed", "job", j.ID, "error", marshalErr)
			} else if leaseLost.Load() {
				slog.Error("lease lost before publication; retain attempt", "job", j.ID, "token", *j.Token)
			} else {
				// Use a bounded background context for Complete so a graceful SIGTERM
				// right after sealing does not discard finished work; SQL fencing still
				// rejects completion if the lease actually expired.
				pubCtx, pubCancel := context.WithTimeout(context.Background(), 5*time.Second)
				e = s.Complete(pubCtx, j, b)
				pubCancel()
				if e != nil {
					if !errors.Is(e, store.ErrFenced) {
						if writeErr := os.WriteFile(filepath.Join(r.Root, j.Key, *j.Token, "publication-uncertain"), []byte(j.ID), 0400); writeErr != nil {
							slog.Error("failed writing publication-uncertain marker", "job", j.ID, "token", *j.Token, "error", writeErr)
						}
					}
					slog.Error("publication unresolved; retain attempt", "job", j.ID, "token", *j.Token, "error", e)
				}
			}
		} else {
			c, done := context.WithTimeout(context.Background(), 5*time.Second)
			var processFailure *ProcessFailure
			if attempt.Err() != nil || (errors.As(runErr, &processFailure) && processFailure.Retryable) {
				e = s.Retry(c, j, runErr.Error(), 3)
			} else {
				e = s.Fail(c, j, runErr.Error())
			}
			done()
			slog.Error("attempt failed", "job", j.ID, "error", runErr, "transitionError", e)
		}
		close(stopRenew)
		cancelAttempt()
		<-renewDone
	}
	return nil
}

func waitCtx(ctx context.Context, d time.Duration) bool {
	t := time.NewTimer(d)
	defer t.Stop()
	select {
	case <-ctx.Done():
		return false
	case <-t.C:
		return true
	}
}

func nextBackoff(prev time.Duration) time.Duration {
	if prev <= 0 {
		return 500 * time.Millisecond
	}
	next := prev * 2
	if next > 5*time.Second {
		return 5 * time.Second
	}
	return next
}
