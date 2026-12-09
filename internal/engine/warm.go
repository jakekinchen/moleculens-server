package engine

import (
	"bufio"
	"context"
	"encoding/json"
	"errors"
	"fmt"
	"io"
	"os"
	"os/exec"
	"path/filepath"
	"sync"
	"syscall"
	"time"

	"github.com/jakekinchen/moleculens-server/internal/contract"
)

const warmMaxJobs = 200

type warmRequest struct {
	Request    string `json:"request"`
	Output     string `json:"output"`
	Token      string `json:"token"`
	Provenance string `json:"provenance,omitempty"`
}

type warmResponse struct {
	OK      bool   `json:"ok"`
	Recycle bool   `json:"recycle,omitempty"`
	Error   string `json:"error,omitempty"`
}

type switchableLog struct {
	mu  sync.Mutex
	cur *cappedLog
}

func (s *switchableLog) Set(l *cappedLog) {
	s.mu.Lock()
	s.cur = l
	s.mu.Unlock()
}

func (s *switchableLog) Write(p []byte) (int, error) {
	s.mu.Lock()
	defer s.mu.Unlock()
	if s.cur != nil {
		return s.cur.Write(p)
	}
	return len(p), nil
}

// warmSession supervises one persistent short-kind (conformer/nomenclature)
// Python adapter process over stdio. Timeouts, cancellations, disk-budget
// overruns, crashes, or periodic recycle thresholds SIGKILL its process group
// and spawn a clean replacement on the next job.
type warmSession struct {
	runner   Runner
	workDir  string
	cmd      *exec.Cmd
	stdin    io.WriteCloser
	stdout   *bufio.Reader
	stderr   *switchableLog
	waitDone chan error
	jobs     int
}

func validateWarmKinds(kinds []string) error {
	if len(kinds) == 0 {
		return errors.New("warm worker mode requires explicit --kinds limited to warm-compatible kinds")
	}
	selected, err := workerVersions(kinds)
	if err != nil {
		return err
	}
	for kind := range selected {
		if !contract.IsWarmKind(kind) {
			return fmt.Errorf("warm worker mode does not allow kind %q", kind)
		}
	}
	return nil
}

func newWarmSession(r Runner) *warmSession {
	return &warmSession{runner: r, stderr: &switchableLog{}}
}

func (w *warmSession) start() error {
	if w.cmd != nil {
		return nil
	}
	workDir, err := os.MkdirTemp(w.runner.Root, "warm-")
	if err != nil {
		return err
	}
	cmd := exec.Command(w.runner.Python, "-m", "moleculens.adapter", "--serve-stdio")
	cmd.Env = w.runner.environment(workDir)
	cmd.Dir = workDir
	cmd.SysProcAttr = processAttributes()
	stdin, err := cmd.StdinPipe()
	if err != nil {
		_ = os.RemoveAll(workDir)
		return err
	}
	stdout, err := cmd.StdoutPipe()
	if err != nil {
		_ = stdin.Close()
		_ = os.RemoveAll(workDir)
		return err
	}
	cmd.Stderr = w.stderr
	if err = cmd.Start(); err != nil {
		_ = stdin.Close()
		_ = stdout.Close()
		_ = os.RemoveAll(workDir)
		return err
	}
	waitDone := make(chan error, 1)
	go func() { waitDone <- cmd.Wait() }()
	w.workDir = workDir
	w.cmd = cmd
	w.stdin = stdin
	w.stdout = bufio.NewReaderSize(stdout, 64<<10)
	w.waitDone = waitDone
	w.jobs = 0
	return nil
}

func (w *warmSession) kill() {
	if w.cmd == nil {
		return
	}
	pid := w.cmd.Process.Pid
	_ = w.stdin.Close()
	_ = syscall.Kill(-pid, syscall.SIGKILL)
	<-w.waitDone
	if w.workDir != "" {
		_ = os.RemoveAll(w.workDir)
	}
	w.workDir = ""
	w.cmd = nil
	w.stdin = nil
	w.stdout = nil
	w.waitDone = nil
	w.jobs = 0
}

func (w *warmSession) Close() {
	if w == nil || w.cmd == nil {
		return
	}
	pid := w.cmd.Process.Pid
	_ = w.stdin.Close()
	timer := time.NewTimer(2 * time.Second)
	defer timer.Stop()
	select {
	case <-w.waitDone:
		_ = syscall.Kill(-pid, syscall.SIGKILL)
	case <-timer.C:
		_ = syscall.Kill(-pid, syscall.SIGKILL)
		<-w.waitDone
	}
	if w.workDir != "" {
		_ = os.RemoveAll(w.workDir)
	}
	w.workDir = ""
	w.cmd = nil
	w.stdin = nil
	w.stdout = nil
	w.waitDone = nil
	w.jobs = 0
}

func (w *warmSession) Run(ctx context.Context, dir, input, token, provenancePath string) error {
	if err := w.start(); err != nil {
		return err
	}
	logFile, err := os.OpenFile(filepath.Join(dir, "adapter.log"), os.O_CREATE|os.O_EXCL|os.O_WRONLY, 0600)
	if err != nil {
		return err
	}
	defer logFile.Close()
	w.stderr.Set(&cappedLog{f: logFile})
	defer w.stderr.Set(nil)

	line, err := json.Marshal(warmRequest{
		Request:    input,
		Output:     dir,
		Token:      token,
		Provenance: provenancePath,
	})
	if err != nil {
		return err
	}
	line = append(line, '\n')
	if _, err = w.stdin.Write(line); err != nil {
		w.kill()
		return &ProcessFailure{Err: err, Retryable: true}
	}

	type readResult struct {
		line []byte
		err  error
	}
	replyCh := make(chan readResult, 1)
	go func() {
		b, e := w.stdout.ReadBytes('\n')
		replyCh <- readResult{line: b, err: e}
	}()

	ticker := time.NewTicker(500 * time.Millisecond)
	defer ticker.Stop()

	for {
		select {
		case res := <-replyCh:
			if res.err != nil {
				w.kill()
				return &ProcessFailure{Err: res.err, Retryable: true}
			}
			var resp warmResponse
			if err = json.Unmarshal(res.line, &resp); err != nil {
				w.kill()
				return &ProcessFailure{Err: fmt.Errorf("invalid warm adapter reply: %w", err), Retryable: true}
			}
			w.jobs++
			if resp.Recycle || w.jobs >= warmMaxJobs {
				w.Close()
			}
			if !resp.OK {
				if resp.Error != "" {
					return errors.New(resp.Error)
				}
				return errors.New("adapter reported failure")
			}
			return nil
		case <-ctx.Done():
			w.kill()
			<-replyCh
			return ctx.Err()
		case <-ticker.C:
			if walkErr := checkDirBudget(dir, w.runner.attemptDisk()); walkErr != nil {
				w.kill()
				<-replyCh
				return walkErr
			}
		}
	}
}
