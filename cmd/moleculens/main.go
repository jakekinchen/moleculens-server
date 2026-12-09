package main

import (
	"context"
	"flag"
	"fmt"
	"log/slog"
	"net/http"
	"os"
	"os/signal"
	"path/filepath"
	"strconv"
	"strings"
	"syscall"
	"time"

	"github.com/jakekinchen/moleculens-server/internal/engine"
	"github.com/jakekinchen/moleculens-server/internal/httpapi"
	"github.com/jakekinchen/moleculens-server/internal/store"
)

func env(k, def string) string {
	if s := os.Getenv(k); s != "" {
		return s
	}
	return def
}

func envInt(k string, def int) int {
	if s := os.Getenv(k); s != "" {
		if n, err := strconv.Atoi(strings.TrimSpace(s)); err == nil {
			return n
		}
	}
	return def
}

func envFloat(k string, def float64) float64 {
	if s := os.Getenv(k); s != "" {
		if f, err := strconv.ParseFloat(strings.TrimSpace(s), 64); err == nil {
			return f
		}
	}
	return def
}

func parseOrigins(raw string) []string {
	var out []string
	for _, part := range strings.Split(raw, ",") {
		if trimmed := strings.TrimSpace(part); trimmed != "" {
			out = append(out, trimmed)
		}
	}
	return out
}

func defaultDBMaxConns(mode string) int {
	switch mode {
	case "api":
		return 10
	case "worker":
		return 4
	case "gc", "migrate":
		return 2
	default:
		return 4
	}
}

func run() error {
	if len(os.Args) < 2 {
		return fmt.Errorf("usage: moleculens migrate|api|worker|gc")
	}
	mode := os.Args[1]
	fs := flag.NewFlagSet(mode, flag.ContinueOnError)
	addr := fs.String("listen", env("LISTEN_ADDR", ":8000"), "HTTP listen address")
	root := fs.String("artifacts", env("ARTIFACT_ROOT", "var/go-artifacts"), "new artifact root; separate from legacy")
	legacy := fs.String("legacy-artifacts", env("LEGACY_ARTIFACT_ROOT", "var/cache"), "read-only legacy artifact root")
	python := fs.String("python", env("ENGINE_PYTHON", "python"), "chemistry Python executable")
	pythonPath := fs.String("python-path", env("ENGINE_PYTHONPATH", "src"), "chemistry module source path")
	capacity := fs.Int("capacity", 100, "maximum pending plus running jobs")
	lease := fs.Duration("lease", 30*time.Second, "attempt lease")
	timeout := fs.Duration("timeout", 5*time.Minute, "default maximum attempt duration")
	orbitalTimeout := fs.Duration("orbital-timeout", 0, "override attempt duration for orbital jobs (0 uses --timeout)")
	electrostaticsTimeout := fs.Duration("electrostatics-timeout", 15*time.Minute, "maximum attempt duration for electrostatics jobs")
	conformerTimeout := fs.Duration("conformer-timeout", 45*time.Second, "maximum attempt duration for conformer jobs")
	nomenclatureTimeout := fs.Duration("nomenclature-timeout", 8*time.Second, "maximum attempt duration for nomenclature jobs")
	attemptDiskMiB := fs.Int64("attempt-disk-mib", 1024, "private attempt disk budget in MiB (1024..16384)")
	applyGC := fs.Bool("apply", false, "delete eligible orphan attempts (and cold LRU artifacts if enabled); gc defaults to dry run")
	evictTargetFreeGiB := fs.Uint64("evict-target-free-gib", 0, "optional LRU eviction target free space in GiB (0 disables cold eviction)")
	evictMinAge := fs.Duration("evict-min-age", 7*24*time.Hour, "minimum untouched age before a completed artifact is eligible for LRU eviction")
	quiesced := fs.Bool("quiesced", false, "serve existing jobs but refuse new admissions")
	kinds := fs.String("kinds", "", "worker operation kinds, comma-separated; empty serves all")
	warm := fs.Bool("warm", false, "keep a bounded persistent Python adapter for warm-compatible short/protein workers")
	psi4Threads := fs.Int("psi4-threads", envInt("PSI4_NUM_THREADS", 1), "Psi4/OpenMP/OpenBLAS thread count (1..32)")
	psi4MemoryMB := fs.Int("psi4-memory-mb", envInt("PSI4_MEMORY_MB", 1024), "Psi4 memory limit in MB (256..65536)")
	dbMaxConns := fs.Int("db-max-conns", envInt("DB_MAX_CONNS", defaultDBMaxConns(mode)), "maximum PostgreSQL pool connections (2..64)")
	maxRequests := fs.Int("max-requests", envInt("MAX_CONCURRENT_REQUESTS", 64), "maximum concurrent non-probe HTTP requests (4..1024)")
	maxReads := fs.Int("max-reads", envInt("MAX_CONCURRENT_READS", 4), "maximum concurrent artifact integrity reads (1..32)")
	admissionToken := fs.String("admission-token", env("ADMISSION_TOKEN", ""), "optional Bearer token required on POST /v1/* endpoints")
	submitRateRPM := fs.Float64("rate-submit-rpm", envFloat("RATE_SUBMIT_RPM", 30), "per-IP POST submission rate limit per minute (0 disables)")
	submitBurst := fs.Int("rate-submit-burst", envInt("RATE_SUBMIT_BURST", 10), "per-IP POST submission burst size")
	readRateRPM := fs.Float64("rate-read-rpm", envFloat("RATE_READ_RPM", 300), "per-IP GET poll/artifact rate limit per minute (0 disables)")
	readBurst := fs.Int("rate-read-burst", envInt("RATE_READ_BURST", 60), "per-IP GET poll/artifact burst size")
	if err := fs.Parse(os.Args[2:]); err != nil {
		return err
	}
	if *capacity < 1 || *capacity > 10000 {
		return fmt.Errorf("capacity must be 1..10000")
	}
	if *timeout < time.Second || *timeout > 2*time.Hour {
		return fmt.Errorf("timeout must be 1s..2h")
	}
	for name, d := range map[string]time.Duration{
		"orbital-timeout":        *orbitalTimeout,
		"electrostatics-timeout": *electrostaticsTimeout,
		"conformer-timeout":      *conformerTimeout,
		"nomenclature-timeout":   *nomenclatureTimeout,
	} {
		if d != 0 && (d < time.Second || d > 2*time.Hour) {
			return fmt.Errorf("%s must be 0 or 1s..2h", name)
		}
	}
	if *attemptDiskMiB < 1024 || *attemptDiskMiB > 16384 {
		return fmt.Errorf("attempt-disk-mib must be 1024..16384")
	}
	if *psi4Threads < 1 || *psi4Threads > 32 {
		return fmt.Errorf("psi4-threads must be 1..32")
	}
	if *psi4MemoryMB < 256 || *psi4MemoryMB > 65536 {
		return fmt.Errorf("psi4-memory-mb must be 256..65536")
	}
	if *dbMaxConns < 2 || *dbMaxConns > 64 {
		return fmt.Errorf("db-max-conns must be 2..64")
	}
	if *maxRequests < 4 || *maxRequests > 1024 {
		return fmt.Errorf("max-requests must be 4..1024")
	}
	if *maxReads < 1 || *maxReads > 32 {
		return fmt.Errorf("max-reads must be 1..32")
	}
	if *evictMinAge < time.Hour {
		return fmt.Errorf("evict-min-age must be at least 1h")
	}
	ctx, stop := signal.NotifyContext(context.Background(), os.Interrupt, syscall.SIGTERM)
	defer stop()
	dsn := os.Getenv("DATABASE_URL")
	if dsn == "" {
		return fmt.Errorf("DATABASE_URL required")
	}
	stmtTimeout := 5 * time.Second
	if mode == "migrate" {
		stmtTimeout = 5 * time.Minute
	}
	s, err := store.OpenWithOptions(ctx, dsn, store.Options{
		MaxConns:         int32(*dbMaxConns),
		StatementTimeout: stmtTimeout,
	})
	if err != nil {
		return err
	}
	defer s.Pool.Close()
	if mode == "migrate" {
		return s.Migrate(ctx)
	}
	if err = s.Check(ctx); err != nil {
		return fmt.Errorf("run explicit migrate first: %w", err)
	}
	*root, err = filepath.Abs(*root)
	if err != nil {
		return err
	}
	*legacy, err = filepath.Abs(*legacy)
	if err != nil {
		return err
	}
	if *root == *legacy {
		return fmt.Errorf("new and legacy artifact roots must differ")
	}
	*pythonPath, err = filepath.Abs(*pythonPath)
	if err != nil {
		return err
	}
	switch mode {
	case "gc":
		paths, e := engine.CollectOrphans(ctx, s, *root, *applyGC)
		for _, p := range paths {
			fmt.Println(p)
		}
		if e != nil {
			return e
		}
		if *evictTargetFreeGiB > 0 {
			evicted, evErr := engine.EvictCold(ctx, s, *root, *evictTargetFreeGiB<<30, *evictMinAge, *applyGC)
			for _, p := range evicted {
				fmt.Println("evict:", p)
			}
			return evErr
		}
		return nil
	case "worker":
		var selected []string
		if *kinds != "" {
			selected = strings.Split(*kinds, ",")
		}
		kindTimeouts := map[string]time.Duration{
			"electrostatics": *electrostaticsTimeout,
			"conformer":      *conformerTimeout,
			"nomenclature":   *nomenclatureTimeout,
		}
		if *orbitalTimeout > 0 {
			kindTimeouts["orbital"] = *orbitalTimeout
		}
		notifier := s.StartNotifier(ctx, store.ChannelJobs)
		defer func() {
			stop()
			<-notifier.Done()
		}()
		return (engine.Runner{
			Python:       *python,
			PythonPath:   *pythonPath,
			Root:         *root,
			Build:        env("ENGINE_BUILD", "local-unqualified"),
			Path:         os.Getenv("PATH"),
			Timeout:      *timeout,
			KindTimeouts: kindTimeouts,
			Kinds:        selected,
			AttemptDisk:  *attemptDiskMiB << 20,
			Psi4Threads:  *psi4Threads,
			Psi4MemoryMB: *psi4MemoryMB,
			Warm:         *warm,
			Notifier:     notifier,
		}).Worker(ctx, s, *lease)
	case "api":
		notifier := s.StartNotifier(ctx, store.ChannelJobDone)
		defer func() {
			stop()
			<-notifier.Done()
		}()
		a := &httpapi.API{
			Store:                 s,
			Notifier:              notifier,
			Root:                  *root,
			LegacyRoot:            *legacy,
			Capacity:              *capacity,
			Origins:               parseOrigins(env("ALLOWED_ORIGINS", "http://localhost:3000")),
			Quiesced:              *quiesced,
			MaxConcurrentRequests: *maxRequests,
			MaxConcurrentReads:    *maxReads,
			AdmissionToken:        *admissionToken,
			SubmitRatePerMin:      *submitRateRPM,
			SubmitBurst:           *submitBurst,
			ReadRatePerMin:        *readRateRPM,
			ReadBurst:             *readBurst,
		}
		server := &http.Server{
			Addr:              *addr,
			Handler:           a.Handler(),
			ReadHeaderTimeout: 5 * time.Second,
			ReadTimeout:       15 * time.Second,
			WriteTimeout:      30 * time.Second,
			IdleTimeout:       30 * time.Second,
			MaxHeaderBytes:    16 << 10,
		}
		done := make(chan error, 1)
		go func() {
			slog.Info("HTTP service listening",
				"address", *addr,
				"dbMaxConns", *dbMaxConns,
				"maxRequests", *maxRequests,
				"maxReads", *maxReads,
				"submitRateRPM", *submitRateRPM,
				"authEnabled", *admissionToken != "",
			)
			done <- server.ListenAndServe()
		}()
		select {
		case err = <-done:
			if err == http.ErrServerClosed {
				return nil
			}
			return err
		case <-ctx.Done():
			shutdown, cancel := context.WithTimeout(context.Background(), 20*time.Second)
			defer cancel()
			return server.Shutdown(shutdown)
		}
	default:
		return fmt.Errorf("unknown command %s", mode)
	}
}

func main() {
	if err := run(); err != nil {
		slog.Error("moleculens stopped", "error", err)
		os.Exit(1)
	}
}
