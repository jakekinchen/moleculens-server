package httpapi

import (
	"context"
	"crypto/rand"
	"crypto/subtle"
	"encoding/hex"
	"encoding/json"
	"errors"
	"io"
	"log/slog"
	"mime"
	"net/http"
	"os"
	"path/filepath"
	"runtime/debug"
	"strconv"
	"strings"
	"sync"
	"time"

	"github.com/jackc/pgx/v5"
	"github.com/jakekinchen/moleculens-server/internal/contract"
	"github.com/jakekinchen/moleculens-server/internal/engine"
	"github.com/jakekinchen/moleculens-server/internal/store"
)

const (
	defaultMaxConcurrentRequests = 64
	defaultMaxConcurrentReads    = 4
)

var errReadCapacity = errors.New("result read capacity reached")

// JobStore abstracts the durable PostgreSQL operations required by the HTTP API.
type JobStore interface {
	Ready(ctx context.Context, versions string) error
	Counts(ctx context.Context) (store.JobCounts, error)
	ActiveWorkers(ctx context.Context) (int, error)
	Admit(ctx context.Context, kind, key string, request []byte, limit int) (*store.Job, bool, error)
	Get(ctx context.Context, id, kind string) (*store.Job, error)
	Cached(ctx context.Context, key, kind string) (*store.Job, error)
	Unavailable(ctx context.Context, j *store.Job) error
	TouchAccess(ctx context.Context, id string) error
	Legacy(ctx context.Context, id, kind string) (*store.LegacyJob, error)
	LegacyArtifacts(ctx context.Context, key, kind string) ([]string, map[string]any, error)
}

type API struct {
	Store                 JobStore
	Notifier              *store.Notifier
	Root, LegacyRoot      string
	Capacity              int
	Origins               []string
	Quiesced              bool
	MaxConcurrentRequests int
	MaxConcurrentReads    int
	AdmissionToken        string
	SubmitRatePerMin      float64
	SubmitBurst           int
	ReadRatePerMin        float64
	ReadBurst             int

	initOnce      sync.Once
	reqSlots      chan struct{}
	readSlots     chan struct{}
	touchSlots    chan struct{}
	submitLimiter *ipRateLimiter
	readLimiter   *ipRateLimiter
	metrics       *metricsRegistry
}

type errorDetail struct {
	Code    string `json:"code"`
	Message string `json:"message"`
}

type errorEnvelope struct {
	Detail errorDetail `json:"detail"`
}

type liveResponse struct {
	Status string `json:"status"`
}

type healthResponse struct {
	Status   string `json:"status"`
	Version  string `json:"version"`
	Database bool   `json:"database"`
	CacheDir bool   `json:"cacheDir"`
}

type cacheMetricsResponse struct {
	Scope   string `json:"scope"`
	Pending int    `json:"pending"`
	Running int    `json:"running"`
	Done    int    `json:"done"`
	Error   int    `json:"error"`
}

type standardJobResponse struct {
	JobID         string          `json:"jobId"`
	CacheKey      string          `json:"cacheKey"`
	Status        string          `json:"status"`
	Cached        bool            `json:"cached"`
	CreatedAt     time.Time       `json:"createdAt"`
	ErrorMessage  *string         `json:"errorMessage"`
	ComputeTimeMs *float64        `json:"computeTimeMs,omitempty"`
	Result        json.RawMessage `json:"result,omitempty"`
}

func (a *API) init() {
	a.initOnce.Do(func() {
		reqLimit := a.MaxConcurrentRequests
		if reqLimit <= 0 {
			reqLimit = defaultMaxConcurrentRequests
		}
		readLimit := a.MaxConcurrentReads
		if readLimit <= 0 {
			readLimit = defaultMaxConcurrentReads
		}
		a.reqSlots = make(chan struct{}, reqLimit)
		a.readSlots = make(chan struct{}, readLimit)
		a.touchSlots = make(chan struct{}, 16)
		a.submitLimiter = newIPRateLimiter(a.SubmitRatePerMin, a.SubmitBurst)
		a.readLimiter = newIPRateLimiter(a.ReadRatePerMin, a.ReadBurst)
		a.metrics = newMetricsRegistry()
	})
}

func (a *API) acquireRead() (func(), error) {
	a.init()
	select {
	case a.readSlots <- struct{}{}:
		return func() { <-a.readSlots }, nil
	default:
		return nil, errReadCapacity
	}
}

func (a *API) touchAccessAsync(id string) {
	if id == "" || a.Store == nil {
		return
	}
	select {
	case a.touchSlots <- struct{}{}:
		go func() {
			defer func() { <-a.touchSlots }()
			c, cancel := context.WithTimeout(context.Background(), 2*time.Second)
			defer cancel()
			if err := a.Store.TouchAccess(c, id); err != nil {
				slog.Debug("touch access failed", "job", id, "error", err)
			}
		}()
	default:
	}
}

type statusRecorder struct {
	http.ResponseWriter
	status int
	bytes  int
}

func (r *statusRecorder) WriteHeader(code int) {
	if r.status == 0 {
		r.status = code
	}
	r.ResponseWriter.WriteHeader(code)
}

func (r *statusRecorder) Write(p []byte) (int, error) {
	if r.status == 0 {
		r.status = http.StatusOK
	}
	n, err := r.ResponseWriter.Write(p)
	r.bytes += n
	return n, err
}

func (r *statusRecorder) Unwrap() http.ResponseWriter { return r.ResponseWriter }

func write(w http.ResponseWriter, status int, v any) {
	w.Header().Set("Content-Type", "application/json")
	w.Header().Set("Cache-Control", "no-store")
	w.WriteHeader(status)
	if err := json.NewEncoder(w).Encode(v); err != nil {
		slog.Debug("HTTP JSON write failed", "status", status, "error", err)
	}
}

func failure(w http.ResponseWriter, status int, code, msg string) {
	write(w, status, errorEnvelope{Detail: errorDetail{Code: code, Message: msg}})
}

func resultFailure(w http.ResponseWriter, err error, unavailable string) {
	if errors.Is(err, errReadCapacity) {
		w.Header().Set("Retry-After", "1")
		failure(w, 503, "busy", "Result read capacity reached")
		return
	}
	failure(w, 503, "result_unavailable", unavailable)
}

func (a *API) allowedOrigin(origin string) (string, bool) {
	if origin == "" {
		return "", false
	}
	for _, raw := range a.Origins {
		o := strings.TrimSpace(raw)
		if o == "" {
			continue
		}
		if o == "*" || o == origin {
			return o, true
		}
	}
	return "", false
}

func sanitizeRequestID(raw string) string {
	s := strings.TrimSpace(raw)
	if len(s) > 0 && len(s) <= 64 {
		valid := true
		for _, c := range s {
			if !(c >= 'a' && c <= 'z' || c >= 'A' && c <= 'Z' || c >= '0' && c <= '9' || c == '-' || c == '_' || c == '.') {
				valid = false
				break
			}
		}
		if valid {
			return s
		}
	}
	b := make([]byte, 8)
	_, _ = rand.Read(b)
	return hex.EncodeToString(b)
}

func (a *API) checkAdmissionAuth(r *http.Request) bool {
	if a.AdmissionToken == "" {
		return true
	}
	auth := r.Header.Get("Authorization")
	const prefix = "Bearer "
	if !strings.HasPrefix(auth, prefix) {
		return false
	}
	given := auth[len(prefix):]
	return subtle.ConstantTimeCompare([]byte(given), []byte(a.AdmissionToken)) == 1
}

func (a *API) Handler() http.Handler {
	a.init()

	// Health and readiness probes stay outside the request concurrency cap and
	// rate limiters so busy compute traffic never causes false probe failures.
	probeMux := http.NewServeMux()
	probeMux.HandleFunc("GET /live", func(w http.ResponseWriter, r *http.Request) {
		write(w, 200, liveResponse{Status: "alive"})
	})
	health := func(w http.ResponseWriter, r *http.Request) {
		c, cancel := context.WithTimeout(r.Context(), 3*time.Second)
		defer cancel()
		versions, _ := json.Marshal(contract.Versions)
		err := a.Store.Ready(c, string(versions))
		if err == nil {
			err = engine.CheckSpace(a.Root)
		}
		if err != nil {
			slog.Warn("readiness check failed", "error", err)
			failure(w, 503, "not_ready", "No ready chemistry worker or database unavailable")
			return
		}
		write(w, 200, healthResponse{Status: "healthy", Version: "go-2", Database: true, CacheDir: true})
	}
	probeMux.HandleFunc("GET /health", health)
	probeMux.HandleFunc("GET /ready", health)

	apiMux := http.NewServeMux()
	for path, kind := range map[string]string{"orbitals": "orbital", "electrostatics": "electrostatics", "conformers": "conformer"} {
		apiMux.HandleFunc("POST /v1/"+path+"/compute", func(w http.ResponseWriter, r *http.Request) { a.submit(w, r, kind) })
		apiMux.HandleFunc("GET /v1/"+path+"/jobs/{id}", func(w http.ResponseWriter, r *http.Request) { a.get(w, r, kind) })
		apiMux.HandleFunc("GET /v1/"+path+"/artifacts/{key}/{file}", func(w http.ResponseWriter, r *http.Request) { a.artifact(w, r, kind) })
	}
	apiMux.HandleFunc("POST /v1/nomenclature/explain", func(w http.ResponseWriter, r *http.Request) { a.submit(w, r, "nomenclature") })
	// This metric describes durable current jobs; it does not fabricate legacy
	// in-process cache-hit counters across service restarts.
	apiMux.HandleFunc("GET /metrics/cache", func(w http.ResponseWriter, r *http.Request) {
		counts, err := a.Store.Counts(r.Context())
		if err != nil {
			slog.Error("cache metrics query failed", "error", err)
			failure(w, 503, "database_unavailable", "Metrics unavailable")
			return
		}
		write(w, 200, cacheMetricsResponse{
			Scope:   "durable_jobs",
			Pending: counts.Pending,
			Running: counts.Running,
			Done:    counts.Done,
			Error:   counts.Error,
		})
	})
	apiMux.HandleFunc("GET /metrics", func(w http.ResponseWriter, r *http.Request) {
		c, cancel := context.WithTimeout(r.Context(), 3*time.Second)
		defer cancel()
		counts, cErr := a.Store.Counts(c)
		active, wErr := a.Store.ActiveWorkers(c)
		freeBytes, totalBytes, dErr := engine.SpaceStats(a.Root)
		w.Header().Set("Content-Type", "text/plain; version=0.0.4; charset=utf-8")
		w.Header().Set("Cache-Control", "no-store")
		w.WriteHeader(http.StatusOK)
		a.metrics.writePrometheus(w, counts.Pending, counts.Running, counts.Done, counts.Error, active, cErr == nil && wErr == nil, freeBytes, totalBytes, dErr == nil)
	})

	guardedAPI := http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {
		if r.Method == http.MethodPost {
			if ok, retry := a.submitLimiter.Allow(clientIP(r)); !ok {
				a.metrics.recordRateLimit("submit")
				w.Header().Set("Retry-After", strconv.Itoa(retry))
				failure(w, 429, "rate_limited", "Submission rate limit exceeded")
				return
			}
		} else if !strings.HasPrefix(r.URL.Path, "/metrics") {
			if ok, retry := a.readLimiter.Allow(clientIP(r)); !ok {
				a.metrics.recordRateLimit("read")
				w.Header().Set("Retry-After", strconv.Itoa(retry))
				failure(w, 429, "rate_limited", "Request rate limit exceeded")
				return
			}
		}
		select {
		case a.reqSlots <- struct{}{}:
			defer func() { <-a.reqSlots }()
		default:
			w.Header().Set("Retry-After", "1")
			failure(w, 429, "busy", "HTTP capacity reached")
			return
		}
		apiMux.ServeHTTP(w, r)
	})

	probeMux.Handle("/", guardedAPI)

	return http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {
		start := time.Now()
		reqID := sanitizeRequestID(r.Header.Get("X-Request-Id"))
		rec := &statusRecorder{ResponseWriter: w}
		rec.Header().Set("X-Request-Id", reqID)
		if len(a.Origins) > 0 {
			rec.Header().Add("Vary", "Origin")
		}
		if matched, ok := a.allowedOrigin(r.Header.Get("Origin")); ok {
			rec.Header().Set("Access-Control-Allow-Origin", matched)
			rec.Header().Set("Access-Control-Allow-Methods", "GET, POST, OPTIONS")
			allowHeaders := "Content-Type, X-Request-Id"
			if a.AdmissionToken != "" {
				allowHeaders += ", Authorization"
			}
			rec.Header().Set("Access-Control-Allow-Headers", allowHeaders)
		}
		if r.Method == http.MethodOptions {
			rec.WriteHeader(http.StatusNoContent)
			return
		}
		defer func() {
			if pv := recover(); pv != nil {
				slog.Error("HTTP handler panic", "requestId", reqID, "method", r.Method, "path", r.URL.Path, "panic", pv, "stack", string(debug.Stack()))
				if rec.status == 0 {
					failure(rec, http.StatusInternalServerError, "internal_error", "Internal server error")
				}
			}
			status := rec.status
			if status == 0 {
				status = http.StatusOK
			}
			dur := time.Since(start)
			a.metrics.observeRequest(r.Method, normalizeRoute(r.URL.Path), status, dur)
			if r.URL.Path != "/live" || status >= 400 {
				level := slog.LevelInfo
				if status >= 500 {
					level = slog.LevelWarn
				}
				slog.Log(r.Context(), level, "http request",
					"requestId", reqID,
					"method", r.Method,
					"path", r.URL.Path,
					"status", status,
					"bytes", rec.bytes,
					"durationMs", dur.Milliseconds(),
				)
			}
		}()
		probeMux.ServeHTTP(rec, r)
	})
}

func (a *API) submit(w http.ResponseWriter, r *http.Request, kind string) {
	if !a.checkAdmissionAuth(r) {
		failure(w, 401, "unauthorized", "Valid admission credentials required")
		return
	}
	if a.Quiesced {
		failure(w, 503, "quiesced", "Admission is stopped for maintenance")
		return
	}
	if err := engine.CheckSpace(a.Root); err != nil {
		slog.Warn("admission blocked: insufficient artifact storage", "kind", kind, "error", err)
		failure(w, 503, "storage_unavailable", "Artifact storage unavailable")
		return
	}
	data, err := io.ReadAll(http.MaxBytesReader(w, r.Body, 4_000_000))
	if err != nil {
		if r.Context().Err() != nil {
			return
		}
		var maxErr *http.MaxBytesError
		if errors.As(err, &maxErr) {
			failure(w, 413, "body_too_large", "Request exceeds limit")
			return
		}
		failure(w, 400, "invalid_request", "Could not read request body")
		return
	}
	req, err := contract.Normalize(kind, data)
	if err != nil {
		status := 422
		if strings.HasPrefix(err.Error(), "SDF:") {
			status = 400
		}
		failure(w, status, "invalid_request", err.Error())
		return
	}
	body, err := json.Marshal(req)
	if err != nil {
		failure(w, 500, "encoding_error", "Could not encode request")
		return
	}
	var j *store.Job
	var cached bool
	var cachedPayload []byte
	var cachedManifest *engine.Manifest
	// A corrupt cache pointer is invalidated independently, then one bounded
	// admission retry creates/reuses a fresh job. Historical done is unchanged.
	for attempt := 0; attempt < 2; attempt++ {
		j, cached, err = a.Store.Admit(r.Context(), kind, req.Key, body, a.Capacity)
		if err != nil {
			if errors.Is(err, store.ErrFull) {
				w.Header().Set("Retry-After", "2")
				failure(w, 429, "queue_full", err.Error())
			} else {
				slog.Error("job admission failed", "kind", kind, "key", req.Key, "error", err)
				failure(w, 503, "database_unavailable", "Admission unavailable")
			}
			return
		}
		if cached {
			p, m, pErr := a.payload(j)
			if pErr != nil {
				if errors.Is(pErr, errReadCapacity) {
					resultFailure(w, pErr, "Result unavailable")
					return
				}
				slog.Warn("cached artifact failed integrity check; invalidating", "job", j.ID, "key", j.Key, "error", pErr)
				if e := a.Store.Unavailable(r.Context(), j); e != nil {
					slog.Error("failed marking job unavailable", "job", j.ID, "error", e)
					failure(w, 503, "result_unavailable", "Result unavailable")
					return
				}
				continue
			}
			cachedPayload, cachedManifest = p, m
			a.touchAccessAsync(j.ID)
		}
		break
	}
	a.metrics.recordCache(kind, cached)

	wait := time.Duration(req.WaitMS) * time.Millisecond
	if kind == "nomenclature" {
		wait = 9 * time.Second
	}
	if wait > 0 && j.State != "done" && j.State != "error" {
		wakeCh, unsub := a.Notifier.Subscribe(j.ID)
		defer unsub()
		// Re-check once after subscribing so completions racing with Subscribe are never missed.
		j, err = a.Store.Get(r.Context(), j.ID, kind)
		if err != nil {
			slog.Error("job poll failed", "job", j.ID, "kind", kind, "error", err)
			failure(w, 503, "database_unavailable", "Polling unavailable")
			return
		}
		if j.State != "done" && j.State != "error" {
			deadline := time.NewTimer(wait)
			defer deadline.Stop()
			pollInterval := 50 * time.Millisecond
			if a.Notifier != nil {
				pollInterval = time.Second
			}
			ticker := time.NewTicker(pollInterval)
			defer ticker.Stop()
		waitLoop:
			for j.State != "done" && j.State != "error" {
				select {
				case <-r.Context().Done():
					return
				case <-deadline.C:
					break waitLoop
				case <-wakeCh:
					j, err = a.Store.Get(r.Context(), j.ID, kind)
					if err != nil {
						slog.Error("job poll failed after notification", "job", j.ID, "kind", kind, "error", err)
						failure(w, 503, "database_unavailable", "Polling unavailable")
						return
					}
				case <-ticker.C:
					j, err = a.Store.Get(r.Context(), j.ID, kind)
					if err != nil {
						slog.Error("job poll failed", "job", j.ID, "kind", kind, "error", err)
						failure(w, 503, "database_unavailable", "Polling unavailable")
						return
					}
				}
			}
		}
	}
	if kind == "nomenclature" {
		if j.State == "done" {
			p := cachedPayload
			if p == nil {
				var e error
				p, _, e = a.payload(j)
				if e != nil {
					if !errors.Is(e, errReadCapacity) {
						slog.Warn("nomenclature result unavailable", "job", j.ID, "error", e)
					}
					resultFailure(w, e, "Naming result unavailable")
					return
				}
			}
			write(w, 200, json.RawMessage(p))
			return
		}
		if j.State == "error" {
			status, code, msg := parseNomenclatureError(j.Error)
			failure(w, status, code, msg)
			return
		}
		failure(w, 503, "naming_busy", "Naming job is still pending; retry the same request")
		return
	}
	a.respond(w, r, j, cached, cachedPayload, cachedManifest)
}

func message(p *string) string {
	if p == nil {
		return ""
	}
	return *p
}

type adapterErrorDetail struct {
	Code       string `json:"code"`
	Message    string `json:"message"`
	HTTPStatus int    `json:"httpStatus"`
}

func parseAdapterError(raw string) (adapterErrorDetail, bool) {
	if !strings.HasPrefix(raw, "adapter: ") {
		return adapterErrorDetail{}, false
	}
	var detail adapterErrorDetail
	if json.Unmarshal([]byte(strings.TrimPrefix(raw, "adapter: ")), &detail) != nil {
		return adapterErrorDetail{}, false
	}
	return detail, true
}

func parseNomenclatureError(p *string) (int, string, string) {
	raw := message(p)
	if detail, ok := parseAdapterError(raw); ok {
		status := 422
		if detail.HTTPStatus == 500 {
			status = 500
		}
		return status, detail.Code, detail.Message
	}
	return 422, "naming_failed", sanitizeProcessError(raw)
}

func sanitizeProcessError(raw string) string {
	if !strings.HasPrefix(raw, "adapter process: ") {
		return raw
	}
	body := strings.TrimPrefix(raw, "adapter process: ")
	if strings.Contains(body, "context deadline exceeded") {
		return "Calculation exceeded time limit"
	}
	if strings.Contains(body, "attempt disk budget exceeded") {
		return "Calculation exceeded scratch storage budget"
	}
	if strings.Contains(body, "/") || strings.Contains(body, "lstat ") {
		return "Chemistry process failed; retry the request"
	}
	return raw
}

func formatPublicError(p *string) *string {
	if p == nil {
		return nil
	}
	raw := *p
	if detail, ok := parseAdapterError(raw); ok && detail.Message != "" {
		msg := detail.Message
		return &msg
	}
	clean := sanitizeProcessError(raw)
	return &clean
}

func (a *API) payload(j *store.Job) ([]byte, *engine.Manifest, error) {
	release, err := a.acquireRead()
	if err != nil {
		return nil, nil, err
	}
	defer release()
	var m engine.Manifest
	if err := json.Unmarshal(j.Manifest, &m); err != nil {
		return nil, nil, err
	}
	if j.Token == nil || m.Key != j.Key || m.Token != *j.Token {
		return nil, nil, errors.New("manifest pointer mismatch")
	}
	p, err := engine.LoadPayload(filepath.Join(a.Root, j.Key, *j.Token), &m)
	if err != nil {
		return nil, nil, err
	}
	return p, &m, nil
}

func (a *API) respond(w http.ResponseWriter, r *http.Request, j *store.Job, cached bool, preloaded []byte, preManifest *engine.Manifest) {
	status := j.State
	if j.Kind == "conformer" {
		if status == "error" {
			status = "failed"
		} else if status != "done" {
			status = "pending"
		}
	}
	var publicError *string
	if j.State == "error" {
		publicError = formatPublicError(j.Error)
	}
	if j.State != "done" {
		write(w, 200, standardJobResponse{
			JobID:        j.ID,
			CacheKey:     j.Key,
			Status:       status,
			Cached:       cached,
			CreatedAt:    j.Created,
			ErrorMessage: publicError,
		})
		return
	}
	p, m := preloaded, preManifest
	if p == nil || m == nil {
		var e error
		p, m, e = a.payload(j)
		if e != nil {
			if !errors.Is(e, errReadCapacity) {
				slog.Warn("completed job artifacts unavailable; invalidating cache pointer", "job", j.ID, "key", j.Key, "error", e)
				if markErr := a.Store.Unavailable(r.Context(), j); markErr != nil {
					slog.Error("failed marking job unavailable", "job", j.ID, "error", markErr)
				}
			}
			resultFailure(w, e, "Job completed but its artifacts are unavailable")
			return
		}
		a.touchAccessAsync(j.ID)
	}
	if j.Kind == "conformer" {
		response := map[string]any{
			"jobId":         j.ID,
			"cacheKey":      j.Key,
			"status":        status,
			"cached":        cached,
			"createdAt":     j.Created,
			"errorMessage":  publicError,
			"computeTimeMs": m.ElapsedMS,
		}
		var fields map[string]any
		if json.Unmarshal(p, &fields) != nil {
			failure(w, 503, "result_unavailable", "Invalid result")
			return
		}
		for k, v := range fields {
			response[k] = v
		}
		write(w, 200, response)
		return
	}
	elapsed := m.ElapsedMS
	write(w, 200, standardJobResponse{
		JobID:         j.ID,
		CacheKey:      j.Key,
		Status:        status,
		Cached:        cached,
		CreatedAt:     j.Created,
		ErrorMessage:  publicError,
		ComputeTimeMs: &elapsed,
		Result:        json.RawMessage(p),
	})
}

func (a *API) get(w http.ResponseWriter, r *http.Request, kind string) {
	id := r.PathValue("id")
	if !strings.HasPrefix(id, "g_") {
		a.legacy(w, r, id, kind)
		return
	}
	j, err := a.Store.Get(r.Context(), id, kind)
	if err != nil {
		if errors.Is(err, pgx.ErrNoRows) {
			failure(w, 404, "not_found", "Job not found")
		} else {
			slog.Error("job lookup failed", "job", id, "kind", kind, "error", err)
			failure(w, 503, "database_unavailable", "Job unavailable")
		}
		return
	}
	a.respond(w, r, j, false, nil, nil)
}

func safeSegment(s string) bool {
	return s != "" && s != "." && s != ".." && filepath.Base(s) == s && !strings.ContainsAny(s, "/\\")
}

func etagMatches(header, quoted string) bool {
	for _, part := range strings.Split(header, ",") {
		p := strings.TrimSpace(part)
		if p == "*" || p == quoted || strings.TrimPrefix(p, "W/") == quoted {
			return true
		}
	}
	return false
}

func (a *API) artifact(w http.ResponseWriter, r *http.Request, kind string) {
	key, name := r.PathValue("key"), r.PathValue("file")
	if !safeSegment(key) || !safeSegment(name) {
		failure(w, 400, "invalid_path", "Invalid artifact path")
		return
	}
	j, e := a.Store.Cached(r.Context(), key, kind)
	if e == nil {
		var m engine.Manifest
		if err := json.Unmarshal(j.Manifest, &m); err != nil || j.Token == nil || m.Key != j.Key || m.Token != *j.Token {
			slog.Warn("invalid manifest pointer for artifact download", "job", j.ID, "key", key, "file", name, "error", err)
			failure(w, 503, "result_unavailable", "Artifact unavailable")
			return
		}
		var target *engine.File
		for i := range m.Files {
			if m.Files[i].Name == name {
				target = &m.Files[i]
				break
			}
		}
		if target == nil {
			failure(w, 404, "not_found", "Artifact not found")
			return
		}
		if target.SHA256 != "" {
			quoted := `"` + target.SHA256 + `"`
			if etagMatches(r.Header.Get("If-None-Match"), quoted) {
				w.Header().Set("ETag", quoted)
				w.Header().Set("Cache-Control", "public, max-age=31536000, immutable")
				a.touchAccessAsync(j.ID)
				w.WriteHeader(http.StatusNotModified)
				return
			}
		}
		release, err := a.acquireRead()
		if err != nil {
			resultFailure(w, err, "Artifact unavailable")
			return
		}
		dir := filepath.Join(a.Root, key, m.Token)
		verifyErr := engine.VerifyFile(dir, *target)
		release()
		if verifyErr != nil {
			slog.Warn("artifact verification failed", "job", j.ID, "key", key, "file", name, "error", verifyErr)
			resultFailure(w, verifyErr, "Artifact unavailable")
			return
		}
		a.touchAccessAsync(j.ID)
		serveArtifact(w, r, filepath.Join(dir, name), target.SHA256)
		return
	}
	if !errors.Is(e, pgx.ErrNoRows) {
		slog.Error("artifact lookup failed", "key", key, "kind", kind, "error", e)
		failure(w, 503, "database_unavailable", "Artifact lookup unavailable")
		return
	}
	names, meta, e := a.Store.LegacyArtifacts(r.Context(), key, kind)
	if e != nil {
		if !errors.Is(e, pgx.ErrNoRows) {
			slog.Error("legacy artifact lookup failed", "key", key, "kind", kind, "error", e)
			failure(w, 503, "database_unavailable", "Artifact lookup unavailable")
			return
		}
		failure(w, 404, "not_found", "Artifact not found")
		return
	}
	dir, _ := meta["_artifact_dir"].(string)
	if dir != "" && !safeSegment(dir) {
		failure(w, 503, "result_unavailable", "Invalid artifact pointer")
		return
	}
	for _, f := range names {
		if f == name {
			path := filepath.Join(a.LegacyRoot, key, dir, name)
			info, err := os.Lstat(path)
			if err == nil && info.Mode().IsRegular() {
				serveArtifact(w, r, path, "")
				return
			}
		}
	}
	failure(w, 404, "not_found", "Artifact not found")
}

func serveArtifact(w http.ResponseWriter, r *http.Request, path, sha256Hex string) {
	// Extend per-response write deadline for large scientific files (e.g. .cube)
	// so slow clients are not cut off by the shorter JSON WriteTimeout.
	_ = http.NewResponseController(w).SetWriteDeadline(time.Now().Add(5 * time.Minute))
	contentType := "application/octet-stream"
	switch filepath.Ext(path) {
	case ".json":
		contentType = "application/json"
	case ".cube":
		contentType = "chemical/x-gaussian-cube"
	}
	w.Header().Set("Content-Type", contentType)
	w.Header().Set("Content-Disposition", mime.FormatMediaType("attachment", map[string]string{"filename": filepath.Base(path)}))
	if sha256Hex != "" {
		w.Header().Set("ETag", `"`+sha256Hex+`"`)
		w.Header().Set("Cache-Control", "public, max-age=31536000, immutable")
	}
	http.ServeFile(w, r, path)
}

func rename(m map[string]any, keys map[string]string) map[string]any {
	out := map[string]any{}
	for k, v := range m {
		if n, ok := keys[k]; ok {
			k = n
		}
		out[k] = v
	}
	return out
}

func (a *API) legacy(w http.ResponseWriter, r *http.Request, id, kind string) {
	j, e := a.Store.Legacy(r.Context(), id, kind)
	if e != nil {
		if errors.Is(e, pgx.ErrNoRows) {
			failure(w, 404, "not_found", "Job not found")
		} else {
			slog.Error("legacy job lookup failed", "job", id, "kind", kind, "error", e)
			failure(w, 503, "database_unavailable", "Legacy job unavailable")
		}
		return
	}
	status := j.State
	if kind == "conformer" {
		if status == "error" {
			status = "failed"
		} else if status != "done" {
			status = "pending"
		}
	}
	response := map[string]any{"jobId": j.ID, "cacheKey": j.Key, "status": status, "cached": false, "createdAt": j.Created, "computeTimeMs": j.Compute, "errorMessage": j.Error}
	if j.State == "done" {
		p, e := a.legacyPayload(j)
		if e != nil {
			slog.Warn("legacy artifacts unavailable", "job", j.ID, "error", e)
			failure(w, 503, "result_unavailable", "Historical job completed but artifacts are unavailable")
			return
		}
		if kind == "conformer" {
			for k, v := range p {
				response[k] = v
			}
		} else {
			response["result"] = p
		}
	}
	write(w, 200, response)
}

func (a *API) legacyPayload(j *store.LegacyJob) (map[string]any, error) {
	dir, _ := j.Meta["_artifact_dir"].(string)
	if !safeSegment(j.Key) || (dir != "" && !safeSegment(dir)) {
		return nil, errors.New("invalid legacy pointer")
	}
	root := filepath.Join(a.LegacyRoot, j.Key, dir)
	filename := "result.json"
	if j.Kind == "electrostatics" {
		filename = "electrostatics_result.json"
	}
	if j.Kind == "conformer" {
		filename = "structure.sdf"
	}
	info, e := os.Lstat(filepath.Join(root, filename))
	if e != nil {
		return nil, e
	}
	if !info.Mode().IsRegular() || info.Size() > engine.MaxResult {
		return nil, errors.New("invalid legacy file")
	}
	b, e := os.ReadFile(filepath.Join(root, filename))
	if e != nil {
		return nil, e
	}
	if j.Kind == "conformer" {
		if e = contract.ValidateSDF(string(b)); e != nil {
			return nil, e
		}
		if _, ok := j.Meta["quality"]; !ok {
			return nil, errors.New("legacy conformer metadata absent")
		}
		return map[string]any{"sdf3d": string(b), "timingMs": j.Meta["timings_ms"], "meta": rename(j.Meta, map[string]string{"max_attempts": "maxAttempts", "max_opt_iters": "maxOptIters", "add_hs": "addHs", "geom_version": "geomVersion", "has_metal": "hasMetal", "embed_status": "embedStatus", "opt_status": "optStatus"})}, nil
	}
	var p map[string]any
	if e = json.Unmarshal(b, &p); e != nil {
		return nil, e
	}
	if len(p) == 0 || p["meta"] == nil {
		return nil, errors.New("empty legacy result")
	}
	if j.Kind == "electrostatics" {
		d, ok := p["dipole"].(map[string]any)
		if !ok || p["surface"] == nil {
			return nil, errors.New("missing electrostatics fields")
		}
		p["dipole"] = rename(d, map[string]string{"origin_angstrom": "originAngstrom", "vector_debye": "vectorDebye", "magnitude_debye": "magnitudeDebye"})
		m, ok := p["meta"].(map[string]any)
		if !ok {
			return nil, errors.New("missing ESP metadata")
		}
		p["meta"] = rename(m, map[string]string{"charge_model": "chargeModel", "timings_ms": "timingsMs", "sdf_hash": "sdfHash", "molecular_charge": "molecularCharge"})
	} else {
		if p["orbitals"] == nil {
			return nil, errors.New("missing orbital data")
		}
	}
	return p, nil
}
