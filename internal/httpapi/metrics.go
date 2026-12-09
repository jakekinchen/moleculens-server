package httpapi

import (
	"fmt"
	"io"
	"sort"
	"strconv"
	"strings"
	"sync"
	"time"
)

var latencyBuckets = []float64{0.005, 0.025, 0.1, 0.5, 1, 2.5, 5, 10}

type histData struct {
	buckets [8]uint64
	count   uint64
	sum     float64
}

type reqKey struct {
	method string
	route  string
	status int
}

type cacheKey struct {
	kind   string
	result string
}

type metricsRegistry struct {
	mu          sync.Mutex
	requests    map[reqKey]uint64
	durations   map[string]*histData
	cacheEvents map[cacheKey]uint64
	rateLimited map[string]uint64
}

func newMetricsRegistry() *metricsRegistry {
	return &metricsRegistry{
		requests:    make(map[reqKey]uint64),
		durations:   make(map[string]*histData),
		cacheEvents: make(map[cacheKey]uint64),
		rateLimited: make(map[string]uint64),
	}
}

func (m *metricsRegistry) observeRequest(method, route string, status int, d time.Duration) {
	sec := d.Seconds()
	m.mu.Lock()
	defer m.mu.Unlock()
	m.requests[reqKey{method: method, route: route, status: status}]++
	h := m.durations[route]
	if h == nil {
		h = &histData{}
		m.durations[route] = h
	}
	for i, bound := range latencyBuckets {
		if sec <= bound {
			h.buckets[i]++
		}
	}
	h.count++
	h.sum += sec
}

func (m *metricsRegistry) recordCache(kind string, hit bool) {
	result := "miss"
	if hit {
		result = "hit"
	}
	m.mu.Lock()
	m.cacheEvents[cacheKey{kind: kind, result: result}]++
	m.mu.Unlock()
}

func (m *metricsRegistry) recordRateLimit(bucket string) {
	m.mu.Lock()
	m.rateLimited[bucket]++
	m.mu.Unlock()
}

func normalizeRoute(path string) string {
	switch {
	case path == "/live" || path == "/health" || path == "/ready" || path == "/metrics" || path == "/metrics/cache":
		return path
	case path == "/v1/nomenclature/explain":
		return path
	case strings.HasPrefix(path, "/v1/proteins/"):
		switch path {
		case "/v1/proteins/analyze",
			"/v1/proteins/qm-zoom/extract",
			"/v1/proteins/qm-zoom/compute",
			"/v1/proteins/pockets/detect",
			"/v1/proteins/electrostatics/compute",
			"/v1/proteins/align",
			"/v1/proteins/mutate-preview",
			"/v1/proteins/ribbon/compute",
			"/v1/proteins/stories",
			"/v1/proteins/stories/resolve":
			return path
		}
		if strings.HasPrefix(path, "/v1/proteins/annotations/") {
			return "/v1/proteins/annotations/{id}"
		}
		if strings.HasPrefix(path, "/v1/proteins/stories/") {
			return "/v1/proteins/stories/{id}"
		}
	case strings.HasPrefix(path, "/v1/"):
		parts := strings.Split(strings.TrimPrefix(path, "/v1/"), "/")
		if len(parts) >= 2 {
			switch parts[1] {
			case "compute":
				return "/v1/" + parts[0] + "/compute"
			case "jobs":
				return "/v1/" + parts[0] + "/jobs/{id}"
			case "artifacts":
				return "/v1/" + parts[0] + "/artifacts/{key}/{file}"
			}
		}
	}
	return "other"
}

func (m *metricsRegistry) writePrometheus(w io.Writer, pending, running, done, failed, activeWorkers int, hasDB bool, freeBytes, totalBytes uint64, hasDisk bool) {
	m.mu.Lock()
	reqKeys := make([]reqKey, 0, len(m.requests))
	for k := range m.requests {
		reqKeys = append(reqKeys, k)
	}
	sort.Slice(reqKeys, func(i, j int) bool {
		if reqKeys[i].route != reqKeys[j].route {
			return reqKeys[i].route < reqKeys[j].route
		}
		if reqKeys[i].method != reqKeys[j].method {
			return reqKeys[i].method < reqKeys[j].method
		}
		return reqKeys[i].status < reqKeys[j].status
	})
	reqSnap := make(map[reqKey]uint64, len(m.requests))
	for k, v := range m.requests {
		reqSnap[k] = v
	}

	routes := make([]string, 0, len(m.durations))
	durSnap := make(map[string]histData, len(m.durations))
	for r, h := range m.durations {
		routes = append(routes, r)
		durSnap[r] = *h
	}
	sort.Strings(routes)

	cacheKeys := make([]cacheKey, 0, len(m.cacheEvents))
	cacheSnap := make(map[cacheKey]uint64, len(m.cacheEvents))
	for k, v := range m.cacheEvents {
		cacheKeys = append(cacheKeys, k)
		cacheSnap[k] = v
	}
	sort.Slice(cacheKeys, func(i, j int) bool {
		if cacheKeys[i].kind != cacheKeys[j].kind {
			return cacheKeys[i].kind < cacheKeys[j].kind
		}
		return cacheKeys[i].result < cacheKeys[j].result
	})

	rlKeys := make([]string, 0, len(m.rateLimited))
	rlSnap := make(map[string]uint64, len(m.rateLimited))
	for k, v := range m.rateLimited {
		rlKeys = append(rlKeys, k)
		rlSnap[k] = v
	}
	sort.Strings(rlKeys)
	m.mu.Unlock()

	fmt.Fprintln(w, "# HELP moleculens_http_requests_total Total HTTP requests handled.")
	fmt.Fprintln(w, "# TYPE moleculens_http_requests_total counter")
	for _, k := range reqKeys {
		fmt.Fprintf(w, "moleculens_http_requests_total{method=%q,route=%q,status=%q} %d\n", k.method, k.route, strconv.Itoa(k.status), reqSnap[k])
	}

	fmt.Fprintln(w, "# HELP moleculens_http_request_duration_seconds HTTP request latency distribution.")
	fmt.Fprintln(w, "# TYPE moleculens_http_request_duration_seconds histogram")
	for _, r := range routes {
		h := durSnap[r]
		for i, bound := range latencyBuckets {
			fmt.Fprintf(w, "moleculens_http_request_duration_seconds_bucket{route=%q,le=\"%g\"} %d\n", r, bound, h.buckets[i])
		}
		fmt.Fprintf(w, "moleculens_http_request_duration_seconds_bucket{route=%q,le=\"+Inf\"} %d\n", r, h.count)
		fmt.Fprintf(w, "moleculens_http_request_duration_seconds_sum{route=%q} %.6f\n", r, h.sum)
		fmt.Fprintf(w, "moleculens_http_request_duration_seconds_count{route=%q} %d\n", r, h.count)
	}

	fmt.Fprintln(w, "# HELP moleculens_cache_events_total Admission cache hits and misses by operation kind.")
	fmt.Fprintln(w, "# TYPE moleculens_cache_events_total counter")
	for _, k := range cacheKeys {
		fmt.Fprintf(w, "moleculens_cache_events_total{kind=%q,result=%q} %d\n", k.kind, k.result, cacheSnap[k])
	}

	fmt.Fprintln(w, "# HELP moleculens_rate_limited_total Requests rejected by per-IP rate limiting.")
	fmt.Fprintln(w, "# TYPE moleculens_rate_limited_total counter")
	for _, k := range rlKeys {
		fmt.Fprintf(w, "moleculens_rate_limited_total{bucket=%q} %d\n", k, rlSnap[k])
	}

	if hasDB {
		fmt.Fprintln(w, "# HELP moleculens_jobs Current durable jobs by state.")
		fmt.Fprintln(w, "# TYPE moleculens_jobs gauge")
		fmt.Fprintf(w, "moleculens_jobs{state=\"pending\"} %d\n", pending)
		fmt.Fprintf(w, "moleculens_jobs{state=\"running\"} %d\n", running)
		fmt.Fprintf(w, "moleculens_jobs{state=\"done\"} %d\n", done)
		fmt.Fprintf(w, "moleculens_jobs{state=\"error\"} %d\n", failed)
		fmt.Fprintln(w, "# HELP moleculens_workers_active Workers with heartbeats in the last 30s.")
		fmt.Fprintln(w, "# TYPE moleculens_workers_active gauge")
		fmt.Fprintf(w, "moleculens_workers_active %d\n", activeWorkers)
	}
	if hasDisk {
		fmt.Fprintln(w, "# HELP moleculens_storage_free_bytes Available bytes on the artifact filesystem.")
		fmt.Fprintln(w, "# TYPE moleculens_storage_free_bytes gauge")
		fmt.Fprintf(w, "moleculens_storage_free_bytes %d\n", freeBytes)
		fmt.Fprintln(w, "# HELP moleculens_storage_total_bytes Total bytes on the artifact filesystem.")
		fmt.Fprintln(w, "# TYPE moleculens_storage_total_bytes gauge")
		fmt.Fprintf(w, "moleculens_storage_total_bytes %d\n", totalBytes)
	}
}
