package httpapi

import (
	"bytes"
	"context"
	"encoding/json"
	"errors"
	"fmt"
	"io"
	"log/slog"
	"net/http"
	"strings"
	"time"

	"github.com/jakekinchen/moleculens-server/internal/contract"
	"github.com/jakekinchen/moleculens-server/internal/engine"
	"github.com/jakekinchen/moleculens-server/internal/store"
)

const (
	maxSmallMolBodyBytes     int64 = 4_000_000
	maxProteinBodyBytes      int64 = 26_000_000
	maxProteinAlignBodyBytes int64 = 52_000_000
)

func maxBodyBytesForKind(kind string) int64 {
	switch {
	case kind == "protein_align":
		return maxProteinAlignBodyBytes
	case contract.IsProteinKind(kind):
		return maxProteinBodyBytes
	default:
		return maxSmallMolBodyBytes
	}
}

func (a *API) syncWaitDuration(kind string, requestedWaitMS int) time.Duration {
	if kind == "nomenclature" {
		return 9 * time.Second
	}
	if contract.IsProteinKind(kind) {
		if a.ProteinWaitTimeout > 0 {
			return a.ProteinWaitTimeout
		}
		switch kind {
		case "protein_pockets", "protein_electrostatics":
			return 22 * time.Second
		default:
			return 15 * time.Second
		}
	}
	return time.Duration(requestedWaitMS) * time.Millisecond
}

func parseProteinError(p *string) (int, string, string) {
	raw := message(p)
	if detail, ok := parseAdapterError(raw); ok {
		status := http.StatusUnprocessableEntity
		switch {
		case detail.HTTPStatus == http.StatusNotFound || detail.Code == "story_not_found":
			status = http.StatusNotFound
		case detail.HTTPStatus == http.StatusInternalServerError:
			status = http.StatusInternalServerError
		}
		code := detail.Code
		if code == "" {
			code = "protein_failed"
		}
		return status, code, detail.Message
	}
	return http.StatusUnprocessableEntity, "protein_failed", sanitizeProcessError(raw)
}

func (a *API) registerProteinRoutes(mux *http.ServeMux) {
	mux.HandleFunc("POST /v1/proteins/analyze", func(w http.ResponseWriter, r *http.Request) {
		a.submit(w, r, "protein_analyze")
	})
	mux.HandleFunc("POST /v1/proteins/qm-zoom/extract", func(w http.ResponseWriter, r *http.Request) {
		a.submit(w, r, "protein_qm_zoom_extract")
	})
	mux.HandleFunc("POST /v1/proteins/qm-zoom/compute", a.qmZoomCompute)
	mux.HandleFunc("POST /v1/proteins/pockets/detect", func(w http.ResponseWriter, r *http.Request) {
		a.submit(w, r, "protein_pockets")
	})
	mux.HandleFunc("POST /v1/proteins/electrostatics/compute", func(w http.ResponseWriter, r *http.Request) {
		a.submit(w, r, "protein_electrostatics")
	})
	mux.HandleFunc("POST /v1/proteins/align", func(w http.ResponseWriter, r *http.Request) {
		a.submit(w, r, "protein_align")
	})
	mux.HandleFunc("POST /v1/proteins/mutate-preview", func(w http.ResponseWriter, r *http.Request) {
		a.submit(w, r, "protein_mutate_preview")
	})
	mux.HandleFunc("POST /v1/proteins/ribbon/compute", func(w http.ResponseWriter, r *http.Request) {
		a.submit(w, r, "protein_ribbon")
	})
	mux.HandleFunc("POST /v1/proteins/stories/resolve", func(w http.ResponseWriter, r *http.Request) {
		a.submit(w, r, "protein_story_resolve")
	})
	mux.HandleFunc("GET /v1/proteins/annotations/{id}", a.getProteinAnnotations)
	mux.HandleFunc("GET /v1/proteins/stories", a.listProteinStories)
	mux.HandleFunc("GET /v1/proteins/stories/{id}", a.getProteinStory)
}

func (a *API) admitWithCacheCheck(ctx context.Context, kind string, req *contract.Request, body []byte) (*store.Job, bool, []byte, *engine.Manifest, int, string, string) {
	var (
		j              *store.Job
		cached         bool
		cachedPayload  []byte
		cachedManifest *engine.Manifest
		err            error
	)
	for attempt := 0; attempt < 2; attempt++ {
		j, cached, err = a.Store.Admit(ctx, kind, req.Key, body, a.Capacity)
		if err != nil {
			if errors.Is(err, store.ErrFull) {
				return nil, false, nil, nil, http.StatusTooManyRequests, "queue_full", err.Error()
			}
			slog.Error("job admission failed", "kind", kind, "key", req.Key, "error", err)
			return nil, false, nil, nil, http.StatusServiceUnavailable, "database_unavailable", "Admission unavailable"
		}
		if cached {
			p, m, pErr := a.payload(j)
			if pErr != nil {
				if errors.Is(pErr, errReadCapacity) {
					return nil, false, nil, nil, http.StatusServiceUnavailable, "busy", "Result read capacity reached"
				}
				slog.Warn("cached artifact failed integrity check; invalidating", "job", j.ID, "key", j.Key, "error", pErr)
				if e := a.Store.Unavailable(ctx, j); e != nil {
					slog.Error("failed marking job unavailable", "job", j.ID, "error", e)
					return nil, false, nil, nil, http.StatusServiceUnavailable, "result_unavailable", "Result unavailable"
				}
				continue
			}
			cachedPayload, cachedManifest = p, m
			a.touchAccessAsync(j.ID)
		}
		break
	}
	a.metrics.recordCache(kind, cached)
	return j, cached, cachedPayload, cachedManifest, 0, "", ""
}

func (a *API) waitForTerminalJob(ctx context.Context, j *store.Job, kind string, wait time.Duration) (*store.Job, error) {
	if wait <= 0 || j.State == "done" || j.State == "error" {
		return j, nil
	}
	wakeCh, unsub := a.Notifier.Subscribe(j.ID)
	defer unsub()

	cur, err := a.Store.Get(ctx, j.ID, kind)
	if err != nil {
		return j, err
	}
	if cur.State == "done" || cur.State == "error" {
		return cur, nil
	}
	deadline := time.NewTimer(wait)
	defer deadline.Stop()
	pollInterval := 50 * time.Millisecond
	if a.Notifier != nil {
		pollInterval = time.Second
	}
	ticker := time.NewTicker(pollInterval)
	defer ticker.Stop()

	for cur.State != "done" && cur.State != "error" {
		select {
		case <-ctx.Done():
			return cur, ctx.Err()
		case <-deadline.C:
			return cur, nil
		case <-wakeCh:
			next, err := a.Store.Get(ctx, cur.ID, kind)
			if err != nil {
				return cur, err
			}
			cur = next
		case <-ticker.C:
			next, err := a.Store.Get(ctx, cur.ID, kind)
			if err != nil {
				return cur, err
			}
			cur = next
		}
	}
	return cur, nil
}

type qmZoomComputeResponse struct {
	TargetKind        string               `json:"targetKind"`
	Extraction        json.RawMessage      `json:"extraction"`
	JobID             string               `json:"jobId"`
	CacheKey          string               `json:"cacheKey"`
	Status            string               `json:"status"`
	Cached            bool                 `json:"cached"`
	PollURL           string               `json:"pollUrl"`
	OrbitalJob        *standardJobResponse `json:"orbitalJob"`
	ElectrostaticsJob *standardJobResponse `json:"electrostaticsJob"`
}

var qmZoomComputeAliases = map[string]string{
	"structure_content":     "structureContent",
	"residue_indices":       "residueIndices",
	"target_kind":           "targetKind",
	"residue_scope":         "residueScope",
	"format_hint":           "formatHint",
	"model_index":           "modelIndex",
	"assembly_id":           "assemblyId",
	"add_missing_hydrogens": "addMissingHydrogens",
	"charge_override":       "chargeOverride",
	"multiplicity_override": "multiplicityOverride",
	"orbital_method":        "orbitalMethod",
	"density_isovalue":      "densityIsovalue",
	"esp_method":            "espMethod",
	"probe_radius":          "probeRadius",
	"softening_epsilon":     "softeningEpsilon",
	"grid_spacing":          "gridSpacing",
}

var qmZoomExtractFieldSet = map[string]bool{
	"structureContent":     true,
	"residueIndices":       true,
	"targetKind":           true,
	"residueScope":         true,
	"formatHint":           true,
	"modelIndex":           true,
	"assemblyId":           true,
	"ph":                   true,
	"addMissingHydrogens":  true,
	"chargeOverride":       true,
	"multiplicityOverride": true,
}

var qmZoomDownstreamFieldSet = map[string]bool{
	"orbitalMethod":    true,
	"basis":            true,
	"orbitals":         true,
	"isovalue":         true,
	"densityIsovalue":  true,
	"espMethod":        true,
	"probeRadius":      true,
	"padding":          true,
	"softeningEpsilon": true,
	"gridSpacing":      true,
}

func (a *API) qmZoomCompute(w http.ResponseWriter, r *http.Request) {
	if !a.checkAdmissionAuth(r) {
		failure(w, http.StatusUnauthorized, "unauthorized", "Valid admission credentials required")
		return
	}
	if a.Quiesced {
		failure(w, http.StatusServiceUnavailable, "quiesced", "Admission is stopped for maintenance")
		return
	}
	if err := engine.CheckSpace(a.Root); err != nil {
		slog.Warn("admission blocked: insufficient artifact storage", "kind", "protein_qm_zoom_compute", "error", err)
		failure(w, http.StatusServiceUnavailable, "storage_unavailable", "Artifact storage unavailable")
		return
	}
	data, err := io.ReadAll(http.MaxBytesReader(w, r.Body, maxProteinBodyBytes))
	if err != nil {
		if r.Context().Err() != nil {
			return
		}
		var maxErr *http.MaxBytesError
		if errors.As(err, &maxErr) {
			failure(w, http.StatusRequestEntityTooLarge, "body_too_large", "Request exceeds limit")
			return
		}
		failure(w, http.StatusBadRequest, "invalid_request", "Could not read request body")
		return
	}

	var raw map[string]any
	dec := json.NewDecoder(bytes.NewReader(data))
	if err := dec.Decode(&raw); err != nil || raw == nil {
		failure(w, http.StatusUnprocessableEntity, "invalid_request", "Valid JSON object required")
		return
	}
	if dec.Decode(new(any)) != io.EOF {
		failure(w, http.StatusUnprocessableEntity, "invalid_request", "One JSON object required")
		return
	}

	// Apply aliases and reject unknown or conflicting fields fail-closed.
	for k, v := range raw {
		if target, ok := qmZoomComputeAliases[k]; ok {
			if existing, exists := raw[target]; exists {
				eb, _ := json.Marshal(existing)
				vb, _ := json.Marshal(v)
				if !bytes.Equal(eb, vb) {
					failure(w, http.StatusUnprocessableEntity, "invalid_request", fmt.Sprintf("conflicting aliases: %s and %s", k, target))
					return
				}
			}
			raw[target] = v
			delete(raw, k)
		}
	}
	extractMap := make(map[string]any)
	for k, v := range raw {
		if qmZoomExtractFieldSet[k] {
			extractMap[k] = v
		} else if !qmZoomDownstreamFieldSet[k] {
			failure(w, http.StatusUnprocessableEntity, "invalid_request", fmt.Sprintf("unsupported field %q", k))
			return
		}
	}

	extractBytes, err := json.Marshal(extractMap)
	if err != nil {
		failure(w, http.StatusInternalServerError, "encoding_error", "Could not encode extraction request")
		return
	}
	extReq, err := contract.Normalize("protein_qm_zoom_extract", extractBytes)
	if err != nil {
		failure(w, http.StatusUnprocessableEntity, "invalid_request", err.Error())
		return
	}
	extBody, err := json.Marshal(extReq)
	if err != nil {
		failure(w, http.StatusInternalServerError, "encoding_error", "Could not encode extraction request")
		return
	}

	extJob, _, extPayload, _, status, code, msg := a.admitWithCacheCheck(r.Context(), "protein_qm_zoom_extract", extReq, extBody)
	if status != 0 {
		if status == http.StatusTooManyRequests {
			w.Header().Set("Retry-After", "2")
		} else if code == "busy" {
			w.Header().Set("Retry-After", "1")
		}
		failure(w, status, code, msg)
		return
	}
	extJob, err = a.waitForTerminalJob(r.Context(), extJob, "protein_qm_zoom_extract", a.syncWaitDuration("protein_qm_zoom_extract", 0))
	if err != nil {
		if r.Context().Err() != nil {
			return
		}
		slog.Error("qm zoom extraction poll failed", "job", extJob.ID, "error", err)
		failure(w, http.StatusServiceUnavailable, "database_unavailable", "Polling unavailable")
		return
	}
	if extJob.State == "error" {
		st, cd, em := parseProteinError(extJob.Error)
		failure(w, st, cd, em)
		return
	}
	if extJob.State != "done" {
		w.Header().Set("Retry-After", "2")
		failure(w, http.StatusServiceUnavailable, "protein_busy", "QM Zoom extraction is still running; retry the same request")
		return
	}
	if extPayload == nil {
		var pErr error
		extPayload, _, pErr = a.payload(extJob)
		if pErr != nil {
			if !errors.Is(pErr, errReadCapacity) {
				slog.Warn("qm zoom extraction result unavailable", "job", extJob.ID, "error", pErr)
			}
			resultFailure(w, pErr, "QM Zoom extraction result unavailable")
			return
		}
	}

	var parsedExt struct {
		TargetKind   string `json:"targetKind"`
		SDF3D        string `json:"sdf3d"`
		TotalCharge  int    `json:"totalCharge"`
		Multiplicity int    `json:"multiplicity"`
	}
	if err := json.Unmarshal(extPayload, &parsedExt); err != nil || parsedExt.SDF3D == "" {
		failure(w, http.StatusServiceUnavailable, "result_unavailable", "Invalid QM Zoom extraction result")
		return
	}

	targetKind := parsedExt.TargetKind
	if targetKind == "" {
		targetKind, _ = extReq.Params["targetKind"].(string)
	}

	var downstreamMap map[string]any
	var pollPrefix string
	if targetKind == "orbital" {
		pollPrefix = "/v1/orbitals/jobs/"
		downstreamMap = map[string]any{
			"sdfContent":   parsedExt.SDF3D,
			"charge":       parsedExt.TotalCharge,
			"multiplicity": parsedExt.Multiplicity,
			"method":       "scf",
			"basis":        "sto-3g",
		}
		if v, ok := raw["orbitalMethod"]; ok && v != nil {
			downstreamMap["method"] = v
		}
		if v, ok := raw["basis"]; ok && v != nil {
			downstreamMap["basis"] = v
		}
		if v, ok := raw["orbitals"]; ok && v != nil {
			downstreamMap["orbitals"] = v
		}
		if v, ok := raw["gridSpacing"]; ok && v != nil {
			downstreamMap["gridSpacing"] = v
		}
		if v, ok := raw["isovalue"]; ok && v != nil {
			downstreamMap["isovalue"] = v
		}
		if v, ok := raw["densityIsovalue"]; ok && v != nil {
			downstreamMap["densityIsovalue"] = v
		}
	} else {
		targetKind = "electrostatics"
		pollPrefix = "/v1/electrostatics/jobs/"
		espMethod := "xtb-gfn2"
		if v, ok := raw["espMethod"]; ok && v != nil {
			s, ok := v.(string)
			if !ok {
				failure(w, http.StatusUnprocessableEntity, "invalid_request", "invalid espMethod")
				return
			}
			s = strings.ToLower(strings.TrimSpace(s))
			if s == "xtb" {
				s = "xtb-gfn2"
			}
			espMethod = s
		}
		surface := map[string]any{}
		if v, ok := raw["gridSpacing"]; ok && v != nil {
			surface["gridSpacing"] = v
		}
		if v, ok := raw["probeRadius"]; ok && v != nil {
			surface["probeRadius"] = v
		}
		if v, ok := raw["padding"]; ok && v != nil {
			surface["padding"] = v
		}
		potential := map[string]any{"units": "kcal/mol/e"}
		if v, ok := raw["softeningEpsilon"]; ok && v != nil {
			potential["softeningEpsilon"] = v
		}
		downstreamMap = map[string]any{
			"sdfContent":   parsedExt.SDF3D,
			"charge":       parsedExt.TotalCharge,
			"multiplicity": parsedExt.Multiplicity,
			"method":       espMethod,
			"surface":      surface,
			"potential":    potential,
		}
	}

	downRaw, err := json.Marshal(downstreamMap)
	if err != nil {
		failure(w, http.StatusInternalServerError, "encoding_error", "Could not encode QM job request")
		return
	}
	downReq, err := contract.Normalize(targetKind, downRaw)
	if err != nil {
		failure(w, http.StatusUnprocessableEntity, "invalid_request", err.Error())
		return
	}
	downBody, err := json.Marshal(downReq)
	if err != nil {
		failure(w, http.StatusInternalServerError, "encoding_error", "Could not encode QM job request")
		return
	}

	downJob, downCached, downPayload, downManifest, status, code, msg := a.admitWithCacheCheck(r.Context(), targetKind, downReq, downBody)
	if status != 0 {
		if status == http.StatusTooManyRequests {
			w.Header().Set("Retry-After", "2")
		} else if code == "busy" {
			w.Header().Set("Retry-After", "1")
		}
		failure(w, status, code, msg)
		return
	}

	jobResp := standardJobResponse{
		JobID:     downJob.ID,
		CacheKey:  downJob.Key,
		Status:    downJob.State,
		Cached:    downCached,
		CreatedAt: downJob.Created,
	}
	if downJob.State == "error" {
		jobResp.ErrorMessage = formatPublicError(downJob.Error)
	} else if downJob.State == "done" {
		if downPayload == nil || downManifest == nil {
			var pErr error
			downPayload, downManifest, pErr = a.payload(downJob)
			if pErr != nil {
				resultFailure(w, pErr, "QM job completed but its artifacts are unavailable")
				return
			}
			a.touchAccessAsync(downJob.ID)
		}
		elapsed := downManifest.ElapsedMS
		jobResp.ComputeTimeMs = &elapsed
		jobResp.Result = json.RawMessage(downPayload)
	}

	resp := qmZoomComputeResponse{
		TargetKind: targetKind,
		Extraction: json.RawMessage(extPayload),
		JobID:      downJob.ID,
		CacheKey:   downJob.Key,
		Status:     downJob.State,
		Cached:     downCached,
		PollURL:    pollPrefix + downJob.ID,
	}
	if targetKind == "orbital" {
		resp.OrbitalJob = &jobResp
	} else {
		resp.ElectrostaticsJob = &jobResp
	}
	write(w, http.StatusOK, resp)
}
