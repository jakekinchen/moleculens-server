package httpapi

import (
	"bufio"
	"compress/gzip"
	"context"
	"crypto/sha256"
	"encoding/hex"
	"encoding/json"
	"errors"
	"fmt"
	"io"
	"log/slog"
	"math"
	"net/http"
	"net/url"
	"regexp"
	"strings"
	"sync"
	"time"
)

var (
	annPDBIDRe       = regexp.MustCompile(`^[1-9][A-Za-z0-9]{3}$`)
	annUniProtRe     = regexp.MustCompile(`^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})$`)
	annAlphaFoldIDRe = regexp.MustCompile(`(?i)^AF-([A-Za-z0-9]+)-F(\d+)(?:-model_v(\d+))?$`)
	annAllowedHosts  = map[string]bool{
		"data.rcsb.org":       true,
		"rest.uniprot.org":    true,
		"alphafold.ebi.ac.uk": true,
	}
)

const (
	annMaxHTTPBytes   = 4 * 1024 * 1024
	annHTTPTimeout    = 8 * time.Second
	annCacheTTL       = 7 * 24 * time.Hour
	annCacheMaxItems  = 128
	annMaxFeatureRows = 400
)

type annotationFeatureResponse struct {
	ID                   string  `json:"id"`
	Kind                 string  `json:"kind"`
	Label                string  `json:"label"`
	Description          string  `json:"description"`
	Source               string  `json:"source"`
	ChainID              *string `json:"chainId"`
	StartResSeq          int     `json:"startResSeq"`
	EndResSeq            int     `json:"endResSeq"`
	WtAA                 *string `json:"wtAa"`
	MutantAA             *string `json:"mutantAa"`
	LigandName           *string `json:"ligandName"`
	ClinicalSignificance *string `json:"clinicalSignificance"`
}

type annotationLigandSummaryResponse struct {
	CompID          string   `json:"compId"`
	Name            string   `json:"name"`
	Formula         *string  `json:"formula"`
	MolecularWeight *float64 `json:"molecularWeight"`
	SMILES          *string  `json:"smiles"`
}

type annotationSourceStatusesResponse struct {
	RCSB      string `json:"rcsb"`
	UniProt   string `json:"uniprot"`
	AlphaFold string `json:"alphafold"`
}

type proteinAnnotationResponse struct {
	QueryID            string                            `json:"queryId"`
	IdentifierKind     string                            `json:"identifierKind"`
	PDBID              *string                           `json:"pdbId"`
	UniProtAccession   *string                           `json:"uniprotAccession"`
	ProteinName        *string                           `json:"proteinName"`
	GeneNames          []string                          `json:"geneNames"`
	Organism           *string                           `json:"organism"`
	ExperimentalMethod *string                           `json:"experimentalMethod"`
	ResolutionAngstrom *float64                          `json:"resolutionAngstrom"`
	SequenceLength     *int                              `json:"sequenceLength"`
	RCSBURL            *string                           `json:"rcsbUrl"`
	UniProtURL         *string                           `json:"uniprotUrl"`
	AlphaFoldCIFURL    *string                           `json:"alphafoldCifUrl"`
	AlphaFoldPAEURL    *string                           `json:"alphafoldPaeUrl"`
	AlphaFoldMeanPLDDT *float64                          `json:"alphafoldMeanPlddt"`
	Sources            annotationSourceStatusesResponse  `json:"sources"`
	Features           []annotationFeatureResponse       `json:"features"`
	Ligands            []annotationLigandSummaryResponse `json:"ligands"`
	Cached             bool                              `json:"cached"`
	FetchedAtEpoch     float64                           `json:"fetchedAtEpoch"`
}

type annotationCacheEntry struct {
	expiresAt time.Time
	value     proteinAnnotationResponse
}

type annotationCache struct {
	mu      sync.Mutex
	entries map[string]annotationCacheEntry
	order   []string
}

func newAnnotationCache() *annotationCache {
	return &annotationCache{entries: make(map[string]annotationCacheEntry)}
}

func (c *annotationCache) get(key string, now time.Time) (proteinAnnotationResponse, bool) {
	c.mu.Lock()
	defer c.mu.Unlock()
	ent, ok := c.entries[key]
	if !ok {
		return proteinAnnotationResponse{}, false
	}
	if !ent.expiresAt.After(now) {
		delete(c.entries, key)
		return proteinAnnotationResponse{}, false
	}
	res := ent.value
	res.Cached = true
	return res, true
}

func (c *annotationCache) put(key string, val proteinAnnotationResponse, expiresAt time.Time) {
	c.mu.Lock()
	defer c.mu.Unlock()
	if _, exists := c.entries[key]; !exists {
		c.order = append(c.order, key)
	}
	c.entries[key] = annotationCacheEntry{expiresAt: expiresAt, value: val}
	for len(c.entries) > annCacheMaxItems && len(c.order) > 0 {
		oldest := c.order[0]
		c.order = c.order[1:]
		delete(c.entries, oldest)
	}
}

func parseBiologicalIdentifier(rawID string) (kind, normID string, pdbID, uniprotAcc *string, err error) {
	cleaned := strings.TrimSpace(rawID)
	if cleaned == "" || len(cleaned) > 40 {
		return "", "", nil, nil, errors.New("Identifier must be a valid 4-character PDB ID, UniProt accession, or AlphaFold ID")
	}
	if m := annAlphaFoldIDRe.FindStringSubmatch(cleaned); m != nil {
		acc := strings.ToUpper(m[1])
		if !annUniProtRe.MatchString(acc) {
			return "", "", nil, nil, fmt.Errorf("Invalid UniProt accession inside AlphaFold ID: %q", rawID)
		}
		return "alphafold", strings.ToUpper(cleaned), nil, &acc, nil
	}
	upper := strings.ToUpper(cleaned)
	if annPDBIDRe.MatchString(upper) {
		p := upper
		return "pdb", upper, &p, nil, nil
	}
	if annUniProtRe.MatchString(upper) {
		u := upper
		return "uniprot", upper, nil, &u, nil
	}
	return "", "", nil, nil, fmt.Errorf("Unrecognized identifier %q; expected PDB ID (e.g. 4CHA), UniProt accession (e.g. P00766), or AlphaFold ID (e.g. AF-P00766-F1)", rawID)
}

func defaultAnnotationClient() *http.Client {
	return &http.Client{
		Timeout: annHTTPTimeout,
		CheckRedirect: func(req *http.Request, via []*http.Request) error {
			if len(via) >= 3 {
				return errors.New("too many redirects")
			}
			if req.URL.Scheme != "https" || !annAllowedHosts[strings.ToLower(req.URL.Hostname())] {
				return errors.New("redirect to non-allowlisted host refused")
			}
			return nil
		},
	}
}

func (a *API) fetchAllowlistedJSON(ctx context.Context, rawURL string) (int, any) {
	u, err := url.Parse(rawURL)
	if err != nil || u.Scheme != "https" || !annAllowedHosts[strings.ToLower(u.Hostname())] {
		slog.Warn("refused non-allowlisted annotation URL", "url", rawURL)
		return 599, nil
	}
	client := a.AnnotationClient
	if client == nil {
		client = a.defaultAnnClient
	}
	reqCtx, cancel := context.WithTimeout(ctx, annHTTPTimeout)
	defer cancel()
	req, err := http.NewRequestWithContext(reqCtx, http.MethodGet, rawURL, nil)
	if err != nil {
		return 599, nil
	}
	req.Header.Set("Accept", "application/json")
	req.Header.Set("User-Agent", "MolecuLens-Server/1.0 (+https://moleculens.app)")

	resp, err := client.Do(req)
	if err != nil {
		slog.Warn("upstream annotation fetch failed", "url", rawURL, "error", err)
		return 599, nil
	}
	defer resp.Body.Close()

	if resp.StatusCode != http.StatusOK {
		_, _ = io.Copy(io.Discard, io.LimitReader(resp.Body, 4096))
		return resp.StatusCode, nil
	}
	// UniProt can send gzip data without a Content-Encoding header.
	// Bound both the transport bytes and the expanded JSON.
	raw := bufio.NewReader(io.LimitReader(resp.Body, annMaxHTTPBytes+1))
	var source io.Reader = raw
	if prefix, _ := raw.Peek(2); len(prefix) == 2 && prefix[0] == 0x1f && prefix[1] == 0x8b {
		zipped, err := gzip.NewReader(raw)
		if err != nil {
			slog.Warn("invalid upstream annotation gzip", "url", rawURL, "error", err)
			return 599, nil
		}
		defer zipped.Close()
		source = zipped
	}
	body, err := io.ReadAll(io.LimitReader(source, annMaxHTTPBytes+1))
	if err != nil || len(body) > annMaxHTTPBytes {
		slog.Warn("upstream annotation payload read failed or too large", "url", rawURL, "bytes", len(body), "error", err)
		return 599, nil
	}
	var parsed any
	if err := json.Unmarshal(body, &parsed); err != nil {
		slog.Warn("upstream annotation JSON decode failed", "url", rawURL, "error", err)
		return 599, nil
	}
	return http.StatusOK, parsed
}

var uniprotFeatureTypeMap = map[string]string{
	"Domain":           "domain",
	"Region":           "domain",
	"Active site":      "active_site",
	"Binding site":     "binding_site",
	"Disulfide bond":   "disulfide_bond",
	"Modified residue": "ptm",
	"Glycosylation":    "ptm",
	"Lipidation":       "ptm",
	"Cross-link":       "ptm",
	"Natural variant":  "variant",
	"Mutagenesis":      "variant",
	"Transmembrane":    "transmembrane",
	"Motif":            "motif",
	"Zinc finger":      "motif",
}

func parseUniProtFeatures(data map[string]any) []annotationFeatureResponse {
	out := []annotationFeatureResponse{}
	rawFeats, ok := data["features"].([]any)
	if !ok {
		return out
	}
	for idx, raw := range rawFeats {
		feat, ok := raw.(map[string]any)
		if !ok {
			continue
		}
		ftype, _ := feat["type"].(string)
		mapped, ok := uniprotFeatureTypeMap[ftype]
		if !ok {
			continue
		}
		loc, ok := feat["location"].(map[string]any)
		if !ok {
			continue
		}
		startMap, _ := loc["start"].(map[string]any)
		endMap, _ := loc["end"].(map[string]any)
		startF, sok := startMap["value"].(float64)
		endF, eok := endMap["value"].(float64)
		if !sok || !eok || math.Trunc(startF) != startF || math.Trunc(endF) != endF {
			continue
		}
		startVal, endVal := int(startF), int(endF)
		if startVal < 1 || endVal < startVal {
			continue
		}
		desc, _ := feat["description"].(string)
		desc = strings.TrimSpace(desc)
		if desc == "" {
			desc = ftype
		}
		var ligandName *string
		if ligObj, ok := feat["ligand"].(map[string]any); ok {
			if ln, ok := ligObj["name"].(string); ok && strings.TrimSpace(ln) != "" {
				trimmed := strings.TrimSpace(ln)
				ligandName = &trimmed
				if desc == ftype {
					desc = "Binds " + trimmed
				}
			}
		}
		var wtAA, mutAA *string
		if altSeq, ok := feat["alternativeSequence"].(map[string]any); ok {
			if orig, ok := altSeq["originalSequence"].(string); ok && orig != "" {
				s := truncateRunes(orig, 8)
				wtAA = &s
			}
			if alts, ok := altSeq["alternativeSequences"].([]any); ok && len(alts) > 0 {
				if first, ok := alts[0].(string); ok && first != "" {
					s := truncateRunes(first, 8)
					mutAA = &s
				}
			}
		}
		var clinical *string
		if mapped == "variant" {
			lower := strings.ToLower(desc)
			if strings.Contains(lower, "pathogenic") || strings.Contains(lower, "disease") || strings.Contains(lower, "in ") {
				c := "disease_associated"
				clinical = &c
			} else if strings.Contains(lower, "benign") || strings.Contains(lower, "polymorphism") {
				c := "benign"
				clinical = &c
			}
		}
		label := desc
		if len([]rune(label)) > 48 {
			label = truncateRunes(label, 45) + "..."
		}
		out = append(out, annotationFeatureResponse{
			ID:                   fmt.Sprintf("up_%d", idx+1),
			Kind:                 mapped,
			Label:                label,
			Description:          truncateRunes(desc, 240),
			Source:               "uniprot",
			ChainID:              nil,
			StartResSeq:          startVal,
			EndResSeq:            endVal,
			WtAA:                 wtAA,
			MutantAA:             mutAA,
			LigandName:           ligandName,
			ClinicalSignificance: clinical,
		})
		if len(out) >= annMaxFeatureRows {
			break
		}
	}
	return out
}

func truncateRunes(s string, max int) string {
	r := []rune(s)
	if len(r) <= max {
		return s
	}
	return string(r[:max])
}

func strPtr(s string) *string { return &s }

func roundTo(v float64, decimals int) float64 {
	p := math.Pow(10, float64(decimals))
	return math.Round(v*p) / p
}

func (a *API) getProteinAnnotations(w http.ResponseWriter, r *http.Request) {
	rawID := r.PathValue("id")
	kind, normID, pdbID, uniprotAcc, err := parseBiologicalIdentifier(rawID)
	if err != nil {
		failure(w, http.StatusUnprocessableEntity, "invalid_identifier", err.Error())
		return
	}
	sum := sha256.Sum256([]byte(fmt.Sprintf("ann:v1:%s:%s", kind, normID)))
	cacheKey := hex.EncodeToString(sum[:])[:24]
	now := time.Now()

	if hit, ok := a.annCache.get(cacheKey, now); ok {
		write(w, http.StatusOK, hit)
		return
	}
	ctx, cancel := context.WithTimeout(r.Context(), 10*time.Second)
	defer cancel()

	rcsbStatus := "skipped"
	uniprotStatus := "skipped"
	afStatus := "skipped"

	var (
		proteinName *string
		geneNames   = []string{}
		organism    *string
		expMethod   *string
		resolution  *float64
		seqLength   *int
		afCIFURL    *string
		afPAEURL    *string
		afMeanPLDDT *float64
		features    = []annotationFeatureResponse{}
		ligands     = []annotationLigandSummaryResponse{}
	)

	if pdbID != nil {
		statusE, rawEntry := a.fetchAllowlistedJSON(ctx, "https://data.rcsb.org/rest/v1/core/entry/"+*pdbID)
		if entryData, ok := rawEntry.(map[string]any); statusE == http.StatusOK && ok {
			rcsbStatus = "ok"
			if st, ok := entryData["struct"].(map[string]any); ok {
				if title, ok := st["title"].(string); ok && strings.TrimSpace(title) != "" {
					proteinName = strPtr(strings.TrimSpace(title))
				}
			}
			if exptl, ok := entryData["exptl"].([]any); ok && len(exptl) > 0 {
				if first, ok := exptl[0].(map[string]any); ok {
					if m, ok := first["method"].(string); ok && strings.TrimSpace(m) != "" {
						expMethod = strPtr(strings.TrimSpace(m))
					}
				}
			}
			if info, ok := entryData["rcsb_entry_info"].(map[string]any); ok {
				if rc, ok := info["resolution_combined"].([]any); ok && len(rc) > 0 {
					if rv, ok := rc[0].(float64); ok && !math.IsNaN(rv) && !math.IsInf(rv, 0) {
						rounded := roundTo(rv, 3)
						resolution = &rounded
					}
				}
			}
			container, _ := entryData["rcsb_entry_container_identifiers"].(map[string]any)
			if polyIDs, ok := container["polymer_entity_ids"].([]any); ok && len(polyIDs) > 0 {
				polyURL := fmt.Sprintf("https://data.rcsb.org/rest/v1/core/polymer_entity/%s/%v", *pdbID, polyIDs[0])
				pStatus, pRaw := a.fetchAllowlistedJSON(ctx, polyURL)
				if polyData, ok := pRaw.(map[string]any); pStatus == http.StatusOK && ok {
					if pIDs, ok := polyData["rcsb_polymer_entity_container_identifiers"].(map[string]any); ok {
						if upIDs, ok := pIDs["uniprot_ids"].([]any); ok && len(upIDs) > 0 {
							if cand, ok := upIDs[0].(string); ok {
								upper := strings.ToUpper(strings.TrimSpace(cand))
								if annUniProtRe.MatchString(upper) {
									uniprotAcc = &upper
								}
							}
						}
					}
					if srcOrgs, ok := polyData["rcsb_entity_source_organism"].([]any); ok && len(srcOrgs) > 0 {
						if first, ok := srcOrgs[0].(map[string]any); ok {
							if sci, ok := first["ncbi_scientific_name"].(string); ok && strings.TrimSpace(sci) != "" {
								organism = strPtr(strings.TrimSpace(sci))
							}
						}
					}
				}
			}
			if npIDs, ok := container["nonpolymer_entity_ids"].([]any); ok {
				limit := len(npIDs)
				if limit > 10 {
					limit = 10
				}
				for _, npID := range npIDs[:limit] {
					npURL := fmt.Sprintf("https://data.rcsb.org/rest/v1/core/nonpolymer_entity/%s/%v", *pdbID, npID)
					npStatus, npRaw := a.fetchAllowlistedJSON(ctx, npURL)
					npData, ok := npRaw.(map[string]any)
					if npStatus != http.StatusOK || !ok {
						continue
					}
					idsMap, _ := npData["rcsb_nonpolymer_entity_container_identifiers"].(map[string]any)
					compID, _ := idsMap["nonpolymer_comp_id"].(string)
					compID = strings.ToUpper(strings.TrimSpace(compID))
					if compID == "" {
						continue
					}
					entMap, _ := npData["rcsb_nonpolymer_entity"].(map[string]any)
					npName, _ := entMap["pdbx_description"].(string)
					npName = strings.TrimSpace(npName)
					if npName == "" {
						npName = compID
					}
					var mw *float64
					if rawMW, ok := entMap["formula_weight"].(float64); ok && !math.IsNaN(rawMW) && !math.IsInf(rawMW, 0) {
						rounded := roundTo(rawMW, 3)
						mw = &rounded
					}
					var formula, smiles *string
					if cc, ok := npData["chem_comp"].(map[string]any); ok {
						if f, ok := cc["formula"].(string); ok && strings.TrimSpace(f) != "" {
							formula = strPtr(strings.TrimSpace(f))
						}
						if sm, ok := cc["smiles"].(string); ok && strings.TrimSpace(sm) != "" {
							smiles = strPtr(strings.TrimSpace(sm))
						}
					}
					ligands = append(ligands, annotationLigandSummaryResponse{
						CompID:          compID,
						Name:            npName,
						Formula:         formula,
						MolecularWeight: mw,
						SMILES:          smiles,
					})
				}
			}
		} else if statusE == http.StatusNotFound {
			rcsbStatus = "not_found"
		} else {
			rcsbStatus = "error"
		}
	}

	if uniprotAcc != nil {
		upStatus, upRaw := a.fetchAllowlistedJSON(ctx, "https://rest.uniprot.org/uniprotkb/"+*uniprotAcc+".json")
		if upData, ok := upRaw.(map[string]any); upStatus == http.StatusOK && ok {
			uniprotStatus = "ok"
			if pdesc, ok := upData["proteinDescription"].(map[string]any); ok {
				if rec, ok := pdesc["recommendedName"].(map[string]any); ok {
					if full, ok := rec["fullName"].(map[string]any); ok {
						if val, ok := full["value"].(string); ok && strings.TrimSpace(val) != "" && proteinName == nil {
							proteinName = strPtr(strings.TrimSpace(val))
						}
					}
				}
			}
			if rawGenes, ok := upData["genes"].([]any); ok {
				for _, g := range rawGenes {
					if gm, ok := g.(map[string]any); ok {
						if gn, ok := gm["geneName"].(map[string]any); ok {
							if val, ok := gn["value"].(string); ok && strings.TrimSpace(val) != "" {
								geneNames = append(geneNames, strings.TrimSpace(val))
							}
						}
					}
				}
			}
			if org, ok := upData["organism"].(map[string]any); ok {
				if sci, ok := org["scientificName"].(string); ok && strings.TrimSpace(sci) != "" && organism == nil {
					organism = strPtr(strings.TrimSpace(sci))
				}
			}
			if seq, ok := upData["sequence"].(map[string]any); ok {
				if l, ok := seq["length"].(float64); ok && math.Trunc(l) == l && l > 0 {
					iv := int(l)
					seqLength = &iv
				}
			}
			features = append(features, parseUniProtFeatures(upData)...)
		} else if upStatus == http.StatusNotFound {
			uniprotStatus = "not_found"
		} else {
			uniprotStatus = "error"
		}

		afCode, afRaw := a.fetchAllowlistedJSON(ctx, "https://alphafold.ebi.ac.uk/api/prediction/"+*uniprotAcc)
		if afList, ok := afRaw.([]any); afCode == http.StatusOK && ok && len(afList) > 0 {
			if entry, ok := afList[0].(map[string]any); ok {
				afStatus = "ok"
				if u, ok := entry["cifUrl"].(string); ok && u != "" {
					afCIFURL = strPtr(u)
				}
				if u, ok := entry["paeDocUrl"].(string); ok && u != "" {
					afPAEURL = strPtr(u)
				}
				if p, ok := entry["globalMetricValue"].(float64); ok && !math.IsNaN(p) && !math.IsInf(p, 0) {
					rounded := roundTo(p, 2)
					afMeanPLDDT = &rounded
				}
			} else {
				afStatus = "error"
			}
		} else if afCode == http.StatusNotFound {
			afStatus = "not_found"
		} else {
			afStatus = "error"
		}
	}

	var rcsbURL, uniprotURL *string
	if pdbID != nil {
		rcsbURL = strPtr("https://www.rcsb.org/structure/" + *pdbID)
	}
	if uniprotAcc != nil {
		uniprotURL = strPtr("https://www.uniprot.org/uniprotkb/" + *uniprotAcc)
	}

	res := proteinAnnotationResponse{
		QueryID:            normID,
		IdentifierKind:     kind,
		PDBID:              pdbID,
		UniProtAccession:   uniprotAcc,
		ProteinName:        proteinName,
		GeneNames:          geneNames,
		Organism:           organism,
		ExperimentalMethod: expMethod,
		ResolutionAngstrom: resolution,
		SequenceLength:     seqLength,
		RCSBURL:            rcsbURL,
		UniProtURL:         uniprotURL,
		AlphaFoldCIFURL:    afCIFURL,
		AlphaFoldPAEURL:    afPAEURL,
		AlphaFoldMeanPLDDT: afMeanPLDDT,
		Sources: annotationSourceStatusesResponse{
			RCSB:      rcsbStatus,
			UniProt:   uniprotStatus,
			AlphaFold: afStatus,
		},
		Features:       features,
		Ligands:        ligands,
		Cached:         false,
		FetchedAtEpoch: float64(now.UnixNano()) / 1e9,
	}

	if rcsbStatus == "ok" || uniprotStatus == "ok" || afStatus == "ok" {
		a.annCache.put(cacheKey, res, now.Add(annCacheTTL))
	}
	write(w, http.StatusOK, res)
}
