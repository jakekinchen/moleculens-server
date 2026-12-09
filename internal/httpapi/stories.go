package httpapi

import (
	_ "embed"
	"encoding/json"
	"fmt"
	"net/http"
	"strings"
	"sync"
)

//go:embed stories_catalog.json
var embeddedStoriesCatalog []byte

var (
	storiesOnce sync.Once
	storiesRaw  json.RawMessage
	storiesByID map[string]json.RawMessage
	storiesErr  error
)

func initStoriesCatalog() {
	storiesOnce.Do(func() {
		var envelope struct {
			Stories []json.RawMessage `json:"stories"`
		}
		if err := json.Unmarshal(embeddedStoriesCatalog, &envelope); err != nil {
			storiesErr = err
			return
		}
		byID := make(map[string]json.RawMessage, len(envelope.Stories))
		for _, raw := range envelope.Stories {
			var head struct {
				ID string `json:"id"`
			}
			if err := json.Unmarshal(raw, &head); err != nil || head.ID == "" {
				storiesErr = fmt.Errorf("invalid embedded story entry: %w", err)
				return
			}
			byID[head.ID] = raw
		}
		storiesRaw = json.RawMessage(embeddedStoriesCatalog)
		storiesByID = byID
	})
}

func (a *API) listProteinStories(w http.ResponseWriter, r *http.Request) {
	initStoriesCatalog()
	if storiesErr != nil {
		failure(w, http.StatusInternalServerError, "stories_unavailable", "Guided stories catalog unavailable")
		return
	}
	write(w, http.StatusOK, storiesRaw)
}

func (a *API) getProteinStory(w http.ResponseWriter, r *http.Request) {
	initStoriesCatalog()
	if storiesErr != nil {
		failure(w, http.StatusInternalServerError, "stories_unavailable", "Guided stories catalog unavailable")
		return
	}
	id := strings.TrimSpace(r.PathValue("id"))
	raw, ok := storiesByID[id]
	if !ok {
		failure(w, http.StatusNotFound, "story_not_found", fmt.Sprintf("Unknown guided story ID: %q", id))
		return
	}
	write(w, http.StatusOK, raw)
}
