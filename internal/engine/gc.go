package engine

import (
	"context"
	"fmt"
	"os"
	"path/filepath"
	"regexp"
	"time"
)

var hashName = regexp.MustCompile(`^[0-9a-f]{64}$`)
var tokenName = regexp.MustCompile(`^[0-9a-f]{32}$`)

// GCStore abstracts the durable authority lookups required by CollectOrphans.
type GCStore interface {
	HeldAttempts(ctx context.Context) (map[string]bool, error)
	IsAttemptHeld(ctx context.Context, key, token string) (bool, error)
}

// CollectOrphans retains every completed result, every currently owned attempt,
// and ambiguous publications. It only removes retired, unreferenced attempts
// after 24h (well beyond the maximum 2h process deadline), up to 100 per run.
func CollectOrphans(ctx context.Context, s GCStore, root string, apply bool) ([]string, error) {
	held, e := s.HeldAttempts(ctx)
	if e != nil {
		return nil, e
	}
	entries, e := os.ReadDir(root)
	if e != nil {
		return nil, e
	}
	candidates := []string{}
	for _, key := range entries {
		if !key.IsDir() || !hashName.MatchString(key.Name()) {
			continue
		}
		keyDir := filepath.Join(root, key.Name())
		attempts, e := os.ReadDir(keyDir)
		if e != nil {
			return candidates, e
		}
		for _, attempt := range attempts {
			if !attempt.IsDir() || !tokenName.MatchString(attempt.Name()) {
				continue
			}
			rel := key.Name() + "/" + attempt.Name()
			if held[rel] {
				continue
			}
			path := filepath.Join(root, rel)
			info, e := attempt.Info()
			if e != nil {
				return candidates, e
			}
			if time.Since(info.ModTime()) < 24*time.Hour {
				continue
			}
			if _, e = os.Stat(filepath.Join(path, "publication-uncertain")); e == nil {
				continue
			} else if !os.IsNotExist(e) {
				return candidates, e
			}
			candidates = append(candidates, rel)
			if apply { // Recheck authority immediately before deletion; ambiguity aborts.
				stillHeld, e := s.IsAttemptHeld(ctx, key.Name(), attempt.Name())
				if e != nil {
					return candidates, e
				}
				if stillHeld {
					return candidates, fmt.Errorf("attempt acquired a reference; aborting collection")
				}
				if e = os.RemoveAll(path); e != nil {
					return candidates, e
				}
			}
			if len(candidates) >= 100 {
				return candidates, nil
			}
		}
		if apply {
			// Best-effort removal of now-empty key directory; os.Remove only removes empty dirs.
			_ = os.Remove(keyDir)
		}
	}
	return candidates, nil
}
