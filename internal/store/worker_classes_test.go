package store

import (
	"context"
	"encoding/json"
	"testing"
	"time"

	"github.com/jakekinchen/moleculens-server/internal/contract"
)

func TestPostgresWorkerClassesPreserveReadinessAndClaimOwnership(t *testing.T) {
	s := testStore(t)
	ctx := context.Background()
	all, _ := json.Marshal(contract.Versions)
	long := map[string]string{
		"orbital":                contract.Versions["orbital"],
		"electrostatics":         contract.Versions["electrostatics"],
		"protein_pockets":        contract.Versions["protein_pockets"],
		"protein_electrostatics": contract.Versions["protein_electrostatics"],
	}
	short := map[string]string{
		"conformer":               contract.Versions["conformer"],
		"nomenclature":            contract.Versions["nomenclature"],
		"protein_analyze":         contract.Versions["protein_analyze"],
		"protein_qm_zoom_extract": contract.Versions["protein_qm_zoom_extract"],
		"protein_align":           contract.Versions["protein_align"],
		"protein_mutate_preview":  contract.Versions["protein_mutate_preview"],
		"protein_ribbon":          contract.Versions["protein_ribbon"],
		"protein_story_resolve":   contract.Versions["protein_story_resolve"],
	}
	heartbeat := func(id string, selected map[string]string, extra map[string]string) {
		t.Helper()
		versions, _ := json.Marshal(selected)
		capMap := map[string]string{"compatibility": string(versions)}
		for k, v := range extra {
			capMap[k] = v
		}
		caps, _ := json.Marshal(capMap)
		if err := s.Heartbeat(ctx, id, caps); err != nil {
			t.Fatal(err)
		}
	}
	qmCaps := map[string]string{"psi4": "1.11", "rdkit": "2026.3.4", "xtb": "6.7.1"}
	shortCaps := map[string]string{"rdkit": "2026.3.4", "openclatura": "0.1.2", "java": "openjdk 21"}
	allCaps := map[string]string{"psi4": "1.11", "rdkit": "2026.3.4", "xtb": "6.7.1", "openclatura": "0.1.2", "java": "openjdk 21"}

	// Long worker alone is insufficient without short worker.
	heartbeat("long", long, qmCaps)
	if s.Ready(ctx, string(all)) == nil {
		t.Fatal("missing short worker was considered ready")
	}
	// Slim short worker (no psi4/xtb) + QM worker (no java/openclatura) satisfies full readiness.
	heartbeat("short", short, shortCaps)
	if err := s.Ready(ctx, string(all)); err != nil {
		t.Fatalf("split slim short + QM workers failed readiness: %v", err)
	}
	// Missing java on short worker must fail nomenclature readiness.
	heartbeat("short", short, map[string]string{"rdkit": "2026.3.4", "openclatura": "0.1.2", "java": "unavailable"})
	if s.Ready(ctx, string(all)) == nil {
		t.Fatal("short worker without java was considered ready for nomenclature")
	}
	heartbeat("short", short, shortCaps)

	for _, kind := range []string{"orbital", "nomenclature", "protein_analyze", "protein_pockets"} {
		request, _ := json.Marshal(map[string]string{"compatibility": contract.Versions[kind]})
		if _, _, err := s.Admit(ctx, kind, kind, request, 10); err != nil {
			t.Fatal(err)
		}
	}
	versions, _ := json.Marshal(short)
	job, err := s.ClaimCompatible(ctx, "short", time.Minute, versions)
	if err != nil || job.Kind != "nomenclature" {
		t.Fatalf("short worker consumed long work or missed naming: %v %v", job, err)
	}
	job, err = s.ClaimCompatible(ctx, "short", time.Minute, versions)
	if err != nil || job == nil || job.Kind != "protein_analyze" {
		t.Fatalf("short worker missed protein analysis: %v %v", job, err)
	}
	if _, err := s.Pool.Exec(ctx, `UPDATE moleculens_v2.workers SET heartbeat=now()-interval '31 seconds' WHERE id='short'`); err != nil {
		t.Fatal(err)
	}
	if s.Ready(ctx, string(all)) == nil {
		t.Fatal("stale short worker was considered ready")
	}
	heartbeat("short", map[string]string{"conformer": "wrong-version", "nomenclature": contract.Versions["nomenclature"]}, shortCaps)
	if s.Ready(ctx, string(all)) == nil {
		t.Fatal("wrong compatibility was considered ready")
	}
	heartbeat("normal", contract.Versions, allCaps)
	if err := s.Ready(ctx, string(all)); err != nil {
		t.Fatalf("normal all-kind worker regressed: %v", err)
	}
	active, err := s.ActiveWorkers(ctx)
	if err != nil || active < 1 {
		t.Fatalf("unexpected active workers count: %d (%v)", active, err)
	}
}

func TestTouchAccessAndColdAvailableJobs(t *testing.T) {
	s := testStore(t)
	ctx := context.Background()
	j1, _, err := s.Admit(ctx, "orbital", "cold-1", []byte(`{}`), 10)
	if err != nil {
		t.Fatal(err)
	}
	c1, err := s.Claim(ctx, "w", time.Minute)
	if err != nil {
		t.Fatal(err)
	}
	if err = s.Complete(ctx, c1, []byte(`{"ok":1}`)); err != nil {
		t.Fatal(err)
	}
	j2, _, err := s.Admit(ctx, "orbital", "warm-2", []byte(`{}`), 10)
	if err != nil {
		t.Fatal(err)
	}
	c2, err := s.Claim(ctx, "w", time.Minute)
	if err != nil {
		t.Fatal(err)
	}
	if err = s.Complete(ctx, c2, []byte(`{"ok":2}`)); err != nil {
		t.Fatal(err)
	}

	// Age both completed jobs to 10 days ago, then touch j2 so only j1 stays cold.
	if _, err = s.Pool.Exec(ctx, `UPDATE moleculens_v2.jobs SET completed_at = now() - interval '10 days'`); err != nil {
		t.Fatal(err)
	}
	if err = s.TouchAccess(ctx, j2.ID); err != nil {
		t.Fatal(err)
	}
	cold, err := s.ColdAvailableJobs(ctx, 7*24*time.Hour, 10)
	if err != nil {
		t.Fatal(err)
	}
	if len(cold) != 1 || cold[0].ID != j1.ID {
		t.Fatalf("expected only %s to be cold, got %+v", j1.ID, cold)
	}
}

func TestCheckRequiresProteinMigration(t *testing.T) {
	s := testStore(t)
	ctx := context.Background()
	if _, err := s.Pool.Exec(ctx, `DELETE FROM public.moleculens_migrations WHERE name='004_protein_job_kinds.sql'`); err != nil {
		t.Fatal(err)
	}
	if err := s.Check(ctx); err == nil {
		t.Fatal("startup accepted a database without the protein job migration")
	}
	if err := s.Migrate(ctx); err != nil {
		t.Fatal(err)
	}
	if err := s.Check(ctx); err != nil {
		t.Fatal(err)
	}
}
