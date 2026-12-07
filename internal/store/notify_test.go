package store

import (
	"context"
	"testing"
	"time"
)

func TestNotifierDeliversAdmitAndCompleteEvents(t *testing.T) {
	s := testStore(t)
	ctx, cancel := context.WithCancel(context.Background())
	defer cancel()

	jobNotify := s.StartNotifier(ctx, ChannelJobs)
	doneNotify := s.StartNotifier(ctx, ChannelJobDone)
	defer func() {
		cancel()
		<-jobNotify.Done()
		<-doneNotify.Done()
	}()

	jobCh, unsubJob := jobNotify.Subscribe("")
	defer unsubJob()

	// Give the LISTEN loop a brief moment to establish subscriptions.
	time.Sleep(100 * time.Millisecond)

	j, cached, err := s.Admit(ctx, "conformer", "notify-key", []byte(`{}`), 10)
	if err != nil || cached {
		t.Fatalf("admit failed: %v cached=%v", err, cached)
	}
	select {
	case <-jobCh:
	case <-time.After(3 * time.Second):
		t.Fatal("did not receive LISTEN notification for Admit")
	}

	doneCh, unsubDone := doneNotify.Subscribe(j.ID)
	defer unsubDone()

	claimed, err := s.Claim(ctx, "worker-notify", time.Minute)
	if err != nil {
		t.Fatal(err)
	}
	if err = s.Complete(ctx, claimed, []byte(`{"ok":true}`)); err != nil {
		t.Fatal(err)
	}
	select {
	case <-doneCh:
	case <-time.After(3 * time.Second):
		t.Fatal("did not receive LISTEN notification for Complete")
	}

	// Lock-free cache-hit fast path in Admit must return the completed job.
	hit, cached, err := s.Admit(ctx, "conformer", "notify-key", []byte(`{}`), 10)
	if err != nil || !cached || hit.ID != j.ID {
		t.Fatalf("expected cache hit for %s, got %+v cached=%v err=%v", j.ID, hit, cached, err)
	}

	// Verify encapsulated Counts, HeldAttempts, IsAttemptHeld, RemoveWorker, PruneWorkers.
	counts, err := s.Counts(ctx)
	if err != nil || counts.Done != 1 || counts.Pending != 0 {
		t.Fatalf("unexpected counts: %+v %v", counts, err)
	}
	held, err := s.HeldAttempts(ctx)
	if err != nil || !held["notify-key/"+*claimed.Token] {
		t.Fatalf("held attempts missing completed token: %v %v", held, err)
	}
	ok, err := s.IsAttemptHeld(ctx, "notify-key", *claimed.Token)
	if err != nil || !ok {
		t.Fatalf("IsAttemptHeld=%v err=%v", ok, err)
	}

	if err = s.Heartbeat(ctx, "w-live", []byte(`{}`)); err != nil {
		t.Fatal(err)
	}
	if err = s.Heartbeat(ctx, "w-stale", []byte(`{}`)); err != nil {
		t.Fatal(err)
	}
	if _, err = s.Pool.Exec(ctx, `UPDATE moleculens_v2.workers SET heartbeat=now()-interval '2 hours' WHERE id='w-stale'`); err != nil {
		t.Fatal(err)
	}
	if err = s.PruneWorkers(ctx, time.Hour); err != nil {
		t.Fatal(err)
	}
	if err = s.RemoveWorker(ctx, "w-live"); err != nil {
		t.Fatal(err)
	}
	var remaining int
	if err = s.Pool.QueryRow(ctx, `SELECT count(*) FROM moleculens_v2.workers`).Scan(&remaining); err != nil || remaining != 0 {
		t.Fatalf("expected 0 workers after prune+remove, got %d (%v)", remaining, err)
	}
}
