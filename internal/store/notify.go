package store

import (
	"context"
	"log/slog"
	"sync"
	"time"

	"github.com/jackc/pgx/v5"
	"github.com/jackc/pgx/v5/pgxpool"
)

const (
	ChannelJobs    = "moleculens_jobs"
	ChannelJobDone = "moleculens_job_done"
)

// Notifier maintains a single PostgreSQL LISTEN connection and fans out
// notifications to in-process subscribers without per-request DB connections.
type Notifier struct {
	pool    *pgxpool.Pool
	channel string

	mu   sync.Mutex
	subs map[string]map[chan struct{}]struct{}
	done chan struct{}
}

// StartNotifier opens a background PostgreSQL LISTEN loop bound to ctx.
// Callers may subscribe to a specific payload key or "" for all payloads.
func (s *Store) StartNotifier(ctx context.Context, channel string) *Notifier {
	n := &Notifier{
		pool:    s.Pool,
		channel: channel,
		subs:    make(map[string]map[chan struct{}]struct{}),
		done:    make(chan struct{}),
	}
	go n.run(ctx)
	return n
}

// Done is closed once the background listener goroutine has exited.
func (n *Notifier) Done() <-chan struct{} { return n.done }

// Subscribe registers for notifications matching key (or all notifications when
// key == ""). The returned channel is buffered (size 1) and coalesces wakeups.
func (n *Notifier) Subscribe(key string) (<-chan struct{}, func()) {
	ch := make(chan struct{}, 1)
	if n == nil {
		return ch, func() {}
	}
	n.mu.Lock()
	set := n.subs[key]
	if set == nil {
		set = make(map[chan struct{}]struct{})
		n.subs[key] = set
	}
	set[ch] = struct{}{}
	n.mu.Unlock()

	var once sync.Once
	return ch, func() {
		once.Do(func() {
			n.mu.Lock()
			if set := n.subs[key]; set != nil {
				delete(set, ch)
				if len(set) == 0 {
					delete(n.subs, key)
				}
			}
			n.mu.Unlock()
		})
	}
}

func (n *Notifier) dispatch(payload string) {
	n.mu.Lock()
	defer n.mu.Unlock()
	for ch := range n.subs[""] {
		select {
		case ch <- struct{}{}:
		default:
		}
	}
	if payload != "" {
		for ch := range n.subs[payload] {
			select {
			case ch <- struct{}{}:
			default:
			}
		}
	}
}

func (n *Notifier) wakeAll() {
	n.mu.Lock()
	defer n.mu.Unlock()
	for _, set := range n.subs {
		for ch := range set {
			select {
			case ch <- struct{}{}:
			default:
			}
		}
	}
}

func (n *Notifier) run(ctx context.Context) {
	defer close(n.done)
	listenSQL := "LISTEN " + pgx.Identifier{n.channel}.Sanitize()
	reconnected := false
	for ctx.Err() == nil {
		conn, err := n.pool.Acquire(ctx)
		if err != nil {
			if ctx.Err() != nil {
				return
			}
			slog.Warn("postgres listener acquire failed", "channel", n.channel, "error", err)
			reconnected = true
			if !sleepCtx(ctx, time.Second) {
				return
			}
			continue
		}
		if _, err = conn.Exec(ctx, listenSQL); err != nil {
			conn.Release()
			if ctx.Err() != nil {
				return
			}
			slog.Warn("postgres LISTEN failed", "channel", n.channel, "error", err)
			reconnected = true
			if !sleepCtx(ctx, time.Second) {
				return
			}
			continue
		}
		if reconnected {
			// Wake waiting subscribers in case an event fired while disconnected.
			n.wakeAll()
			reconnected = false
		}
		for {
			msg, err := conn.Conn().WaitForNotification(ctx)
			if err != nil {
				conn.Release()
				if ctx.Err() != nil {
					return
				}
				slog.Warn("postgres listener disconnected", "channel", n.channel, "error", err)
				reconnected = true
				if !sleepCtx(ctx, time.Second) {
					return
				}
				break
			}
			n.dispatch(msg.Payload)
		}
	}
}

func sleepCtx(ctx context.Context, d time.Duration) bool {
	t := time.NewTimer(d)
	defer t.Stop()
	select {
	case <-ctx.Done():
		return false
	case <-t.C:
		return true
	}
}
