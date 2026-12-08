package httpapi

import (
	"math"
	"net"
	"net/http"
	"net/netip"
	"strings"
	"sync"
	"time"
)

const maxTrackedIPs = 10000

type tokenBucket struct {
	tokens   float64
	lastSeen time.Time
}

// ipRateLimiter is a bounded, dependency-free per-IP token bucket limiter.
type ipRateLimiter struct {
	ratePerSec float64
	burst      float64

	mu        sync.Mutex
	buckets   map[string]*tokenBucket
	lastPrune time.Time
}

func newIPRateLimiter(rpm float64, burst int) *ipRateLimiter {
	if rpm <= 0 {
		return nil
	}
	if burst < 1 {
		burst = 1
	}
	return &ipRateLimiter{
		ratePerSec: rpm / 60.0,
		burst:      float64(burst),
		buckets:    make(map[string]*tokenBucket),
		lastPrune:  time.Now(),
	}
}

func (l *ipRateLimiter) Allow(ip string) (bool, int) {
	if l == nil {
		return true, 0
	}
	now := time.Now()
	l.mu.Lock()
	defer l.mu.Unlock()

	if now.Sub(l.lastPrune) >= 2*time.Minute || len(l.buckets) >= maxTrackedIPs {
		for k, b := range l.buckets {
			if now.Sub(b.lastSeen) > 10*time.Minute {
				delete(l.buckets, k)
			}
		}
		l.lastPrune = now
		// Bound worst-case memory under spoofed IP floods.
		if len(l.buckets) >= maxTrackedIPs {
			clear(l.buckets)
		}
	}

	b, ok := l.buckets[ip]
	if !ok {
		b = &tokenBucket{tokens: l.burst, lastSeen: now}
		l.buckets[ip] = b
	} else {
		elapsed := now.Sub(b.lastSeen).Seconds()
		if elapsed > 0 {
			b.tokens = math.Min(l.burst, b.tokens+elapsed*l.ratePerSec)
		}
		b.lastSeen = now
	}
	if b.tokens >= 1.0 {
		b.tokens -= 1.0
		return true, 0
	}
	waitSec := int(math.Ceil((1.0 - b.tokens) / l.ratePerSec))
	if waitSec < 1 {
		waitSec = 1
	}
	return false, waitSec
}

func parseAddrIP(raw string) (netip.Addr, bool) {
	host := strings.TrimSpace(raw)
	if h, _, err := net.SplitHostPort(host); err == nil {
		host = h
	}
	addr, err := netip.ParseAddr(host)
	if err != nil {
		return netip.Addr{}, false
	}
	return addr.Unmap(), true
}

func isTrustedProxy(addr netip.Addr) bool {
	return addr.IsLoopback() || addr.IsPrivate() || addr.IsLinkLocalUnicast()
}

// clientIP resolves the caller IP safely: X-Forwarded-For is trusted only when
// the immediate peer is a loopback or private reverse proxy (e.g. Caddy), and
// selects the right-most non-private hop so client-injected headers cannot spoof IPs.
func clientIP(r *http.Request) string {
	remote, ok := parseAddrIP(r.RemoteAddr)
	if ok && isTrustedProxy(remote) {
		if xff := r.Header.Get("X-Forwarded-For"); xff != "" {
			parts := strings.Split(xff, ",")
			for i := len(parts) - 1; i >= 0; i-- {
				if ip, valid := parseAddrIP(parts[i]); valid && !isTrustedProxy(ip) {
					return ip.String()
				}
			}
			for i := len(parts) - 1; i >= 0; i-- {
				if ip, valid := parseAddrIP(parts[i]); valid {
					return ip.String()
				}
			}
		}
	}
	if ok {
		return remote.String()
	}
	return "unknown"
}
