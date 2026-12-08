#!/usr/bin/env bash
set -euo pipefail

# Lightweight host health probe for systemd timer + optional dead-man's-switch ping.
# Optional /etc/moleculens/healthcheck.env (mode 0600):
#   HEALTHCHECK_URL="https://hc-ping.com/<uuid>"
#   READY_URL="https://api.moleculens.com/ready"
#   MIN_FREE_GIB="6"
if [[ -f /etc/moleculens/healthcheck.env ]]; then
  # shellcheck disable=SC1091
  source /etc/moleculens/healthcheck.env
fi

READY_URL="${READY_URL:-https://api.moleculens.com/ready}"
MIN_FREE_GIB="${MIN_FREE_GIB:-6}"

fail() {
  local msg="$1"
  echo "UNHEALTHY: $msg" >&2
  if [[ -n "${HEALTHCHECK_URL:-}" ]]; then
    curl -fsS -m 10 --data-raw "$msg" "${HEALTHCHECK_URL%/}/fail" >/dev/null 2>&1 || true
  fi
  exit 1
}

if ! curl -fsS -m 10 "$READY_URL" >/dev/null; then
  fail "readiness check failed at $READY_URL"
fi

free_bytes=$(df -B1 --output=avail / | tail -n 1 | tr -d ' ')
min_bytes=$(( MIN_FREE_GIB * 1024 * 1024 * 1024 ))
if (( free_bytes < min_bytes )); then
  fail "root disk free space below ${MIN_FREE_GIB} GiB ($(( free_bytes / 1073741824 )) GiB free)"
fi

for svc in moleculens-vps1-api-1 moleculens-vps1-chemistry-1 moleculens-vps1-short-1 moleculens-vps1-postgres-1 moleculens-vps1-caddy-1; do
  running=$(docker inspect -f '{{.State.Running}}' "$svc" 2>/dev/null || echo false)
  if [[ "$running" != "true" ]]; then
    fail "container $svc is not running"
  fi
done

if [[ -n "${HEALTHCHECK_URL:-}" ]]; then
  curl -fsS -m 10 "${HEALTHCHECK_URL%/}" >/dev/null 2>&1 || true
fi
echo "OK: ready, $(( free_bytes / 1073741824 )) GiB free, all 5 containers running"
