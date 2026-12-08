#!/usr/bin/env bash
set -euo pipefail
[[ "$(id -u)" == 0 ]] || { echo 'Run this backup with sudo.' >&2; exit 1; }
cd /opt/moleculens
umask 077

# Optional root-owned off-host backup & dead-man's-switch config (0600):
#   BACKUP_RCLONE_REMOTE="r2:moleculens-backups/db"
#   BACKUP_S3_URI="s3://moleculens-backups/db"
#   BACKUP_AGE_RECIPIENT="age1..."
#   BACKUP_HEALTHCHECK_URL="https://hc-ping.com/<uuid>"
if [[ -f /etc/moleculens/backup.env ]]; then
  # shellcheck disable=SC1091
  source /etc/moleculens/backup.env
fi

notify_fail() {
  if [[ -n "${BACKUP_HEALTHCHECK_URL:-}" ]]; then
    curl -fsS -m 10 "${BACKUP_HEALTHCHECK_URL%/}/fail" >/dev/null 2>&1 || true
  fi
}
trap notify_fail ERR

backup_dir=/var/backups/moleculens
install -d -m 0700 "$backup_dir"
exec 9>/run/moleculens-database-backup.lock
flock -n 9 || { echo 'A database backup is already running.' >&2; exit 1; }
available=$(df -B1 --output=avail "$backup_dir" | tail -n 1 | tr -d ' ')
(( available > 5368709120 )) || { echo 'Less than 5 GiB free: investigate storage before backing up.' >&2; exit 1; }
stamp=$(date -u +%Y%m%dT%H%M%SZ)
partial="$backup_dir/db-$stamp.dump.partial"
final="$backup_dir/db-$stamp.dump"
dc=(docker compose --env-file .env -f compose.vps1.yml)
"${dc[@]}" exec -T postgres pg_dump -U moleculens -d moleculens --format=custom < /dev/null > "$partial"
"${dc[@]}" exec -T postgres pg_restore --list < "$partial" > /dev/null
mv "$partial" "$final"
sha256sum "$final" > "$final.sha256"

# Optional encrypted off-host replication (R2/B2/S3 via rclone or awscli).
upload_file="$final"
upload_sha="$final.sha256"
cleanup_enc=()
if [[ -n "${BACKUP_AGE_RECIPIENT:-}" ]]; then
  enc="$final.age"
  age -r "$BACKUP_AGE_RECIPIENT" -o "$enc" "$final"
  sha256sum "$enc" > "$enc.sha256"
  upload_file="$enc"
  upload_sha="$enc.sha256"
  cleanup_enc=("$enc" "$enc.sha256")
fi

if [[ -n "${BACKUP_RCLONE_REMOTE:-}" ]]; then
  rclone copyto "$upload_file" "${BACKUP_RCLONE_REMOTE%/}/$(basename "$upload_file")"
  rclone copyto "$upload_sha" "${BACKUP_RCLONE_REMOTE%/}/$(basename "$upload_sha")"
elif [[ -n "${BACKUP_S3_URI:-}" ]]; then
  aws s3 cp "$upload_file" "${BACKUP_S3_URI%/}/$(basename "$upload_file")" --only-show-errors
  aws s3 cp "$upload_sha" "${BACKUP_S3_URI%/}/$(basename "$upload_sha")" --only-show-errors
fi
if (( ${#cleanup_enc[@]} > 0 )); then
  rm -f "${cleanup_enc[@]}"
fi

# Rotate only this script's completed local dumps, keeping the seven newest.
python3 - "$backup_dir" <<'PY'
import re, sys
from pathlib import Path
root=Path(sys.argv[1])
files=sorted(p for p in root.iterdir() if re.fullmatch(r'db-\d{8}T\d{6}Z\.dump',p.name))
for old in files[:-7]:
    old.unlink()
    old.with_name(old.name+'.sha256').unlink(missing_ok=True)
PY

if [[ -n "${BACKUP_HEALTHCHECK_URL:-}" ]]; then
  curl -fsS -m 10 "${BACKUP_HEALTHCHECK_URL%/}" >/dev/null 2>&1 || true
fi
printf '%s\n' "$final"
