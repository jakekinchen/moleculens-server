# OVH operations

Runtime: `/opt/moleculens`, project `moleculens-vps1`. Use the immutable image IDs in the current launch receipt. The private `.env` is root-owned, mode 0600. Only Caddy publishes ports. Keep legacy artifacts read-only and separate from new attempt storage.

`backup-database.sh` and the two systemd units are the deployed daily logical backup. Install the script at `/opt/moleculens/backup-database.sh` and the units under `/etc/systemd/system/`; then enable `moleculens-database-backup.timer`. Dumps retain seven local versions under `/var/backups/moleculens`. To enable automatic off-host replication (Cloudflare R2, Backblaze B2, or S3) and dead-man's-switch alerting, create root-owned `/etc/moleculens/backup.env` (`0600`) with `BACKUP_RCLONE_REMOTE` (or `BACKUP_S3_URI`), optional `BACKUP_AGE_RECIPIENT`, and `BACKUP_HEALTHCHECK_URL`. Install `check-host-health.sh` + `moleculens-healthcheck.{service,timer}` with `/etc/moleculens/healthcheck.env` (`HEALTHCHECK_URL`, `MIN_FREE_GIB`) for 5-minute readiness/disk/container alerting.

Optional cold-artifact LRU eviction is supported by `moleculens gc --evict-target-free-gib <N> --evict-min-age 168h --apply` (disabled by default; `gc` retains all completed results unless `--evict-target-free-gib` is explicitly set).

Run a logical restore check while job rows are stable (quiesce admission and wait for active attempts to finish first):

```sh
sudo python3 verify_restore.py --dump /var/backups/moleculens/<dump>.dump --output /opt/moleculens/receipts/restore-check.json --legacy-manifest /home/ubuntu/migration-backup/cache-initial-manifest.json
```

This creates and removes a uniquely named check database. It checks every Go job row, both historical tables, every referenced completed Go artifact, and optionally every historical artifact. It does not overwrite the live database or artifact volumes.

The current VPS profile has one chemistry worker and one conformer/naming worker. Each requires its configured attempt disk budget plus 2 GiB free before claiming work. API readiness/admission requires 2 GiB. Outer attempts are bounded at two hours, naming at eight seconds. Do not add replicas without revisiting total storage, CPU and RAM reserves. A syntactically accepted molecule is not a guarantee that its calculation fits these bounds. Check disk space, container memory/OOM events, queue state, and the latest backup/timer status when investigating a stalled queue.

`moleculens gc` defaults to a dry run. `gc --apply` removes only eligible unreferenced attempts older than 24 hours; completed results and uncertain publications remain retained. Do not change ages or remove referenced data to admit work. See the release runbook for rollback using the retained compatible Go API in quiesced mode.

The `moleculens-artifact-gc` systemd units run this bounded cleanup daily through the optional `gc` service. Install both units under `/etc/systemd/system/` and enable the timer after checking a dry run with `docker compose --env-file .env -f compose.vps1.yml run --rm --no-deps gc`. This service mounts only the new artifact volume. It does not mount historical storage.

For a backup taken while an existing attempt is still running, add `--allow-inflight`. Quiesce new admissions while checking the dump so the identity set stays stable. The verifier then checks all persisted identities/inputs and every terminal snapshot row, while allowing live leases and state to advance. Its private receipt lists in-flight directories for exclusion from a published-artifact archive; the stored requests resume under fresh attempt ownership after recovery. Keep those private workspace paths out of public receipts.
