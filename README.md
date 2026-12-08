# MolecuLens Server

Go-owned HTTP service, PostgreSQL job queue, and process supervisor for molecular chemistry calculations (Psi4 orbital/density overlays, xTB/Gasteiger electrostatics, RDKit 3D conformers, and Openclatura/OPSIN systematic nomenclature).

## Architecture

```text
┌────────┐   HTTPS   ┌───────┐   HTTP    ┌────────────────┐   SQL / LISTEN   ┌────────────┐
│ Client │──────────▶│ Caddy │──────────▶│ moleculens api │◀────────────────▶│ PostgreSQL │
└────────┘           └───────┘           └───────┬────────┘                  └─────┬──────┘
                                                 │ read-only                       │ SKIP LOCKED
                                                 │ manifests                       │ leases + NOTIFY
                                         ┌───────▼────────┐                  ┌─────▼───────────┐
                                         │ Artifact Store │◀─────────────────│moleculens worker│
                                         │ (content-hash) │   sealed writes  │ (Go supervisor) │
                                         └────────────────┘                  └─────┬───────────┘
                                                                                   │ stdio / private dir
                                                                                   │ no DB credentials
                                                                             ┌─────▼───────────┐
                                                                             │ Python Adapter  │
                                                                             │Psi4/RDKit/xTB/  │
                                                                             │Openclatura/OPSIN│
                                                                             └─────────────────┘
```

- **Go (`cmd/moleculens`, `internal/`)** owns HTTP ingress, request validation/identity, PostgreSQL queue & leases, `LISTEN`/`NOTIFY` wakeups, subprocess supervision, artifact integrity verification, and conservative orphan GC.
- **Python (`src/moleculens/adapter`, `src/moleculens/compute`)** owns native scientific execution only and never receives database credentials.
- See [protocol and state model](docs/go-protocol.md), [OVH launch record](docs/ovh-launch-2026-11-03.md), [release runbook](docs/go-release-runbook.md), and [OVH operations](ops/ovh/README.md).

## CLI Modes

The single static Go binary (`moleculens`) runs four explicit modes:

```bash
moleculens migrate                                # Explicit schema migrations (sole DDL owner)
moleculens api --artifacts /var/go-artifacts ...  # HTTP API server
moleculens worker --artifacts /var/go-artifacts   # Chemistry job worker (--kinds, --warm, --lease, --timeout)
moleculens gc --artifacts /var/go-artifacts       # Orphan attempt dry-run (add --apply to delete)
```

### Key Flags & Environment Variables

| Flag | Environment Variable | Default | Notes |
|---|---|---|---|
| — | `DATABASE_URL` | required | PostgreSQL connection URL (UTF-8 database) |
| `--listen` | `LISTEN_ADDR` | `:8000` | HTTP listen address (`api`) |
| `--artifacts` | `ARTIFACT_ROOT` | `var/go-artifacts` | New content-addressed artifact root |
| `--legacy-artifacts` | `LEGACY_ARTIFACT_ROOT` | `var/cache` | Read-only historical artifact root |
| — | `ALLOWED_ORIGINS` | `http://localhost:3000` | Comma-separated CORS origins (whitespace trimmed) |
| `--capacity` | — | `100` | Max pending + running jobs (`1..10000`) |
| `--max-requests` | `MAX_CONCURRENT_REQUESTS` | `64` | Max concurrent non-probe HTTP requests (`4..1024`) |
| `--max-reads` | `MAX_CONCURRENT_READS` | `4` | Max concurrent artifact integrity reads (`1..32`) |
| `--rate-submit-rpm` / `--rate-submit-burst` | `RATE_SUBMIT_RPM` / `RATE_SUBMIT_BURST` | `30` / `10` | Per-IP `POST` rate limit (`0` disables) |
| `--rate-read-rpm` / `--rate-read-burst` | `RATE_READ_RPM` / `RATE_READ_BURST` | `300` / `60` | Per-IP `GET` rate limit (`0` disables) |
| `--admission-token` | `ADMISSION_TOKEN` | unset | Optional `Authorization: Bearer` token for `POST /v1/*` |
| `--db-max-conns` | `DB_MAX_CONNS` | `10` (api) / `4` (worker) / `2` (gc, migrate) | Per-role PostgreSQL pool ceiling (`2..64`) |
| `--kinds` | — | all | Comma-separated worker classes (`orbital,electrostatics` or `conformer,nomenclature`) |
| `--warm` | — | `false` | Bounded persistent stdio adapter (permitted only for `conformer`/`nomenclature` workers; keeps OPSIN JVM warm) |
| `--lease` | — | `30s` | Worker attempt lease duration (`>=15s`) |
| `--timeout` | — | `5m` | Default max attempt duration (`1s..2h`) |
| `--orbital-timeout` / `--electrostatics-timeout` / `--conformer-timeout` / `--nomenclature-timeout` | — | `0` / `15m` / `45s` / `8s` | Per-kind attempt deadlines (`0` uses `--timeout`) |
| `--attempt-disk-mib` | — | `1024` | Private scratch budget per attempt in MiB (`1024..16384`) |
| `--evict-target-free-gib` / `--evict-min-age` | — | `0` (off) / `168h` | Optional cold-artifact LRU eviction target for `gc` |
| `--psi4-threads` | `PSI4_NUM_THREADS` | `1` | Psi4 / OpenMP / OpenBLAS thread count (`1..32`) |
| `--psi4-memory-mb` | `PSI4_MEMORY_MB` | `1024` | Psi4 memory limit in MB (`256..65536`) |
| `--quiesced` | — | `false` | Serve existing jobs/artifacts while returning 503 on new admissions |

## API Endpoints

- `GET /live` — Process liveness (never blocked by concurrency/rate limits)
- `GET /health`, `GET /ready` — Readiness (DB + live compatible workers with per-kind capabilities + storage reserve)
- `GET /metrics` — Prometheus exposition metrics (HTTP latency/status, cache hits/misses, rate limits, job states, active workers, disk bytes; blocked externally by Caddy)
- `GET /metrics/cache` — Durable job state counts (blocked externally by Caddy in `docker/Caddyfile.vps1`)
- `POST /v1/orbitals/compute`, `GET /v1/orbitals/jobs/{id}`, `GET /v1/orbitals/artifacts/{key}/{file}`
- `POST /v1/electrostatics/compute`, `GET /v1/electrostatics/jobs/{id}`, `GET /v1/electrostatics/artifacts/{key}/{file}`
- `POST /v1/conformers/compute`, `GET /v1/conformers/jobs/{id}`, `GET /v1/conformers/artifacts/{key}/{file}`
- `POST /v1/nomenclature/explain` — Guarded Openclatura + persistent-JVM OPSIN systematic naming with viewer-safe atom mapping

## Building & Testing

### Go tests & release build (Go 1.27.3)

```bash
# Unit tests (set TEST_DATABASE_URL to include real PostgreSQL & HTTP integration suites)
go vet ./...
go test -race ./...

# Build static linux/amd64 Go binary + pinned engine/api/worker images
scripts/build_go_release.sh
```

### Python chemistry & regression tests

```bash
uv sync --frozen --extra dev
uv run ruff check . && uv run ruff format --check .
uv run pytest tests/unit -q
```

### Deployment profiles

- **Single-host small VPS (`compose.vps1.yml`)**: PostgreSQL 16 (`max_connections=32`), Caddy TLS proxy, Go API, one long chemistry worker (`orbital,electrostatics`), and one warm short worker (`conformer,nomenclature`).
- **Standard candidate (`compose.go.yml`)**: Go API + all-kind worker against operator-supplied PostgreSQL.
- Automatic push-to-main SSH deployment is retired; use explicit migrations and immutable image digests per [docs/go-release-runbook.md](docs/go-release-runbook.md).

## License

MIT
