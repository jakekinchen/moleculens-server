-- Supporting indexes for lease reaping, orphan GC authority checks, and worker heartbeats.
CREATE INDEX IF NOT EXISTS jobs_cache_token ON moleculens_v2.jobs(cache_key, token) WHERE token IS NOT NULL;
CREATE INDEX IF NOT EXISTS jobs_running_lease ON moleculens_v2.jobs(lease_until) WHERE state = 'running';
CREATE INDEX IF NOT EXISTS workers_heartbeat ON moleculens_v2.workers(heartbeat);
