-- Access timestamp and LRU index for optional cold-artifact eviction.
ALTER TABLE moleculens_v2.jobs ADD COLUMN IF NOT EXISTS last_accessed_at timestamptz;
CREATE INDEX IF NOT EXISTS jobs_done_lru ON moleculens_v2.jobs(COALESCE(last_accessed_at, completed_at) ASC) WHERE state = 'done' AND available;
