-- Keep the original job kinds admissible for a rollback to the previous API.
ALTER TABLE moleculens_v2.jobs
 DROP CONSTRAINT jobs_kind_check,
 ADD CONSTRAINT jobs_kind_check CHECK (kind IN (
  'orbital', 'electrostatics', 'conformer', 'nomenclature',
  'protein_analyze', 'protein_qm_zoom_extract', 'protein_pockets',
  'protein_electrostatics', 'protein_align', 'protein_mutate_preview',
  'protein_ribbon', 'protein_story_resolve'
 ));
