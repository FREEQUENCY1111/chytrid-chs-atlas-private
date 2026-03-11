# AUTHORITY_MAP_REFRESH

## Current Local Authority Order

1. `validation_round1/VALIDATION_ROUND1.md`
2. `figures_clean/`
3. `morning_review_package/`
4. `primer_design_review/`
5. `primer_selection_package/`
6. `chytrid-chs-atlas-private/output/classifier_validation_20260310/`
7. `codex_handoff_complete/`
8. `codex_export_for_new_chat/`

## Active Current Authority

### Validation authority
- `validation_round1/VALIDATION_ROUND1.md`
- `validation_round1/FINAL_AUTHORITY_MAP.tsv`

### Tree authority
- `figures_clean/TREE_CONTEXT_NOTES.md`
- `figures_clean/FIGURE_QC.md`
- `figures_clean/FIGURE_CAPTIONS.md`
- current support language: `IQ-TREE SH-aLRT/UFBoot`

### Endobioticum table / meeting authority
- `morning_review_package/START_HERE.md`
- `morning_review_package/REVIEW_SUMMARY.md`
- `morning_review_package/TABLES/ENDOBIOTICUM_MASTER_TABLE.tsv`
- `morning_review_package/TABLES/ENDOBIOTICUM_REPRESENTATIVES.tsv`

### Primer-review authority
- `primer_design_review/START_HERE.md`
- `primer_design_review/PRIMER_DRAFTS/representative_primer_pairs.tsv`
- `primer_selection_package/START_HERE.md`
- `primer_selection_package/PRIMER_SELECTION_SUMMARY.md`
- `primer_selection_package/TABLES/unique_locus_clusters.tsv`

### Post-refactor classifier delta authority
- `chytrid-chs-atlas-private/output/classifier_validation_20260310/classifier_delta_report.tsv`
- `chytrid-chs-atlas-private/output/classifier_validation_20260310/classifier_delta_summary.md`
- `chytrid-chs-atlas-private/output/classifier_validation_20260310/updated_endobioticum_master_table.tsv`
- `chytrid-chs-atlas-private/output/classifier_validation_20260310/updated_endobioticum_summary.md`
- `chytrid-chs-atlas-private/output/classifier_validation_20260310/representative_status_changes.tsv`

## Fallback Authority

### Compact fallback handoff
- `codex_handoff_complete/`
- use this only as a compact synced fallback package
- it is not the primary authority for trees

### External authoritative atlas source
- `/tmp/chs_atlas_build_hmm_v6_final`
- this remains the raw authoritative atlas source, but it is ephemeral and outside Git

## Historical But Retained

- `morning_review_package/FIGURE_CAPTIONS.md`
  - retained but superseded for current tree authority
- `morning_review_package/QC/FIGURE_QC.md`
  - retained but superseded for current tree authority
- `codex_export_for_new_chat/`
  - older compact export bundle
- `todays_deliverables/`
  - historical earlier review package
- `tonights_primer_ready_deliverables/`
  - historical checkpoint package

## Current Local Confirmations

Confirmed locally:
- endobioticum candidate count = `16`
- Division 3 / class VI absent in endobioticum = `yes`
- representative IDs are internally consistent:
  - `TPX47488.1`
  - `TPX39855.1`
  - `TPX48765.1`
  - `TPX46496.1`
  - `ABK35072.1`
- `TPX41830.1` caution remains visible in current candidate-facing outputs
- current tree consumers are redirected to `figures_clean/` via supersession notes
- the real classifier-validation path is the nested repo path, not repo-root `output/classifier_validation_20260310/`

## Important Current Caveat

The raw atlas CLI is functional, but it still reports atlas-native class names for endobioticum (`IV`, `V/VII-like`).
The current post-refactor supervisor-facing interpretation is therefore **not** the raw atlas summary alone.
It is the combination of:
- raw atlas outputs
- `chytrid-chs-atlas-private/output/classifier_validation_20260310/`
- `morning_review_package/`
- `figures_clean/`
