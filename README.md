# Chytrid CHS Atlas and Deliverables

This repository contains the local working CHS codebase, validated review
packages, and curated handoff materials for the chytrid chitin synthase atlas.

This is not a dump of every generated artifact. The current repository state is
layered, and the authoritative files are split by subsystem.

## Current Authority Map

Active current authority:

- `validation_round1/`
  - local consistency audit and final authority map
- `figures_clean/`
  - current tree figures, tree interpretation, and tree QC authority
- `morning_review_package/`
  - current endobioticum tables, representatives, alignments, and meeting-ready
    interpretation
- `primer_design_review/`
  - current representative-gene RT-qPCR planning layer
- `primer_selection_package/`
  - current locus/cluster uniqueness and conventional-PCR planning layer
- `chytrid-chs-atlas-private/output/classifier_validation_20260310/`
  - current post-refactor classifier delta authority inside the nested repo

Fallback only:

- `codex_handoff_complete/`
  - compact synced fallback handoff package

Historical but retained:

- `morning_review_package/FIGURE_CAPTIONS.md`
- `morning_review_package/QC/FIGURE_QC.md`
- `codex_export_for_new_chat/`
- `todays_deliverables/`
- `tonights_primer_ready_deliverables/`

## Current Validated CHS State

- atlas candidates: `1344`
- `Synchytrium endobioticum` CHS candidates: `16`
- representatives: `TPX47488.1`, `TPX39855.1`, `TPX48765.1`, `TPX46496.1`,
  `ABK35072.1`
- current endobioticum interpretation:
  - canonical `I/II/III`
  - `INTERNAL_PROVISIONAL:IV-like`
  - conservative `V/VII`
  - `INTERNAL_PROVISIONAL:V/VII-like`
  - Division 3 absent in endobioticum
- `TPX41830.1` remains a required caution case in current candidate-facing
  outputs

Current tree-support language:

- `figures_clean/` is IQ-TREE based and should be described as `SH-aLRT/UFBoot`
- older FastTree outputs, when referenced historically, should be described as
  `SH-like local support values`
- do not casually call support values generic bootstrap

## Start Here

For a human reviewer:

1. Open [CURRENT_LOCAL_AUDIT.md](/Users/romanjavorek/chytrid_chs/CURRENT_LOCAL_AUDIT.md).
2. Open [figures_clean/TREE_CONTEXT_NOTES.md](/Users/romanjavorek/chytrid_chs/figures_clean/TREE_CONTEXT_NOTES.md).
3. Open [morning_review_package/START_HERE.md](/Users/romanjavorek/chytrid_chs/morning_review_package/START_HERE.md).
4. Review [morning_review_package/TABLES/ENDOBIOTICUM_MASTER_TABLE.tsv](/Users/romanjavorek/chytrid_chs/morning_review_package/TABLES/ENDOBIOTICUM_MASTER_TABLE.tsv).

For a new Codex session:

1. Read [AGENTS.md](/Users/romanjavorek/chytrid_chs/AGENTS.md).
2. Read [CURRENT_LOCAL_AUDIT.md](/Users/romanjavorek/chytrid_chs/CURRENT_LOCAL_AUDIT.md) and [AUTHORITY_MAP_REFRESH.md](/Users/romanjavorek/chytrid_chs/AUTHORITY_MAP_REFRESH.md).
3. Use [codex_handoff_complete/START_HERE.md](/Users/romanjavorek/chytrid_chs/codex_handoff_complete/START_HERE.md) only as the compact fallback handoff.

## Repository Notes

- The parent repo and `chytrid-chs-atlas-private/` are separate Git histories.
  Do not parent-commit the nested repo blindly.
- The raw atlas CLI remains useful for smoke tests, but the current
  supervisor-facing truth is the post-refactor layered authority above, not the
  raw atlas summary alone.
