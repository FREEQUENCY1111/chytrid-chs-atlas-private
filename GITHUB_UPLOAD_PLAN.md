# GitHub Upload Plan

Date: 2026-03-10
Repo root: `/Users/romanjavorek/chytrid_chs`

## Goal

Prepare a GitHub-ready project snapshot that preserves the validated CHS atlas
context, current deliverables, and core code while excluding machine-specific,
ephemeral, duplicate, and oversized bulk files.

## What Should Be Committed

Commit the curated source-of-truth set:

- repo context docs
  - `AGENTS.md`
  - `PROJECT_CONTEXT.md`
  - `CODEX_TASKS.md`
  - `METHODS.md`
  - `EXECUTION_SUMMARY.md`
  - `VALIDATION_NOTES.md`
  - `HMM_ASSET_REQUIREMENTS.md`
  - `RERUN_COMMANDS.md`
  - `CLI_USAGE.md`
  - `CHS_ATLAS.md`
  - species reports such as `SYNCHYTRIUM_ENDOBIOTICUM_CHS_REPORT.md`
- core code and generators
  - `chs`
  - `chs_atlas.py`
  - `comprehensive_chs_pipeline_fixed.py`
  - `comprehensive_chs_analysis_enhanced_viz.R`
  - `integrate_ncbi_metadata.py`
  - `ncbi_protein_ipg_mapper.py`
  - `generate_todays_deliverables.py`
  - `generate_tonights_primer_ready_deliverables.py`
  - `generate_codex_export_for_new_chat.py`
  - `enhance_tree_visualizations.py`
  - `build_cs1_custom_hmm.py`
- compact reproducibility inputs
  - `sequence-5.fasta`
  - `pfam_hmms/`
  - curated `chs_classifier/` code plus `reference/` assets
- curated deliverable and handoff packages
  - `todays_deliverables/`
  - `tonights_primer_ready_deliverables/`
  - `codex_export_for_new_chat/`
  - `codex_handoff_complete/`
- GitHub prep docs
  - `README.md`
  - `.gitignore`
  - `GITHUB_UPLOAD_PLAN.md`
  - `GITHUB_FILE_INVENTORY.tsv`

## What Should Not Be Committed Normally

Exclude these from normal Git history:

- `cdd_database/`
  - 5.2 GB third-party CDD bundle and index files
- `output/`
  - raw RPS-BLAST / CD-search outputs, including 39 MB text/TSV artifacts
- historical/legacy result directories
  - `chs_analysis_output/`
  - `analysis_comprehensive/`
  - `analysis_corrected/`
  - `audit_current_run/`
- generated demo/test output directories
  - `demo_chs_output/`
  - `test_domain_output*/`
  - `test_fixed_output/`
  - `test_hmm_safety/`
  - `test_r_integration/`
  - `chs_classifier/demo_output/`
  - `chs_classifier/output/`
  - `chs_classifier/test_*/`
- root-level legacy rendered outputs, spreadsheets, ad hoc FASTAs, and scratch tables
  - those are intentionally ignored in favor of the curated deliverable packages
- repo-retained supplemental extras inside `tonights_primer_ready_deliverables/`
  - old tip metadata carryovers
  - raw/aligned tree intermediates
  - `cds_targets.fasta`
  - older `*_gene_structure.png` diagrams

## Git LFS Decision

No Git LFS file tracking is required for the curated upload set.

Reason:

- the selected commit set keeps every included file under the 25 MiB browser
  warning threshold
- the oversized files are better excluded entirely or moved to Release assets
  if they must be preserved externally

Because no included file needs LFS, `.gitattributes` is intentionally not
created in this prep step.

## What Should Go To GitHub Releases Instead

Only if you need to preserve raw external bundles or bulky raw search outputs:

- `cdd_database/Cdd_LE.tar.gz`
  - 1.7 GB compressed third-party dependency bundle
- `output/rpsblast_results.txt`
  - 39.6 MB raw archived search output
- `output/cdsearch_raw_results.tsv`
  - 39.4 MB raw archived search output

These do not belong in normal Git history.

## Current Repo-Prep Decisions

- `tonights_primer_ready_deliverables/` was resynchronized from the newer
  authoritative checkpoint package before this upload prep.
- `codex_handoff_complete/` was rebuilt afterward so its docs/manifests now
  point at repo-controlled paths instead of the external app directory.
- local Git metadata was initialized and a dry-run curated `git add` was
  verified against the current ignore rules.
- fallback genome assets remain inside
  `tonights_primer_ready_deliverables/checkpoint3_coordinate_mapping/assets/`
  because current mapping/gene-structure outputs depend on them and each file
  remains below 25 MiB.

## Unresolved File-Size Risks

- none within the curated commit set
- major excluded bulk remains:
  - `cdd_database/` at about 5.2 GB
  - `output/` at about 102 MB

## Recommended Repo Structure

- root docs and code
- `pfam_hmms/`
- `chs_classifier/`
- `todays_deliverables/`
- `tonights_primer_ready_deliverables/`
- `codex_export_for_new_chat/`
- `codex_handoff_complete/`

Treat the rest of the root-level legacy outputs as historical local working
artifacts unless explicitly reviewed and promoted.

## Exact Next Commands

Run these manually after reviewing the inventory:

```bash
cd /Users/romanjavorek/chytrid_chs

git add README.md .gitignore GITHUB_UPLOAD_PLAN.md GITHUB_FILE_INVENTORY.tsv

git add AGENTS.md PROJECT_CONTEXT.md CODEX_TASKS.md METHODS.md EXECUTION_SUMMARY.md
git add VALIDATION_NOTES.md HMM_ASSET_REQUIREMENTS.md RERUN_COMMANDS.md CLI_USAGE.md CHS_ATLAS.md
git add SYNCHYTRIUM_ENDOBIOTICUM_CHS_REPORT.md BATRACHOCHYTRIUM_DENDROBATIDIS_CHS_REPORT.md CHYTRIOMYCES_HYALINUS_CHS_REPORT.md

git add chs chs_atlas.py comprehensive_chs_pipeline_fixed.py comprehensive_chs_analysis_enhanced_viz.R
git add integrate_ncbi_metadata.py ncbi_protein_ipg_mapper.py
git add generate_todays_deliverables.py generate_tonights_primer_ready_deliverables.py generate_codex_export_for_new_chat.py
git add enhance_tree_visualizations.py build_cs1_custom_hmm.py

git add sequence-5.fasta pfam_hmms
git add chs_classifier/README.md chs_classifier/classify.py chs_classifier/plot_placement.R chs_classifier/requirements.txt chs_classifier/reference
git add todays_deliverables tonights_primer_ready_deliverables codex_export_for_new_chat codex_handoff_complete

git status --short
git commit -m "Prepare CHS atlas repo for GitHub upload"
```

Do not run `git add .` until you have confirmed the ignore rules and inventory
match your intent.
