# Execution Summary

Date: 2026-03-09
Repo root: `/Users/romanjavorek/chytrid_chs`

## 2026-03-10 Tree Support Pass

Tree-specific work added in this pass:

- `/Users/romanjavorek/chytrid_chs/scripts/rebuild_iqtree_chs_trees.sh`
- `/Users/romanjavorek/chytrid_chs/scripts/prepare_iqtree_start_tree.R`
- `/Users/romanjavorek/chytrid_chs/scripts/render_iqtree_chs_trees.R`

Validated environment additions:

- `iqtree`: 3.0.1 via `/opt/anaconda3/envs/bioinfo/bin/iqtree`
- `R packages`: `ggtree`, `treeio`, `ape`, `ggplot2`, `phangorn`

Current status of the support-generation pass:

- `endobioticum_only_iqtree`: completed with IQ-TREE SH-aLRT and UFBoot support
- `division3_iqtree`: completed with IQ-TREE SH-aLRT and UFBoot support
- `division1_iqtree`: completed with IQ-TREE SH-aLRT and UFBoot support
- `division2_iqtree`: completed with IQ-TREE SH-aLRT and UFBoot support

Important constraint discovered during this pass:

- IQ-TREE UFBoot does not support `--tree-fix`, so broad-partition support could not be accelerated by a fixed-topology support-only run.
- `ggtree` emits non-blocking warnings about deprecated internal line-size usage and ignored `label.size` parameters, but the final PDF and PNG outputs were written successfully.

Validated support-render outputs from the completed pass:

- `/Users/romanjavorek/chytrid_chs/trees_qc/division1_iqtree.iqtree`
- `/Users/romanjavorek/chytrid_chs/trees_qc/division2_iqtree.iqtree`
- `/Users/romanjavorek/chytrid_chs/trees_qc/division3_iqtree.iqtree`
- `/Users/romanjavorek/chytrid_chs/trees_qc/endobioticum_only_iqtree.iqtree`
- `/Users/romanjavorek/chytrid_chs/trees_qc/long_branch_audit.tsv`
- `/Users/romanjavorek/chytrid_chs/trees_qc/long_branch_decisions.tsv`
- `/Users/romanjavorek/chytrid_chs/figures_clean/*.pdf`
- `/Users/romanjavorek/chytrid_chs/figures_clean/*.png`

## Environment and Toolchain

Validated in the current environment:

- `python`: 3.12.7 at `/opt/anaconda3/bin/python`
- `pandas`: 2.2.2
- `BioPython`: 1.86
- `hmmsearch`: HMMER 3.4 via `hmmer_bin/hmmsearch`
- `hmmscan`: HMMER 3.4 via `hmmer_bin/hmmscan`
- `hmmfetch`: Easel 0.49 via `hmmer_bin/hmmfetch`
- `hmmbuild`: HMMER 3.4 from the local conda package cache
- `mafft`: v7.526 from the local conda package cache
- `FastTree`: 2.2.0 Double precision from the local conda package cache
- `Rscript`: 4.5.2

Active atlas backend: `cli_hmmer`

The repository is not currently a Git checkout, so `git_commit` remains
recorded as unavailable rather than inferred.

## Atlas States

### Historical fallback state

The conservative pre-HMM atlas at `/tmp/chs_atlas_build_v3` remains a valid
candidate-retention fallback only:

- candidates: `1277`
- classes: all `Unclassified`

### Historical validated 5-domain state

The earlier provenance-rich 5-domain atlas at `/tmp/chs_atlas_build_hmm_v5`
remains historically valid but is now superseded:

- run id: `run_20260309T131300Z_3279eec2`
- candidates: `1344`
- `I/II/III`: `493`
- `IV`: `340`
- `V/VII`: `262`
- `V/VII-like`: `48`
- `Unclassified`: `201`

### Current validated 6-domain local/custom state

The current validated atlas output is `/tmp/chs_atlas_build_hmm_v6_final`:

- run id: `run_20260309T150144Z_5c0319db`
- pipeline version: `0.5.0`
- backend: `cli_hmmer`
- threshold mode: `evalue<=1e-05`
- candidates: `1344`

Class distribution:

- `I/II/III`: `493`
- `IV`: `340`
- `V/VII`: `262`
- `VI`: `158`
- `V/VII-like`: `48`
- `Unclassified`: `43`

Class-call confidence distribution:

- `supported`: `1301`
- `withheld`: `43`

Coverage impact relative to v5:

- `CS1` moved from `NOT_ASSAYED` to a 6-domain `LOCAL_CUSTOM` assay
- `Unclassified` dropped from `201` to `43`
- `VI` increased from `0` to `158`
- `I/II/III` moved from provisional compatibility labels to supported local-custom calls

Remaining unresolved architectures in v6:

- `Cyt-b5 + CS2 + DEK`: `42`
- `CS2 + DEK`: `1`

## CS1 / PF01644 Completion

`PF01644` was not sourced as an official Pfam model. Instead, a reproducible
local custom CS1 model was built and documented:

- canonical asset: `/Users/romanjavorek/chytrid_chs/pfam_hmms/pfam01644.hmm`
- seed metadata: `/Users/romanjavorek/chytrid_chs/pfam_hmms/pfam01644_seed_metadata.tsv`
- alignment: `/Users/romanjavorek/chytrid_chs/pfam_hmms/pfam01644_seed_aligned.fasta`
- validation summary: `/Users/romanjavorek/chytrid_chs/pfam_hmms/pfam01644_validation_summary.tsv`
- build manifest: `/Users/romanjavorek/chytrid_chs/pfam_hmms/pfam01644_build_manifest.json`

Construction basis:

- positive seed source: `chs_classifier/reference/div1_ref_sequences.fasta`
- archived coordinate source: `output/rpsblast_results.txt` `pfam01644` hits
- seed count: `65`

Conservative validation summary:

- Division 1 references hit: `65 / 65`
- Division 2 references hit: `0 / 63`
- Division 3 references hit: `2 / 66`

The CS1 model must therefore be described as `LOCAL_CUSTOM`, not as official
Pfam.

## New User-Facing Outputs

The atlas now supports:

- `chs query --species ... --summary`
- `chs query --species ... --specialised myosin --summary`
- `chs query --species ... --fields sequence_id,chs_class,division,...`
- `chs query --clade Chytridiomycota --summary`
- `chs list --species ...`
- `chs special --species ...`

## 2026-03-10 Morning Review Package

The post-refactor morning supervisor package was generated without rerunning the
broad atlas build or rebuilding tree topologies.

Primary package:

- `/Users/romanjavorek/chytrid_chs/morning_review_package`

Primary inputs used in order:

- `/Users/romanjavorek/chytrid_chs/codex_handoff_complete`
- `/Users/romanjavorek/chytrid_chs/codex_export_for_new_chat`
- `/Users/romanjavorek/chytrid_chs/chytrid-chs-atlas-private/output/classifier_validation_20260310`
- `/tmp/chs_atlas_build_hmm_v6_final`
- `/Users/romanjavorek/chytrid_chs/tonights_primer_ready_deliverables`

Validated morning-package outcomes:

- endobioticum candidates retained: `16`
- canonical classes: `I/II/III=5`, `V/VII=2`
- internal provisional labels: `IV-like=7`, `V/VII-like=2`
- Division 3 endobioticum tips: `0`
- selected endobioticum representatives: `TPX47488.1`, `TPX39855.1`,
  `TPX48765.1`, `TPX46496.1`
- external Division 3 comparator: `ABK35072.1`

Important caution carried forward:

- `TPX41830.1` remains a fallback-mapping caution because the translated CDS
  extracted from the local genome assets differs from the authoritative atlas
  protein.

No primer design work was performed in this pass.

## 2026-03-10 Tree Refinement Pass

The morning review package tree figures were refined without rebuilding the
atlas or rerunning broad phylogeny inference.

Refinement command:

- `/opt/anaconda3/bin/python /Users/romanjavorek/chytrid_chs/refine_morning_review_trees.py`

Validated outputs updated in:

- `/Users/romanjavorek/chytrid_chs/morning_review_package/FIGURES`
- `/Users/romanjavorek/chytrid_chs/morning_review_package/TABLES/long_branch_audit.tsv`
- `/Users/romanjavorek/chytrid_chs/morning_review_package/TABLES/long_branch_decisions.tsv`
- `/Users/romanjavorek/chytrid_chs/morning_review_package/TREE_CONTEXT_NOTES.md`

Support policy in this pass:

- no local `iqtree` or `iqtree2` binary was available
- authoritative FastTree topologies were retained
- displayed node labels are FastTree `SH-like local support values`

Presentation-only pruning was applied only to extreme non-representative
terminal outliers that strongly compressed the x-axis:

- Division 2: `KAI9333754.1`, `KAI8849537.1`, `KAJ1554255.1`
- Division 3: `KAJ3082009.1`, `RKP02583.1`, `KAJ3028881.1`

No endobioticum tips were removed. `ABK35072.1` was explicitly audited and
retained as the external Division 3 comparator.

## 2026-03-10 RT-qPCR Planning Package

The repository now includes a conservative CHS RT-qPCR planning package built
from the post-refactor morning review state without rebuilding the atlas.

Primary output:

- `/Users/romanjavorek/chytrid_chs/primer_design_review`

Generation command:

- `/opt/anaconda3/bin/python /Users/romanjavorek/chytrid_chs/generate_primer_design_review.py`

Validated high-level outcomes:

- representative targets planned: `4`
- representative targets with candidate windows: `4 / 4`
- representative targets with best + backup draft primer pairs: `4 / 4`
- readiness statuses: all `PROVISIONAL_REQUIRES_MANUAL_CHECK`
- justified shared class/state-marker assays: `0`

Main biological interpretation:

- representative-gene assays remain the primary safe layer
- no shared `I/II/III`, `IV-like`, `V/VII`, or `V/VII-like` assay cleared the
  current within-endobioticum alignment bar
- every representative draft pair still shares exact binding sites with the
  paired ortholog from the alternate local endobioticum assembly, so these
  should currently be treated as representative-locus or ortholog-pair assays

Reference-gene planning was added as candidate-family guidance only; no
normalization gene was claimed as validated.
- `chs where --species ...`
- `chs tree --division ... --highlight-species ...`
- `chs report --species ...`
- `chs phylogeny --out ...`

Additional validated behavior in this pass:

- species-name resolution is case-insensitive
- unresolved species names return close-match suggestions instead of silently failing
- `chs` now launches the richer local `python` runtime first, which keeps
  researcher-facing tree rendering on the same dependency stack as the
  validated atlas and tests
- tree rendering uses atlas-derived tip metadata for species highlighting and
  explicitly annotates when a requested species is absent from a partition

Validated absent-species example:

- `Synchytrium endobioticum` has `0` tips in the atlas-derived Division 3 /
  `vi_cs2` tree
- `chs tree --division 3 --highlight-species "Synchytrium endobioticum" ...`
  now renders the tree and writes the note:
  `Synchytrium endobioticum is absent from this partition; tree rendered without highlight.`

Flagship reports written in this pass:

- `/Users/romanjavorek/chytrid_chs/SYNCHYTRIUM_ENDOBIOTICUM_CHS_REPORT.md`
- `/Users/romanjavorek/chytrid_chs/BATRACHOCHYTRIUM_DENDROBATIDIS_CHS_REPORT.md`
- `/Users/romanjavorek/chytrid_chs/CHYTRIOMYCES_HYALINUS_CHS_REPORT.md`

## Atlas-Derived Phylogeny

Atlas-derived CS2-region phylogeny outputs were regenerated from the corrected
v6 atlas:

- output root:
  `/tmp/chs_atlas_build_hmm_v6_final/atlas_phylogeny_run_20260309T150144Z_5c0319db`
- per-class raw CS2 FASTA partitions: `raw_cs2_regions/`
- per-class MAFFT alignments: `aligned_cs2_regions/`
- per-class FastTree Newick files: `trees/`
- per-class tip metadata tables: `tip_metadata/`
- manifest: `phylogeny_manifest.tsv`
- run metadata: `phylogeny_metadata.json`

FastTree support values in these outputs must be described as
`SH-like local support values`.

## Synchytrium endobioticum

Validated from `/tmp/chs_atlas_build_hmm_v6_final`:

- CHS candidates: `16`
- `I/II/III`: `5`
- `IV`: `7`
- `V/VII`: `2`
- `V/VII-like`: `2`
- `VI`: `0`
- `Unclassified`: `0`
- `motor_linked_candidate = 1`: `4`
- `cytb5_positive = 1`: `11`
- `dek_positive = 1`: `2`
- `unresolved_but_specialized = 1`: `0`

Linked export files:

- `/tmp/chs_atlas_build_hmm_v6_final/species_exports/synchytrium_endobioticum_all_candidates.fasta`
- `/tmp/chs_atlas_build_hmm_v6_final/species_exports/synchytrium_endobioticum_motor_linked.fasta`

## Confidence Boundaries

Validated now:

- a provenance-rich 6-domain local/custom HMM-backed atlas rerun on `sequence-5.fasta`
- explicit `LOCAL_CUSTOM` tracking for CS1/PF01644 in `run_metadata.json`,
  `atlas.sqlite`, and TSV exports
- summary query, specialised query, export, report, map, and phylogeny commands
  against the corrected v6 atlas
- atlas-derived MAFFT alignments and FastTree trees from v6 CS2 partitions

Still provisional:

- any claim that the current state is a full official Pfam-complete validation
- biological interpretation of the remaining `Cyt-b5 + CS2 + DEK` and `CS2 + DEK`
  unresolved architectures
- any pre-existing repo tree or figure not tied explicitly to the v6 atlas

Still pending:

- official Pfam extraction of `PF01644` if a local `Pfam-A.hmm` becomes available
- regenerated styled figures on top of the new tree inputs, if publication
  graphics beyond the current tree/input artifacts are required
- NCBI Datasets-backed build mode

## Today's Deliverables

A supervisor-review deliverable package was generated from the single
authoritative v6 atlas only:

- output root:
  `/Users/romanjavorek/chytrid_chs/todays_deliverables`
- generator:
  `/Users/romanjavorek/chytrid_chs/generate_todays_deliverables.py`

This package includes:

- three division CS2 tree deliverables
  - Division 1 from `i_ii_iii_cs2`
  - Division 2 combined from authoritative partitions `iv_cs2`,
    `v_vii_cs2`, and `v_vii_like_cs2`
  - Division 3 from `vi_cs2`
- Synchytrium-highlighted versions for all three
- an endobioticum-only CS2 tree with division/class color coding
- an endobioticum candidate table
- an endobioticum nucleotide target table
- a file manifest and supervisor summary

Current nucleotide-export boundary for this package:

- local coordinate mappings were available from `chs_protein_coordinates.tsv`
- local nucleotide/CDS sequences were not available
- therefore `endobioticum_nucleotide_targets.fasta` was intentionally left
  ungenerated and marked as blocked in the manifest rather than fabricated

## Tree Visualization Enhancement

Publication-ready supervisor views were generated from the existing
`todays_deliverables` Newick trees and tip metadata:

- enhancer:
  `/Users/romanjavorek/chytrid_chs/enhance_tree_visualizations.py`
- enhanced output root:
  `/Users/romanjavorek/chytrid_chs/todays_deliverables/trees/enhanced`
- enhancement manifest:
  `/Users/romanjavorek/chytrid_chs/todays_deliverables/manifests/tree_enhancement_manifest.tsv`
- enhancement summary:
  `/Users/romanjavorek/chytrid_chs/todays_deliverables/summaries/TREE_ENHANCEMENT_SUMMARY.md`

Validated outputs in this pass:

- SVG and PDF vector exports for all three division-level presentations
- SVG and PDF detail views focused on `Synchytrium endobioticum`
- SVG and PDF enhanced presentation views for the endobioticum-only tree
- statistics side panels and class-aware highlight boxes for target-species tips
- explicit absence rendering for Division 3 / `vi_cs2`

Validated target-species tip counts in the enhanced views:

- Division 1 / `i_ii_iii_cs2`: `5`
- Division 2 combined: `11`
- Division 3 / `vi_cs2`: `0`
- endobioticum-only tree: `16`

Display-language constraint preserved:

- FastTree support is described as `SH-like local support values`
- midpoint rooting is described as display-only where used

## Coordinate QC Fixes

A follow-up QC artifact set was generated to document the blocked nucleotide
retrieval state without inventing biological sequence:

- generator:
  `/Users/romanjavorek/chytrid_chs/generate_qc_fixes.py`
- output root:
  `/Users/romanjavorek/chytrid_chs/qc_fixes`

Validated from the authoritative endobioticum tables:

- total candidates: `16`
- candidates with at least one local coordinate mapping: `11`
- candidates with no coordinate mapping: `5`
- mapped coordinate rows retained: `16`
- confirmed coordinate span range: `3163` to `6832` nt

Outputs written:

- `coordinate_coverage_plot.png`
- `mock_sequences_for_testing.fasta`
- `gap_analysis_report.md`
- `alternative_primer_strategy.md`
- `error_remediation_summary.md`
- `validation_checklist.tsv`

Important evidence boundary:

- the coordinate plot and reports describe real local coordinate coverage
- the mock FASTA contains synthetic coordinate-length placeholders for pipeline
  testing only
- no biological nucleotide sequence was reconstructed or inferred
- actual MEGA-ready nucleotide alignment and real primer design remain blocked
  until the underlying nucleotide accessions are retrieved

## Tonight's Primer-Ready Checkpoint Package

A full checkpoint package was generated from the single authoritative atlas
state:

- output root:
  `/Users/romanjavorek/chytrid_chs/tonights_primer_ready_deliverables`
- generator:
  `/Users/romanjavorek/chytrid_chs/generate_tonights_primer_ready_deliverables.py`
- authoritative atlas:
  `/tmp/chs_atlas_build_hmm_v6_final`

Validated tonight:

- `Synchytrium endobioticum` candidate count: `16`
- class distribution: `I/II/III=5`, `IV=7`, `V/VII=2`, `V/VII-like=2`, `VI=0`
- motor-linked candidates: `4`
- downloaded official NCBI assembly assets:
  - `GCA_006535955.1_ASM653595v1_genomic.fna.gz`
  - `GCA_006535955.1_ASM653595v1_genomic.gff.gz`
  - `GCA_006536045.1_ASM653604v1_genomic.fna.gz`
  - `GCA_006536045.1_ASM653604v1_genomic.gff.gz`
- annotation-backed candidate mappings recovered: `16 / 16`
- exact CDS translations matching atlas proteins: `15`
- near-exact N-terminal start variants: `1`
- annotation-backed gene structures: `16`
- conservative primer-safe regions retained: `110`

Checkpoint outcomes:

- Checkpoint 1 `PASS`: three division-level CS2 trees rendered as 300 DPI PNG and vector PDF
- Checkpoint 2 `PASS`: complete target-species profile and motor-linked subset written
- Checkpoint 3 `PASS`: candidate-to-genome mappings, genomic targets, and CDS targets rebuilt from downloaded official NCBI FASTA/GFF assets
- Checkpoint 4 `PASS`: annotation-backed exon/intron structures and per-candidate gene structure diagrams written for all `16` candidates
- Checkpoint 5 `PARTIAL`: `16` sequence-backed primer pairs designed, with `1` passing the strict source-assembly exact-match uniqueness rule and `15` downgraded to provisional because of cross-assembly exact hits

Primer-readiness boundary preserved:

- order-ready primer pairs: `1`
- provisional/blocked primer candidate rows: `15`
- designed primer pairs recorded in `primer_table.tsv`: `16`
- specificity validation was run as an exact-match genome scan across the two downloaded Synchytrium assemblies
- `primer3` and BLAST-style mismatch-tolerant specificity engines were not available locally, so order-ready status remains bounded by the exact-match rule set used tonight

## New-Chat Export Package

A compact handoff package was written to reduce context-window sprawl for a
fresh chat without mixing in stale legacy outputs:

- package root:
  `/Users/romanjavorek/chytrid_chs/codex_export_for_new_chat`
- generator:
  `/Users/romanjavorek/chytrid_chs/generate_codex_export_for_new_chat.py`

This package includes:

- `START_HERE.md`
- `CLAUDE_PASTE_READY.md`
- `CURRENT_STATE.md`
- authoritative input and file manifests
- three division highlight figures for `Synchytrium endobioticum`
- an endobioticum-only tree figure
- authoritative endobioticum master and display tables
- prompt stubs for starting and validating a new chat

Current validated export facts:

- target-species candidates: `16`
- class distribution: `I/II/III=5`, `IV=7`, `V/VII=2`, `V/VII-like=2`, `VI=0`
- Division 3 / `vi_cs2` endobioticum tips: `0`
- current tables are built from the authoritative v6 atlas plus the current
  checkpoint 2–4 outputs

Important scope boundary:

- the export package intentionally de-emphasizes primer design
- it is intended as a compact authoritative context replacement for new chats
  focused on tree/table state rather than downstream wet-lab planning

## 2026-03-10 Conventional PCR Primer-Selection Package

This pass reused the finished morning review package, the post-refactor
classifier state, and the previously validated fallback genome mappings to
build a broader conventional-PCR planning package for the full
`Synchytrium endobioticum` CHS set.

```bash
/opt/anaconda3/bin/python /Users/romanjavorek/chytrid_chs/generate_primer_selection_package.py
```

Outputs:

- `/Users/romanjavorek/chytrid_chs/primer_selection_package/START_HERE.md`
- `/Users/romanjavorek/chytrid_chs/primer_selection_package/PRIMER_SELECTION_SUMMARY.md`
- `/Users/romanjavorek/chytrid_chs/primer_selection_package/UNIQUE_LOCUS_STRATEGY.md`
- `/Users/romanjavorek/chytrid_chs/primer_selection_package/TABLES/*.tsv`
- `/Users/romanjavorek/chytrid_chs/primer_selection_package/SEQUENCES/*.fasta`
- `/Users/romanjavorek/chytrid_chs/primer_selection_package/ALIGNMENTS/*`
- `/Users/romanjavorek/chytrid_chs/primer_selection_package/PRIMERS/*`
- `/Users/romanjavorek/chytrid_chs/primer_selection_package/QC/*`
- `/Users/romanjavorek/chytrid_chs/primer_selection_package/MANIFESTS/*`

Validated headline state from this package:

- endobioticum CHS loci assessed: `16`
- primer-planning units: `9`
- `UNIQUE_LOCUS`: `1` (`TPX47919.1`)
- `ORTHOLOG_PAIR_LIKE`: `7`
- `LOW_CONFIDENCE_FOR_UNIQUE_ASSAY`: `1` (`TPX41830.1`)
- candidate primer rows written: `41`
- `CANDIDATE_FOR_MANUAL_REVIEW`: `1`
- `PROVISIONAL_CLUSTER_LEVEL_TARGET`: `35`
- `PROVISIONAL_MULTI_REGION_HITS`: `4`
- `BLOCKED_LOW_CONFIDENCE_SUBSTRATE`: `1`

Scope boundary preserved:

- no tree rerendering or atlas rebuild was performed
- no broad external NCBI mining was performed
- no final qPCR or dsRNA design claim is made
- potato off-target screening remained blocked because no local potato genome
  FASTA was found in the searched workspace paths

## 2026-03-10 Validation Round 1

This pass ran a local-only consistency audit across the current authoritative
review packages without rerunning trees, classifier logic, or primer
generation.

```bash
python3 /Users/romanjavorek/chytrid_chs/scripts/validate_round1.py
```

Outputs:

- `/Users/romanjavorek/chytrid_chs/validation_round1/VALIDATION_ROUND1.md`
- `/Users/romanjavorek/chytrid_chs/validation_round1/ROUND1_DISCREPANCIES.tsv`
- `/Users/romanjavorek/chytrid_chs/validation_round1/ROUND1_FIXED_FILES.md`
- `/Users/romanjavorek/chytrid_chs/validation_round1/FINAL_AUTHORITY_MAP.tsv`

Validated Round 1 outcomes:

- endobioticum candidate count remains `16` across the current master tables
  and current CDS packages
- Division 3 remains explicitly `0` endobioticum tips in the current tree
  authority
- current representatives remain `TPX47488.1`, `TPX39855.1`, `TPX48765.1`,
  `TPX46496.1`, and `ABK35072.1`
- compact handoff tables were resynced to the post-refactor morning schema
- compact handoff docs now redirect tree consumers to `figures_clean/` as the
  current tree authority
