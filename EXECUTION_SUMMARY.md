# Execution Summary

Date: 2026-03-09
Repo root: `/Users/romanjavorek/chytrid_chs`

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
