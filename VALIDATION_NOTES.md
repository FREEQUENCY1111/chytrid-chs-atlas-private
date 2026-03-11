# Validation Notes

Date: 2026-03-09

## 2026-03-10 IQ-TREE Support Validation

Additional tree-toolchain validation completed in this pass:

- `iqtree` 3.0.1 is available locally in the `bioinfo` conda environment
- `ggtree`, `treeio`, `ape`, `ggplot2`, and `phangorn` load successfully in local R
- IQ-TREE `treefile` node labels for the completed endobioticum-only tree parse cleanly as `SH-aLRT/UFBoot`
- Standard PDF output works in local R; `cairo_pdf` is not available in this installation

Validated completed reruns:

- `/Users/romanjavorek/chytrid_chs/trees_qc/endobioticum_only_iqtree.iqtree`
- `/Users/romanjavorek/chytrid_chs/trees_qc/division3_iqtree.iqtree`
- `/Users/romanjavorek/chytrid_chs/trees_qc/division1_iqtree.iqtree`
- `/Users/romanjavorek/chytrid_chs/trees_qc/division2_iqtree.iqtree`

Validated figure-generation outputs from the completed support pass:

- `/Users/romanjavorek/chytrid_chs/figures_clean/division1_full_qc.pdf`
- `/Users/romanjavorek/chytrid_chs/figures_clean/division1_presentation.pdf`
- `/Users/romanjavorek/chytrid_chs/figures_clean/division2_full_qc.pdf`
- `/Users/romanjavorek/chytrid_chs/figures_clean/division2_presentation.pdf`
- `/Users/romanjavorek/chytrid_chs/figures_clean/division3_full_qc.pdf`
- `/Users/romanjavorek/chytrid_chs/figures_clean/division3_presentation.pdf`
- `/Users/romanjavorek/chytrid_chs/figures_clean/endobioticum_only_full_qc.pdf`
- `/Users/romanjavorek/chytrid_chs/figures_clean/endobioticum_only_presentation.pdf`
- `/Users/romanjavorek/chytrid_chs/trees_qc/long_branch_audit.tsv`
- `/Users/romanjavorek/chytrid_chs/trees_qc/long_branch_decisions.tsv`

Known limitation from IQ-TREE behavior:

- UFBoot cannot be combined with a fixed-topology `--tree-fix` run, so fixed-topology support acceleration is not available for the broad partitions.
- `ggtree` still emits non-blocking warnings about deprecated internal `size` handling and ignored `label.size` parameters, but the final figure files were written successfully.

## Current Validated Atlas State

The current validated atlas output is `/tmp/chs_atlas_build_hmm_v6_final`:

- run id: `run_20260309T150144Z_5c0319db`
- HMM mode: `cli_hmmer`
- threshold mode: `evalue<=1e-05`
- candidates stored: `1344`

Validated class distribution:

- `I/II/III`: `493`
- `IV`: `340`
- `V/VII`: `262`
- `VI`: `158`
- `V/VII-like`: `48`
- `Unclassified`: `43`

Validated class-call confidence distribution:

- `supported`: `1301`
- `withheld`: `43`

Validated CS1 model-source distribution:

- `CS1`: `LOCAL_CUSTOM` for all candidate rows
- `CS1N`, `CS2`, `Cyt-b5`, `MMD`, `DEK`: active repo-local local/chytrid profiles

## Custom CS1 Model Validation

The new `PF01644` assay is validated only as a local custom model.

Source files:

- positive references: `/Users/romanjavorek/chytrid_chs/chs_classifier/reference/div1_ref_sequences.fasta`
- archived hit coordinates: `/Users/romanjavorek/chytrid_chs/output/rpsblast_results.txt`
- built model: `/Users/romanjavorek/chytrid_chs/pfam_hmms/pfam01644.hmm`

Validated seed statistics:

- seed count: `65`
- Division 1 hits: `65 / 65`
- Division 2 hits: `0 / 63`
- Division 3 hits: `2 / 66`

The exact validation table is:

- `/Users/romanjavorek/chytrid_chs/pfam_hmms/pfam01644_validation_summary.tsv`

## Unit-Level Checks

Passed:

- `test_class_iv_requires_assayed_absence`
- `test_motif_scanning_coordinates`
- `test_candidate_basis_uses_motif_screen_when_cs2_not_assayed`
- `test_motor_linked_state_withholds_when_dek_not_assayed`
- `test_specialized_flags_capture_class_iv_like_unresolved_cases`
- `test_i_ii_iii_calls_are_marked_provisional_when_cs1_not_assayed`
- `test_i_ii_iii_calls_remain_provisional_when_cs1n_is_present_but_cs1_is_absent`
- `test_target_interest_penalizes_unresolved_candidates`
- `test_legacy_model_source_keeps_not_assayed_distinct_from_missing`
- `test_species_summary_surfaces_local_custom_cs1_note`

These cover the key conservative boundaries:

- `ABSENT` vs `NOT_ASSAYED`
- Class IV withholding unless motor-linked domains are assayed absent
- motif-coordinate scanning
- CS1-specific confidence notes
- target-interest scoring
- local-custom provenance surfacing in user output

## CLI Checks

Verified against the final v6 atlas:

- `chs --help`
- `chs build --help`
- `chs query --help`
- `chs report --help`
- `chs phylogeny --help`
- `chs query --species "Synchytrium endobioticum" --summary --out /tmp/chs_atlas_build_hmm_v6_final`
- `chs query --species "Synchytrium endobioticum" --specialised myosin --summary --out /tmp/chs_atlas_build_hmm_v6_final`
- `chs export --species "Synchytrium endobioticum" --fasta --filter 'motor_linked_candidate=1' --out /tmp/chs_atlas_build_hmm_v6_final`
- `chs map --clade Chytridiomycota --summary --out /tmp/chs_atlas_build_hmm_v6_final`

## End-to-End Outputs

Validated atlas outputs in `/tmp/chs_atlas_build_hmm_v6_final`:

- `atlas.sqlite`
- `run_metadata.json`
- `chs_candidates.tsv`
- `domain_hits.tsv`
- `motif_hits.tsv`
- `species_summary.tsv`
- `specialized_candidates.tsv`
- `fasta_partitions/by_class/*.fasta`
- `fasta_partitions/by_flag/*.fasta`

Validated atlas-derived phylogeny outputs in
`/tmp/chs_atlas_build_hmm_v6_final/atlas_phylogeny_run_20260309T150144Z_5c0319db`:

- `raw_cs2_regions/*.fasta`
- `aligned_cs2_regions/*.aligned.fasta`
- `trees/*.fasttree.nwk`
- `tip_metadata/*.tip_metadata.tsv`
- `phylogeny_manifest.tsv`
- `phylogeny_metadata.json`

## Flagship Species Checks

Validated from the final v6 atlas:

- `Synchytrium endobioticum`: `16` candidates, `4` motor-linked, `0` unresolved

## 2026-03-10 Morning Review Validation

Validated against the post-refactor rerun outputs in
`/Users/romanjavorek/chytrid_chs/chytrid-chs-atlas-private/output/classifier_validation_20260310`
and the morning review package in
`/Users/romanjavorek/chytrid_chs/morning_review_package`:

- `ENDOBIOTICUM_MASTER_TABLE.tsv`: `16` rows
- `ENDOBIOTICUM_DISPLAY_TABLE.tsv`: `16` rows
- `ENDOBIOTICUM_REPRESENTATIVES.tsv`: `5` rows
- `CLASSIFIER_DELTA_FOR_ENDOBIOTICUM.tsv`: `16` rows

Post-refactor endobioticum interpretation:

- canonical `I/II/III`: `5`
- canonical `V/VII`: `2`
- internal provisional `IV-like`: `7`
- internal provisional `V/VII-like`: `2`
- canonical `VI`: `0`
- confidence distribution: `supported=2`, `provisional=14`

Figure and topology checks:

- reused authoritative atlas topologies for Division 1 and Division 3
- reused the existing authoritative combined Division 2 display topology
- retained the current endobioticum-only subset tree without rebuilding topology
- Division 3 figure explicitly states that `Synchytrium endobioticum` has `0`
  tips

Alignment checks:

- endobioticum full-length CDS alignment written
- class/state-specific CDS alignments written for `I/II/III`, `IV-like`,
  `V/VII`, and `V/VII-like`
- representative-context CDS alignments written for the four endobioticum
  representatives plus the external VI comparator

Environment note:

- the morning package was generated with `/opt/anaconda3/bin/python` because
  the system `/usr/bin/python3` in this environment lacks `Bio` and
  `matplotlib`

## 2026-03-10 Tree Refinement Validation

Validated against the refined package outputs in
`/Users/romanjavorek/chytrid_chs/morning_review_package`:

- `division1_support_qc.pdf`: present
- `division2_support_qc.pdf`: present
- `division3_support_qc.pdf`: present
- `endobioticum_only_support_qc.pdf`: present
- `division1_clean_full.pdf/.png`: present
- `division2_clean_full.pdf/.png`: present
- `division3_clean_full.pdf/.png`: present
- `division2_clean_pruned.pdf/.png`: present
- `division3_clean_pruned.pdf/.png`: present
- `endobioticum_only_clean.pdf/.png`: present

Validated figure-state checks:

- all accessions are labeled on the three full division trees
- endobioticum tips remain highlighted and the selected representatives remain
  bolded
- the seven endobioticum former class IV tips are presented as
  `INTERNAL_PROVISIONAL:IV-like`, not canonical IV
- Division 3 still explicitly states that `Synchytrium endobioticum` has `0`
  tips
- the endobioticum-only tree uses white-backed accession boxes plus bracket
  annotations for `I/II/III`, `IV-like`, `V/VII`, and `V/VII-like`

Validated long-branch outputs:

- `long_branch_audit.tsv`: `44` audited rows
- `long_branch_decisions.tsv`: `44` decision rows
- `LONG_BRANCH_NOTES.md`: present

Support wording check:

- all figure context and captions describe FastTree values as `SH-like local
  support values`

## 2026-03-10 RT-qPCR Planning Validation

Validated against `/Users/romanjavorek/chytrid_chs/primer_design_review`:

- `representative_target_metadata.tsv`: `4` rows
- `representative_gene_primer_windows.tsv`: `8` rows
- `representative_primer_pairs.tsv`: `8` rows
- `class_state_marker_feasibility.tsv`: `4` rows
- `reference_gene_candidates.tsv`: `8` rows

Validated assay-planning state:

- all four representative targets received candidate RT-qPCR window nominations
- all four representative targets received a best and backup draft primer pair
- all eight draft pairs remain `PROVISIONAL_REQUIRES_MANUAL_CHECK`
- no shared class/state marker was justified for `I/II/III`, `IV-like`,
  `V/VII`, or `V/VII-like`

Validated limitation state:

- the representative primer pairs remain exact-site-shared with the paired
  ortholog from the alternate local endobioticum assembly
- the package therefore supports conservative representative-locus assay
  planning, not accession-exclusive wet-lab claims
- `TPX41830.1` remains present only as a caution comparator and was not used as
  a representative assay target
- `Batrachochytrium dendrobatidis`: `52` candidates, `17` motor-linked, `0` unresolved
- `Chytriomyces hyalinus`: `70` candidates, `14` motor-linked, `0` unresolved

Validated report outputs:

- `/Users/romanjavorek/chytrid_chs/SYNCHYTRIUM_ENDOBIOTICUM_CHS_REPORT.md`
- `/Users/romanjavorek/chytrid_chs/BATRACHOCHYTRIUM_DENDROBATIDIS_CHS_REPORT.md`
- `/Users/romanjavorek/chytrid_chs/CHYTRIOMYCES_HYALINUS_CHS_REPORT.md`

## Publication-Safe Interpretation

Validated:

- a true HMM-backed rerun completed successfully on `sequence-5.fasta`
- the current atlas is a reproducible 6-domain local/custom HMM-backed state
- CS1/PF01644 is now assayed rather than left `NOT_ASSAYED`
- atlas-derived MAFFT alignments and FastTree trees were regenerated from the
  corrected v6 atlas

Still provisional:

- any claim that the current state is full official Pfam-complete validation
- interpretation of the remaining `Cyt-b5 + CS2 + DEK` and `CS2 + DEK`
  unresolved architectures
- any pre-existing tree or figure artifact in the repo that was not regenerated
  from the v6 atlas

Required wording:

- FastTree support values must be described as `SH-like local support values`
  and not as bootstrap support.

## 2026-03-10 Conventional PCR Primer-Selection Validation

Validated against `/Users/romanjavorek/chytrid_chs/primer_selection_package`:

- `full_length_similarity_matrix.tsv`: `16 x 16`
- `cs2_similarity_matrix.tsv`: `16 x 16`
- `unique_locus_clusters.tsv`: `16` rows
- `gene_structure_master.tsv`: `16` rows
- `sequence_provenance.tsv`: `16` rows
- `primer_candidate_table.tsv`: `41` rows
- `off_target_screen_endobioticum.tsv`: `41` rows
- `off_target_screen_potato.tsv`: `41` rows
- `primer_priority_shortlist.tsv`: `8` ranked designable targets

Validated biological interpretation:

- the 16 loci resolve into `9` primer-planning units under the current exact
  CDS/CS2 similarity and discriminatory-window rules
- only `TPX47919.1` remains a practical accession-level `UNIQUE_LOCUS` target
  in the current 16-gene panel
- seven cross-assembly pairs behave as `ORTHOLOG_PAIR_LIKE` shared targets and
  should not be overclaimed as accession-exclusive assays
- `TPX41830.1` remains blocked as a low-confidence unique-assay substrate
  because the fallback translated CDS does not exactly match the authoritative
  atlas protein

Validated specificity boundary:

- exact off-target screening was run against the 16 endobioticum CHS CDSs
- exact primer-sequence screening was run across both local endobioticum
  genome assemblies
- no mismatch-tolerant BLAST, primer3, or in silico PCR engine was available
  locally for this pass
- no local potato genome FASTA was found in the searched project, Documents,
  or Downloads paths, so potato off-target screening is explicitly blocked

## 2026-03-10 Validation Round 1

Validated with local files only:

- `morning_review_package/`
- `primer_selection_package/`
- `figures_clean/`
- `chytrid-chs-atlas-private/output/classifier_validation_20260310/`
- `codex_handoff_complete/`

Validated outcomes:

- endobioticum candidate count is `16` in the current endobioticum tables and
  current CDS FASTA packages
- Division 3 remains explicitly `0` endobioticum tips in the current tree
  authority
- current representative set remains `TPX47488.1`, `TPX39855.1`,
  `TPX48765.1`, `TPX46496.1`, and `ABK35072.1`
- `TPX41830.1` caution remains present in the current candidate-facing tables
- `codex_handoff_complete/` was patched as a fallback package so it no longer
  presents stale canonical `IV`/`V/VII-like` current-state claims and now
  directs tree consumers to `figures_clean/`

Documented discrepancies:

- repo-root shorthand `output/classifier_validation_20260310/` is not a real
  local path; the real local path is
  `chytrid-chs-atlas-private/output/classifier_validation_20260310/`
- `morning_review_package/FIGURE_CAPTIONS.md` and
  `morning_review_package/QC/FIGURE_QC.md` remain retained but superseded for
  current tree authority by `figures_clean/`
