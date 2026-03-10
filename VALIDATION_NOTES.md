# Validation Notes

Date: 2026-03-09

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
