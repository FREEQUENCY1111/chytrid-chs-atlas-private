# Authoritative State Decision

## Figures

- **Authoritative source for the three highlighted division trees:** `/Users/romanjavorek/chytrid_chs/tonights_primer_ready_deliverables/checkpoint1_trees/`
  - Evidence: the repo-local checkpoint package was resynchronized from the latest validated downstream copy before this handoff was rebuilt, so these figures are now the stable repo-controlled authority.
  - Division 3 absence is explicitly handled in the current repo-local checkpoint package.
- **Authoritative source for the endobioticum-only tree:** `/Users/romanjavorek/chytrid_chs/todays_deliverables/trees/endobioticum_only_tree.nwk` plus the existing rendered PNG/PDF.
  - Evidence: this tree is present in the repo, referenced by the existing compact export package, and no newer endobioticum-only tree exists in the synced checkpoint package.

## Target-species tables

- **Authoritative raw target-species profiling:** `/Users/romanjavorek/chytrid_chs/tonights_primer_ready_deliverables/checkpoint2_species_profile/target_species_chs_profile.tsv`
- **Authoritative mapping / structure tables:** `/Users/romanjavorek/chytrid_chs/tonights_primer_ready_deliverables/checkpoint3_coordinate_mapping/candidate_to_genome_mapping.tsv` and `/Users/romanjavorek/chytrid_chs/tonights_primer_ready_deliverables/checkpoint4_gene_structure/gene_structure_table.tsv`
- **Authoritative supervisor-facing merged table:** `/Users/romanjavorek/chytrid_chs/codex_export_for_new_chat/ENDOBIOTICUM_MASTER_TABLE.tsv`
  - Evidence: it is the latest compact merge of checkpoint 2 plus checkpoint 3 and remains the best supervisor-facing derivative.
- **Compact display table:** `/Users/romanjavorek/chytrid_chs/codex_export_for_new_chat/ENDOBIOTICUM_DISPLAY_TABLE.tsv`
  - Treat as a derived convenience table, not the primary technical authority.

## Checkpoint status

- **Authoritative checkpoint state:** `/Users/romanjavorek/chytrid_chs/tonights_primer_ready_deliverables/manifests/CHECKPOINT_STATUS.tsv`
  - Evidence: the synced repo-local checkpoint status explicitly marks mapping/gene structure as fallback-dependent instead of atlas-native PASS results.

## Gene structure / mapping status

- **Authoritative current interpretation:** `/Users/romanjavorek/chytrid_chs/tonights_primer_ready_deliverables/summaries/SUPERVISOR_SUMMARY.md`
  - Evidence: it explicitly states `ipg_mappings=0`, fallback local genome dependency, and the single translation mismatch `TPX41830.1`.
- **Underlying fallback genome asset location:** `/Users/romanjavorek/chytrid_chs/tonights_primer_ready_deliverables/checkpoint3_coordinate_mapping/assets/`
  - These assets are still the physical source for the fallback genome-backed mapping and are now retained within the repo-local checkpoint package.

## Prompt / context handoff files

- The existing compact export package at `/Users/romanjavorek/chytrid_chs/codex_export_for_new_chat` remains useful for the merged master table, display table, and endobioticum-only figure.
- Its context docs are compact entry points, but they are secondary to the fuller documentation in this package.
- Fresh handoff docs created in this package supersede the compact export-package docs for full-project context.

## Supplemental / legacy files not to treat as current authority

- root-level legacy outputs outside `codex_handoff_complete/`, `codex_export_for_new_chat/`, `todays_deliverables/`, and `tonights_primer_ready_deliverables/`
  - Many predate the validated v6 atlas rerun and should not be treated as current authority without explicit verification.
- repo-retained checkpoint extras not present in the synced downstream package
  - These include raw/aligned tree intermediates, tip-metadata carryovers, and older `*_gene_structure.png` diagrams kept only as supplemental reference.
