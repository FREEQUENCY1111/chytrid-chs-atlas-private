# AUTHORITATIVE_PROVENANCE

## Atlas-native files mirrored from `/tmp`

These files were copied from the ephemeral authoritative atlas because another Codex chat should not depend entirely on `/tmp`:

- `/tmp/chs_atlas_build_hmm_v6_final/atlas.sqlite`
- `/tmp/chs_atlas_build_hmm_v6_final/chs_candidates.tsv`
- `/tmp/chs_atlas_build_hmm_v6_final/domain_hits.tsv`
- `/tmp/chs_atlas_build_hmm_v6_final/motif_hits.tsv`
- `/tmp/chs_atlas_build_hmm_v6_final/run_metadata.json`
- `/tmp/chs_atlas_build_hmm_v6_final/species_summary.tsv`
- `/tmp/chs_atlas_build_hmm_v6_final/atlas_phylogeny_run_20260309T150144Z_5c0319db/phylogeny_metadata.json`
- `/tmp/chs_atlas_build_hmm_v6_final/atlas_phylogeny_run_20260309T150144Z_5c0319db/trees/i_ii_iii_cs2.fasttree.nwk`
- `/tmp/chs_atlas_build_hmm_v6_final/atlas_phylogeny_run_20260309T150144Z_5c0319db/trees/iv_cs2.fasttree.nwk`
- `/tmp/chs_atlas_build_hmm_v6_final/atlas_phylogeny_run_20260309T150144Z_5c0319db/trees/v_vii_cs2.fasttree.nwk`
- `/tmp/chs_atlas_build_hmm_v6_final/atlas_phylogeny_run_20260309T150144Z_5c0319db/trees/v_vii_like_cs2.fasttree.nwk`
- `/tmp/chs_atlas_build_hmm_v6_final/atlas_phylogeny_run_20260309T150144Z_5c0319db/trees/vi_cs2.fasttree.nwk`
- `/tmp/chs_atlas_build_hmm_v6_final/atlas_phylogeny_run_20260309T150144Z_5c0319db/tip_metadata/i_ii_iii_cs2.tip_metadata.tsv`
- `/tmp/chs_atlas_build_hmm_v6_final/atlas_phylogeny_run_20260309T150144Z_5c0319db/tip_metadata/iv_cs2.tip_metadata.tsv`
- `/tmp/chs_atlas_build_hmm_v6_final/atlas_phylogeny_run_20260309T150144Z_5c0319db/tip_metadata/v_vii_cs2.tip_metadata.tsv`
- `/tmp/chs_atlas_build_hmm_v6_final/atlas_phylogeny_run_20260309T150144Z_5c0319db/tip_metadata/v_vii_like_cs2.tip_metadata.tsv`
- `/tmp/chs_atlas_build_hmm_v6_final/atlas_phylogeny_run_20260309T150144Z_5c0319db/tip_metadata/vi_cs2.tip_metadata.tsv`

`atlas.sqlite` was copied because it is small enough to carry (`8,138,752` bytes).

## Downstream authoritative files copied from the richer checkpoint package

Current downstream authority lives under `/Users/romanjavorek/chytrid_chs/tonights_primer_ready_deliverables` and supplies:

- highlighted division trees from `checkpoint1_trees/`
- target-species profile tables from `checkpoint2_species_profile/`
- mapping tables from `checkpoint3_coordinate_mapping/`
- gene structure tables from `checkpoint4_gene_structure/`
- current checkpoint status from `manifests/CHECKPOINT_STATUS.tsv`
- current supervisor interpretation from `summaries/SUPERVISOR_SUMMARY.md`

## Files that rely on fallback genome assets

These current tables are authoritative for the handoff, but not atlas-native:

- `TABLES/CANDIDATE_TO_GENOME_MAPPING.tsv`
- `TABLES/GENE_STRUCTURE_TABLE.tsv`
- `TABLES/SUPERVISOR_SUMMARY.md`

They rely on fallback local genome assets stored at:

- `/Users/romanjavorek/chytrid_chs/tonights_primer_ready_deliverables/checkpoint3_coordinate_mapping/assets/GCA_006535955.1_ASM653595v1_genomic.fna.gz`
- `/Users/romanjavorek/chytrid_chs/tonights_primer_ready_deliverables/checkpoint3_coordinate_mapping/assets/GCA_006535955.1_ASM653595v1_genomic.gff.gz`
- `/Users/romanjavorek/chytrid_chs/tonights_primer_ready_deliverables/checkpoint3_coordinate_mapping/assets/GCA_006536045.1_ASM653604v1_genomic.fna.gz`
- `/Users/romanjavorek/chytrid_chs/tonights_primer_ready_deliverables/checkpoint3_coordinate_mapping/assets/GCA_006536045.1_ASM653604v1_genomic.gff.gz`

Those fallback genome assets were **not mirrored** into this package to keep the handoff compact and because they already live in a non-ephemeral repo location.

## Compact export-package files reused

These files were reused from `/Users/romanjavorek/chytrid_chs/codex_export_for_new_chat` because they are already the best compact supervisor-facing derivatives:

- `TABLES/ENDOBIOTICUM_MASTER_TABLE.tsv`
- `TABLES/ENDOBIOTICUM_DISPLAY_TABLE.tsv`
- `TABLES/ENDOBIOTICUM_SUMMARY.md`

## Retained current-session subset tree

The endobioticum-only tree is carried from:

- `/Users/romanjavorek/chytrid_chs/todays_deliverables/trees/endobioticum_only_tree.nwk`
- `/Users/romanjavorek/chytrid_chs/todays_deliverables/trees/endobioticum_only_tree.png`
- `/Users/romanjavorek/chytrid_chs/todays_deliverables/trees/endobioticum_only_tree.pdf`

This is the best current retained source for the 16-candidate subset tree; no newer endobioticum-only tree exists in the synced repo-local checkpoint package.

## Secondary / legacy files not used as primary authority

- `/Users/romanjavorek/chytrid_chs/codex_export_for_new_chat/START_HERE.md`
- `/Users/romanjavorek/chytrid_chs/codex_export_for_new_chat/CURRENT_STATE.md`
  - compact entry points retained for convenience, but `codex_handoff_complete/START_HERE.md` is the fuller current handoff
- supplemental repo-local extras inside `/Users/romanjavorek/chytrid_chs/tonights_primer_ready_deliverables`
  - raw/aligned tree intermediates, tip-metadata carryovers, `cds_targets.fasta`, and older `*_gene_structure.png` diagrams are retained but are not the primary synced checkpoint outputs
