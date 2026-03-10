# PACKAGE_QC

## Key figures

- `FIGURES/division1_highlight_endobioticum.png`: present
- `FIGURES/division2_highlight_endobioticum.png`: present
- `FIGURES/division3_highlight_endobioticum.png`: present
- `FIGURES/endobioticum_only_tree.png`: present

## Key tables

- `TABLES/ENDOBIOTICUM_MASTER_TABLE.tsv`: present
- `TABLES/TARGET_SPECIES_CHS_PROFILE.tsv`: present
- `TABLES/CANDIDATE_TO_GENOME_MAPPING.tsv`: present
- `TABLES/GENE_STRUCTURE_TABLE.tsv`: present
- `TABLES/SUPERVISOR_SUMMARY.md`: present

## Master table check

- row count: `16`
- expected columns: `sequence_id, accession, strain_or_pathotype, putative_class, division, domain_architecture, CS1N_status, CS1_status, CS2_status, Cyt_b5_status, MMD_status, DEK_status, genome_accession, contig_or_scaffold, cds_start, cds_end, strand, mapping_status, notes`

## Critical documentation checks

- Division 3 absence is explicitly documented.
- Fallback-dependent mapping/gene structure status is explicitly documented.
- Atlas files were mirrored into `ATLAS_SNAPSHOT/`.

## Package size / readability

- The package is intended as a fresh-chat context bundle, not a full raw-data archive.
- Large fallback genome assets were not mirrored because they already live in a non-ephemeral repo path and would bloat the handoff.
