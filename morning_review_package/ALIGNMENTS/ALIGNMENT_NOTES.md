# Alignment Notes

- MAFFT path used: `/opt/anaconda3/pkgs/mafft-7.526-hfdf4475_0/bin/mafft`
- `endobioticum_full_length_cds.aln.fasta` is exploratory only because it spans multiple class/state architectures.
- The class/state-specific alignments are the primary within-species interpretation files for this morning review.
- All endobioticum CDS sequences were extracted by splicing exons from the fallback local Synchytrium genome assets referenced in `tonights_primer_ready_deliverables/checkpoint3_coordinate_mapping/assets/`.
- External comparator CDS sequences were fetched from NCBI protein-linked CDS records via `efetch db=protein rettype=fasta_cds_na` and translation-checked against atlas proteins where possible.
- `TPX41830.1` remains a caution case because the fallback translated CDS differs from the authoritative atlas protein.

## Representative-context fetch notes
- TPX47488.1: fallback-derived spliced CDS extracted from local Synchytrium genome assets.
- TPX37514.1: NCBI protein->CDS fetch (`fasta_cds_na`), translation_matches_atlas_protein=yes.
- XP_031027425.1: NCBI protein->CDS fetch (`fasta_cds_na`), translation_matches_atlas_protein=yes.
- TPX39855.1: fallback-derived spliced CDS extracted from local Synchytrium genome assets.
- TPX32351.1: NCBI protein->CDS fetch (`fasta_cds_na`), translation_matches_atlas_protein=yes.
- XP_031023576.1: NCBI protein->CDS fetch (`fasta_cds_na`), translation_matches_atlas_protein=yes.
- TPX48765.1: fallback-derived spliced CDS extracted from local Synchytrium genome assets.
- TPX33598.1: NCBI protein->CDS fetch (`fasta_cds_na`), translation_matches_atlas_protein=yes.
- XP_031024540.1: NCBI protein->CDS fetch (`fasta_cds_na`), translation_matches_atlas_protein=yes.
- TPX46496.1: fallback-derived spliced CDS extracted from local Synchytrium genome assets.
- KAH6570883.1: NCBI protein->CDS fetch (`fasta_cds_na`), translation_matches_atlas_protein=yes.
- KAJ3402743.1: NCBI protein->CDS fetch (`fasta_cds_na`), translation_matches_atlas_protein=no.
- ABK35072.1: NCBI protein->CDS fetch (`fasta_cds_na`), translation_matches_atlas_protein=yes.
- KAL5033713.1: NCBI protein->CDS fetch (`fasta_cds_na`), translation_matches_atlas_protein=yes.
- OAJ37739.1: NCBI protein->CDS fetch (`fasta_cds_na`), translation_matches_atlas_protein=yes.