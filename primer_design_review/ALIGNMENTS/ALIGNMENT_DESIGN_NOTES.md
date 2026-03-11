# Alignment Design Notes

- `endobioticum_all_chs/endobioticum_all_chs.aln.fasta` is the broad paralog-context alignment used to judge whether a putative primer window is likely to collide with other endobioticum CHS genes.
- `class_state_windows/*.aln.fasta` files are the within-state alignments used to test whether any shared class/state assay is justified at all.
- `representative_context/*.aln.fasta` files retain the nearest non-endobioticum neighbors for each representative so that conservation can be interpreted in phylogenetic context.
- `representative_full_cds/*.fasta` files are the exact CDS substrates used for representative-gene window finding.
- All endobioticum CDS inputs remain fallback-derived spliced CDSs from local Synchytrium genome assets, with exact atlas-protein translation checks already recorded in the morning package.
- `TPX41830.1` remains a caution sequence in comparative review because its fallback translated CDS does not match the authoritative atlas protein exactly.

## Sequence counts
- `endobioticum_all_chs`: `16` sequences
- `I_II_III`: `5` sequences
- `IV_like`: `7` sequences
- `V_VII`: `2` sequences
- `V_VII_like`: `2` sequences