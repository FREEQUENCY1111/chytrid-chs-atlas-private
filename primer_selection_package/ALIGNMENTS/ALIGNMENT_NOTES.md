# Alignment Notes

- `endobioticum_full_cds.aln.fasta` is the authoritative 16-gene alignment context reused from the morning package and serves as the main paralog-discrimination backdrop.
- `endobioticum_cs2_only.aln.fasta` isolates the catalytic CS2 region by extracting the aligned CDS columns that overlap the validated CS2 coordinates.
- `locus_specific/*.aln.fasta` files are the main locus/cluster alignment context for primer choice. They are the correct files to inspect when deciding whether a target behaves as accession-specific or ortholog-pair-like.
- `representative_context/*.aln.fasta` files keep the already-selected representative loci linked to their nearest non-endobioticum neighbors from the current project context. These are for conservation interpretation, not for broad external database mining.
- For later dsRNA interpretation, the most promising differentiation substrate remains the unique-locus case(s), not the ortholog-pair-like clusters.
- `TPX41830.1` remains a caution case in any comparative alignment review because its fallback translated CDS does not exactly match the authoritative atlas protein.