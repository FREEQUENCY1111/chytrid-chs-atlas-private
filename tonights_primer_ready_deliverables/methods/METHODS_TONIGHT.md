# METHODS_TONIGHT

## Atlas source path

- Authoritative atlas root: `/tmp/chs_atlas_build_hmm_v6_final`
- Authoritative phylogeny directory: `/tmp/chs_atlas_build_hmm_v6_final/atlas_phylogeny_run_20260309T150144Z_5c0319db`
- Target species: `Synchytrium endobioticum`

## Tree rendering method

- Tree partitions were validated by checking that each Newick file was readable with Biopython and that the terminal count matched the corresponding atlas tip-metadata TSV.
- Tree panels were rendered with the local atlas-native CLI `/Users/romanjavorek/chytrid_chs/chs` (`chs tree`) and then wrapped into tonight's deliverable figures with consistent class legends.
- FastTree internal node labels are reported as **SH-like local support values**, not bootstrap.
- Midpoint rooting is treated as display-only, matching the atlas-native render titles.

## Class color-coding logic

- I/II/III: `#4C6EF5`
- IV: `#2F9E44`
- V/VII: `#C92A2A`
- V/VII-like: `#E67700`
- VI: `#5F3DC4`
- Target-species highlight: `#F08C00`

## Coordinate mapping method

- The authoritative atlas database was checked first; `atlas.sqlite/ipg_mappings` contained zero rows.
- Because authoritative nucleotide mapping rows were absent, two local `Synchytrium endobioticum` genome+GFF bundles were used as **non-authoritative gap-recovery inputs**.
- Candidate mappings were accepted only when the fallback GFF contained an exact `protein_id` match to the authoritative atlas accession (`TPX...`).
- CDS segments were extracted from the GFF, the CDS was translated, and the resulting peptide was compared back to the authoritative atlas protein sequence.

## Gene structure inference method

- Gene structure was annotation-backed whenever the fallback GFF contained CDS segments for an authoritative `TPX...` accession.
- Exon coordinates were derived from CDS segments in the NCBI-style GFF; introns were the genomic spans between adjacent CDS segments.
- Primer-safe regions were defined conservatively by trimming splice-adjacent edges from each CDS exon (25 nt for long exons, 15 nt for shorter exons).

## Primer design method

- Primer design was restricted to same-exon genomic windows so that both primers sat inside annotation-backed CDS exons and avoided splice-boundary uncertainty.
- Primer composition constraints: length 18-25 nt, nearest-neighbor Tm 58.0-62.5 C, GC 40-60%, no homopolymer longer than 4 nt.
- One best pair per candidate was retained tonight; candidates without a passing conservative pair were left blocked or provisional rather than forced.

## Specificity validation method

- No local `blastn` or `primer3` backend was available in this workspace.
- Specificity was therefore assessed conservatively by exact-match screening of forward-primer sites, reverse-primer binding sites, and complete amplicon occurrences across the two available `Synchytrium endobioticum` assemblies.
- Order-ready status was assigned only when the exact-match screen returned one amplicon across the available genomes and the target was annotation-backed.

## Caveats

- Checkpoints 3-5 depend on non-authoritative local genome assets because the authoritative atlas did not carry coordinate rows.
- Exact-match specificity is stricter than a simple heuristic but still narrower than a full BLAST or thermodynamic off-target screen.
- Order-ready primer claims remain computational only; wet-lab validation is still required.
