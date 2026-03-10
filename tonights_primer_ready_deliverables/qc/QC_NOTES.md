# QC_NOTES

## Pre-flight checks
- Verified authoritative atlas root exists: `/tmp/chs_atlas_build_hmm_v6_final`.
- Verified local CLI exists: `/Users/romanjavorek/chytrid_chs/chs`.
- Verified authoritative atlas `ipg_mappings` row count is zero.
- Verified target species candidate count from `species_summary.tsv` is 16.
- Verified class distribution from the authoritative atlas: I/II/III=5, IV=7, V/VII=2, V/VII-like=2, VI=0.

## Tree QC
- Verified each tree file exists and is readable as Newick.
- Verified tree tip counts match tip-metadata row counts for all rendered partitions.
- Verified target species is absent from Division 3 and that the rendered highlight figure states this explicitly.

## Mapping and structure QC
- Candidates mapped with annotation-backed fallback assets: 16/16.
- Exact translated CDS match to authoritative atlas proteins: 15/16.
- The single translated-CDS mismatch is `TPX41830.1` (class IV) on `GCA_006535955.1`; it remains mapped by `protein_id`, but downstream claims should stay cautious for that target.
- Coordinate columns were written as numeric values; strand values were restricted to '+' or '-'.
- Primary target assignment was only made for exact `protein_id` matches in the fallback GFFs.

## Primer QC
- Order-ready pairs: 0.
- Provisional pairs: 3.
- Blocked entries: 13.
- Every candidate appears either in `primer_ordering_ready.tsv` or `primer_blocked_or_provisional.tsv`.
- Specificity validation is exact-match only because local BLAST and primer3 backends were unavailable.
