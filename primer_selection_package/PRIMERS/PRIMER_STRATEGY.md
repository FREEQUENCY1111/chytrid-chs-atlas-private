# Primer Strategy

This package is for conventional PCR planning, not final qPCR release and not order-ready wet-lab claims.

Primary rules used here:
- accession-exclusive design is only attempted for loci classified as `UNIQUE_LOCUS` within the current 16-gene endobioticum CHS panel
- ortholog-pair-like or cluster-like loci are handled explicitly as shared targets rather than overclaimed as unique accessions
- primer windows are drawn from annotation-backed CDS/exon structure recovered from the validated local fallback genome assets
- motif-rich catalytic windows are deprioritized because they often reduce paralog discrimination
- conventional PCR geometry is broader than the prior qPCR review: amplicon targets were kept in the `180–650 bp` range where possible

Target-space interpretation:
- `cds`: cDNA-oriented design, usually because at least one primer spans an exon junction or the genomic span would be unwieldy
- `both`: the pair sits in exon sequence with a genomic span that should still be interpretable in conventional PCR

Readiness labels:
- `CANDIDATE_FOR_MANUAL_REVIEW`: best current case for locus-specific review, still not wet-lab validated
- `PROVISIONAL_CLUSTER_LEVEL_TARGET`: usable only as a shared ortholog-pair/cluster assay concept
- `PROVISIONAL_MULTI_REGION_HITS`: exact off-target or multi-region genome hits remain under the current local screens
- `BLOCKED_LOW_CONFIDENCE_SUBSTRATE`: sequence substrate itself remains cautionary and should not be advanced first