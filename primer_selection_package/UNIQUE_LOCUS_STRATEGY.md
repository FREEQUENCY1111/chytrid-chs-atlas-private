# Unique Locus Strategy

This package treats the 16 endobioticum CHS loci as primer-planning units rather than assuming that every accession can support accession-exclusive PCR. The decision rule combines full-length CDS identity, CS2-region identity, domain/state context, existing tree placement, and exact 20–25 nt discriminatory-window availability across the 16-gene panel.

## TPX36409.1__TPX46105.1
- Planning mode: `ortholog_pair`
- Uniqueness call: `ORTHOLOG_PAIR_LIKE`
- Members: `TPX36409.1, TPX46105.1`
- Reference substrate: `TPX46105.1` (INTERNAL_PROVISIONAL:IV-like, confidence `provisional`)
- Practical interpretation: treat this as a cross-assembly ortholog-pair target. Cluster-level PCR is realistic, but accession-exclusive claims are not justified.

## TPX39855.1__TPX51047.1
- Planning mode: `ortholog_pair`
- Uniqueness call: `ORTHOLOG_PAIR_LIKE`
- Members: `TPX39855.1, TPX51047.1`
- Reference substrate: `TPX39855.1` (INTERNAL_PROVISIONAL:IV-like, confidence `provisional`)
- Practical interpretation: treat this as a cross-assembly ortholog-pair target. Cluster-level PCR is realistic, but accession-exclusive claims are not justified.

## TPX46496.1__TPX46809.1
- Planning mode: `ortholog_pair`
- Uniqueness call: `ORTHOLOG_PAIR_LIKE`
- Members: `TPX46496.1, TPX46809.1`
- Reference substrate: `TPX46496.1` (INTERNAL_PROVISIONAL:V/VII-like, confidence `provisional`)
- Practical interpretation: treat this as a cross-assembly ortholog-pair target. Cluster-level PCR is realistic, but accession-exclusive claims are not justified.

## TPX47488.1__TPX49293.1
- Planning mode: `ortholog_pair`
- Uniqueness call: `ORTHOLOG_PAIR_LIKE`
- Members: `TPX47488.1, TPX49293.1`
- Reference substrate: `TPX47488.1` (I/II/III, confidence `provisional`)
- Practical interpretation: treat this as a cross-assembly ortholog-pair target. Cluster-level PCR is realistic, but accession-exclusive claims are not justified.

## TPX47489.1__TPX49294.1
- Planning mode: `ortholog_pair`
- Uniqueness call: `ORTHOLOG_PAIR_LIKE`
- Members: `TPX47489.1, TPX49294.1`
- Reference substrate: `TPX47489.1` (I/II/III, confidence `provisional`)
- Practical interpretation: treat this as a cross-assembly ortholog-pair target. Cluster-level PCR is realistic, but accession-exclusive claims are not justified.

## TPX48765.1__TPX54351.1
- Planning mode: `ortholog_pair`
- Uniqueness call: `ORTHOLOG_PAIR_LIKE`
- Members: `TPX48765.1, TPX54351.1`
- Reference substrate: `TPX48765.1` (V/VII, confidence `supported`)
- Practical interpretation: treat this as a cross-assembly ortholog-pair target. Cluster-level PCR is realistic, but accession-exclusive claims are not justified.

## TPX51448.1__TPX53428.1
- Planning mode: `ortholog_pair`
- Uniqueness call: `ORTHOLOG_PAIR_LIKE`
- Members: `TPX51448.1, TPX53428.1`
- Reference substrate: `TPX51448.1` (INTERNAL_PROVISIONAL:IV-like, confidence `provisional`)
- Practical interpretation: treat this as a cross-assembly ortholog-pair target. Cluster-level PCR is realistic, but accession-exclusive claims are not justified.

## TPX41830.1
- Planning mode: `unique_locus`
- Uniqueness call: `LOW_CONFIDENCE_FOR_UNIQUE_ASSAY`
- Members: `TPX41830.1`
- Reference substrate: `TPX41830.1` (INTERNAL_PROVISIONAL:IV-like, confidence `provisional`)
- Practical interpretation: this locus is sequence-distinct within the current 16-gene panel, but the available CDS substrate remains cautionary and should not be overclaimed as a clean accession-specific assay target.
- Caution: `TPX41830.1` remains flagged because its fallback translated CDS does not exactly match the authoritative atlas protein.

## TPX47919.1
- Planning mode: `unique_locus`
- Uniqueness call: `UNIQUE_LOCUS`
- Members: `TPX47919.1`
- Reference substrate: `TPX47919.1` (I/II/III, confidence `provisional`)
- Practical interpretation: accession-level locus-specific primer design is realistic because the locus retains `18861` exact 20–25 nt unique windows inside the current 16-gene panel.
