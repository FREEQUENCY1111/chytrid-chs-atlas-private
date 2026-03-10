# SUPERVISOR_SUMMARY

## Authoritative atlas/output set used

- Primary atlas root: `/tmp/chs_atlas_build_hmm_v6_final`
- Primary phylogeny run: `/tmp/chs_atlas_build_hmm_v6_final/atlas_phylogeny_run_20260309T150144Z_5c0319db`
- Target species: `Synchytrium endobioticum`

## Tree summary

- Division 1 (`i_ii_iii_cs2`): rendered; target species present with 5 tips.
- Division 2 (`iv_cs2`, `v_vii_cs2`, `v_vii_like_cs2`): rendered as a composite figure; target species present with 7 IV tips, 2 V/VII tips, and 2 V/VII-like tips.
- Division 3 (`vi_cs2`): rendered; target species absent and annotated explicitly.

## Verified target-species candidate inventory

- Verified candidate count from the authoritative atlas: **16**
- Verified class distribution: I/II/III=5, IV=7, V/VII=2, V/VII-like=2, VI=0
- Motor-linked candidates (MMD present): **4** (TPX48765.1, TPX54351.1, TPX46496.1, TPX46809.1)

## Genomic mapping and structure status

- Authoritative atlas coordinate rows were absent (`ipg_mappings=0`), so genomic mapping used two local non-authoritative `Synchytrium endobioticum` genome+GFF assets as gap recovery.
- Mapped candidates with annotation-backed fallback evidence: **16/16**
- Exact translated CDS match back to authoritative proteins: **15/16**
- The only translated-CDS mismatch in the fallback set is **TPX41830.1** (class IV, `GCA_006535955.1`).
- Gene structures were annotation-backed from fallback GFF CDS segments; no candidate was left completely unresolved after fallback recovery.

## Primer status

- Order-ready primer pairs tonight: **0**
- Provisional pairs tonight: **3**
- Blocked entries tonight: **13**
- Specificity validation used exact-match screening across the two available assemblies only; no BLAST/primer3 backend was available locally.

## Exact next experimental steps

1. Rescue the three provisional pairs with a full nucleotide specificity backend (BLAST or equivalent) before considering synthesis.
2. Re-evaluate the 13 blocked candidates with a less restrictive but still evidence-backed primer search if strain-level ortholog cross-reactivity is acceptable.
3. If species-level rather than strain-level specificity matters, validate any rescued pair against additional `Synchytrium endobioticum` assemblies beyond the two local genomes.
4. Freeze the two fallback genome assets into a documented input bundle if they will be reused, because checkpoints 3-5 are not atlas-native tonight.

## Remaining blockers

- The authoritative atlas build does not yet include nucleotide/genome coordinate rows for these candidates.
- Genome-supported mapping and gene structure depend on non-authoritative local fallback assets.
- `TPX41830.1` has a fallback translated-CDS mismatch relative to the authoritative atlas protein.
- Primer specificity was not validated with thermodynamic or mismatch-tolerant search tools tonight.
