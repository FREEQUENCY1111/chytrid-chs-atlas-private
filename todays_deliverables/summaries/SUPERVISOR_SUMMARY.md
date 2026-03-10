# Supervisor Summary

Authoritative atlas/output set used: `/tmp/chs_atlas_build_hmm_v6_final`
Authoritative phylogeny used: `/tmp/chs_atlas_build_hmm_v6_final/atlas_phylogeny_run_20260309T150144Z_5c0319db`

## Tree Presence

- Division 1 / `i_ii_iii_cs2`: `5` `Synchytrium endobioticum` tips
- Division 2 / `iv_cs2 + v_vii_cs2 + v_vii_like_cs2`: `11` `Synchytrium endobioticum` tips total
- Division 3 / `vi_cs2`: `0` `Synchytrium endobioticum` tips

## Candidate Summary

- `Synchytrium endobioticum` CHS candidates found: `16`
- Putative classes observed: `I/II/III=5, IV=7, V/VII=2, V/VII-like=2`
- Candidates with at least one local coordinate mapping: `11`
- Candidates still missing any local coordinate mapping: `5`

## Nucleotide/CDS Export Status

- Coordinate-table export completed: `yes`
- Nucleotide/CDS FASTA completed: `no`
- Completeness status of nucleotide targets: `UNVERIFIED_coordinates_only` for mapped rows, because local nucleotide sequences and extracted CDS sequences were not available.
- Primer-readiness status: all mapped rows remain blocked for primer design until local nucleotide sequence retrieval is completed; unmapped rows additionally require coordinate mapping.

## Candidates Most Ready For Downstream Confirmation

- `TPX48765.1` and `TPX46496.1` are the strongest specialized candidates by architecture, but both still need local nucleotide sequence retrieval before primer design.
- `TPX36409.1`, `TPX41830.1`, `TPX46105.1`, `TPX47919.1`, `TPX51448.1`, and `TPX53428.1` have single local coordinate mappings and are the cleanest coordinate-level follow-up set.
- `TPX47488.1`, `TPX47489.1`, and `TPX47919.1` are the mapped `I/II/III` candidates, but those class interpretations still rely on the v6 `LOCAL_CUSTOM` CS1 model.

## Remaining Work For MEGA Alignment And Primer Design

- Retrieve the underlying nucleotide sequences for the mapped accessions in `chs_protein_coordinates.tsv`.
- Extract or reconstruct the actual CDS sequences for each mapped target rather than relying on genomic start/stop spans alone.
- Resolve the five unmapped candidates before attempting a complete species-wide nucleotide alignment.
- After nucleotide retrieval, rerun the primer-readiness checks on actual extracted sequences rather than coordinate spans.

## Generated vs Missing Checklist

- [x] Division 1 tree rendered from `i_ii_iii_cs2`
- [x] Division 2 combined tree rendered from `iv_cs2`, `v_vii_cs2`, and `v_vii_like_cs2`
- [x] Division 3 tree rendered from `vi_cs2`
- [x] Synchytrium-highlighted versions rendered for all three division deliverables
- [x] `Synchytrium endobioticum` candidate table written
- [x] `Synchytrium endobioticum`-only tree rendered
- [x] nucleotide target table written
- [ ] nucleotide/CDS FASTA written (blocked: no local nucleotide sequence source)

## Output Notes

- `i_ii_iii_cs2_tree.nwk`: `yes`. Validated source i_ii_iii_cs2: exists, readable, 493 tips, 19821 bytes.
- `i_ii_iii_cs2_tip_metadata.tsv`: `yes`. Tip metadata copied or combined for this deliverable.
- `i_ii_iii_cs2_tree.png`: `yes`. Validated source i_ii_iii_cs2: exists, readable, 493 tips, 19821 bytes. Rendered from the authoritative v6 atlas-derived phylogeny.
- `i_ii_iii_cs2_tree.pdf`: `yes`. Validated source i_ii_iii_cs2: exists, readable, 493 tips, 19821 bytes. Rendered from the authoritative v6 atlas-derived phylogeny.
- `i_ii_iii_cs2_highlight_endobioticum.png`: `yes`. Synchytrium endobioticum tips highlighted: 5.
- `i_ii_iii_cs2_highlight_endobioticum.pdf`: `yes`. Synchytrium endobioticum tips highlighted: 5.
- `iv_cs2__v_vii_cs2__v_vii_like_cs2_tree.nwk`: `yes`. Built a Division 2 combined tree from authoritative partitions iv_cs2, v_vii_cs2, and v_vii_like_cs2 only.
- `iv_cs2__v_vii_cs2__v_vii_like_cs2_tip_metadata.tsv`: `yes`. Tip metadata copied or combined for this deliverable.
- `iv_cs2__v_vii_cs2__v_vii_like_cs2_tree.png`: `yes`. Built a Division 2 combined tree from authoritative partitions iv_cs2, v_vii_cs2, and v_vii_like_cs2 only. Rendered from the authoritative v6 atlas-derived phylogeny.
- `iv_cs2__v_vii_cs2__v_vii_like_cs2_tree.pdf`: `yes`. Built a Division 2 combined tree from authoritative partitions iv_cs2, v_vii_cs2, and v_vii_like_cs2 only. Rendered from the authoritative v6 atlas-derived phylogeny.
- `iv_cs2__v_vii_cs2__v_vii_like_cs2_highlight_endobioticum.png`: `yes`. Synchytrium endobioticum tips highlighted: 11.
- `iv_cs2__v_vii_cs2__v_vii_like_cs2_highlight_endobioticum.pdf`: `yes`. Synchytrium endobioticum tips highlighted: 11.
- `vi_cs2_tree.nwk`: `yes`. Validated source vi_cs2: exists, readable, 158 tips, 6323 bytes.
- `vi_cs2_tip_metadata.tsv`: `yes`. Tip metadata copied or combined for this deliverable.
- `vi_cs2_tree.png`: `yes`. Validated source vi_cs2: exists, readable, 158 tips, 6323 bytes. Rendered from the authoritative v6 atlas-derived phylogeny.
- `vi_cs2_tree.pdf`: `yes`. Validated source vi_cs2: exists, readable, 158 tips, 6323 bytes. Rendered from the authoritative v6 atlas-derived phylogeny.
- `vi_cs2_highlight_endobioticum.png`: `yes`. Synchytrium endobioticum is absent from this partition; tree rendered without highlight.
- `vi_cs2_highlight_endobioticum.pdf`: `yes`. Synchytrium endobioticum is absent from this partition; tree rendered without highlight.
- `endobioticum_candidates.tsv`: `yes`. One row per `Synchytrium endobioticum` CHS candidate; one-to-many coordinate mappings summarized per candidate.
- `endobioticum_nucleotide_targets.tsv`: `yes`. Exact duplicate coordinate rows were collapsed, distinct multi-mappings were retained, and sequence-unavailable blocks were kept explicit.
- `endobioticum_nucleotide_targets.fasta`: `no`. Not generated. Local coordinate mappings exist, but the underlying nucleotide/CDS sequences are not present locally.
- `endobioticum_only_tree.nwk`: `yes`. Built from `Synchytrium endobioticum` candidates only, using authoritative v6 atlas CS2 regions.
- `endobioticum_only_tip_metadata.tsv`: `yes`. Endobioticum-only tree metadata.
- `endobioticum_only_tree.png`: `yes`. Rendered with division and putative class color encoding.
- `endobioticum_only_tree.pdf`: `yes`. Rendered with division and putative class color encoding.
