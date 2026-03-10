# Synchytrium endobioticum CHS Report

Date: 2026-03-09
Atlas source: `/private/tmp/chs_atlas_build_hmm_v6_final`
Run ID: `run_20260309T150144Z_5c0319db`
Pipeline version: `0.5.0`
Threshold mode: `evalue<=1e-05`

## Summary

- CHS candidates: `16`
- class distribution:
  - `I/II/III`: `5`
  - `IV`: `7`
  - `V/VII`: `2`
  - `V/VII-like`: `2`
  - `VI`: `0`
  - `Unclassified`: `0`
- `motor_linked_candidate = 1`: `4`
- `cytb5_positive = 1`: `11`
- `dek_positive = 1`: `2`
- `unresolved_but_specialized = 1`: `0`
- `max_target_interest_score`: `100`
- `mean_target_interest_score`: `65.19`

## Model-Provenance Notes

- CS1/PF01644 was assayed with a LOCAL_CUSTOM model in this atlas; this improves I/II/III and VI support but is not official Pfam validation.
- This report reflects the current atlas state only; it should not be described as full official Pfam validation unless all supporting models are official Pfam extractions.

## Highest-Interest Candidates

| Rank | Sequence ID | Class | Architecture | Score | Confidence | Motor-linked | Cyt-b5 | DEK | Motor signature |
| --- | --- | --- | --- | ---: | --- | ---: | ---: | ---: | --- |
| 1 | TPX48765.1 | V/VII | MMD + Cyt-b5 + CS2 + DEK | 100 | supported | 1 | 1 | 1 | motif_supported |
| 2 | TPX54351.1 | V/VII | MMD + Cyt-b5 + CS2 + DEK | 100 | supported | 1 | 1 | 1 | motif_supported |
| 3 | TPX46496.1 | V/VII-like | MMD + Cyt-b5 + CS2 | 87 | supported | 1 | 1 | 0 | degenerate_mmd_like |
| 4 | TPX46809.1 | V/VII-like | MMD + Cyt-b5 + CS2 | 87 | supported | 1 | 1 | 0 | degenerate_mmd_like |
| 5 | TPX36409.1 | IV | Cyt-b5 + CS2 | 62 | supported | 0 | 1 | 0 | absent |
| 6 | TPX39855.1 | IV | Cyt-b5 + CS2 | 62 | supported | 0 | 1 | 0 | absent |
| 7 | TPX41830.1 | IV | Cyt-b5 + CS2 | 62 | supported | 0 | 1 | 0 | absent |
| 8 | TPX46105.1 | IV | Cyt-b5 + CS2 | 62 | supported | 0 | 1 | 0 | absent |
| 9 | TPX51047.1 | IV | Cyt-b5 + CS2 | 62 | supported | 0 | 1 | 0 | absent |
| 10 | TPX51448.1 | IV | Cyt-b5 + CS2 | 62 | supported | 0 | 1 | 0 | absent |

## Exports

- all candidates FASTA: `/private/tmp/chs_atlas_build_hmm_v6_final/species_exports/synchytrium_endobioticum_all_candidates.fasta`
- motor-linked FASTA: `/private/tmp/chs_atlas_build_hmm_v6_final/species_exports/synchytrium_endobioticum_motor_linked.fasta`
