# Chytriomyces hyalinus CHS Report

Date: 2026-03-09
Atlas source: `/private/tmp/chs_atlas_build_hmm_v6_final`
Run ID: `run_20260309T150144Z_5c0319db`
Pipeline version: `0.5.0`
Threshold mode: `evalue<=1e-05`

## Summary

- CHS candidates: `70`
- class distribution:
  - `I/II/III`: `30`
  - `IV`: `19`
  - `V/VII`: `11`
  - `V/VII-like`: `3`
  - `VI`: `7`
  - `Unclassified`: `0`
- `motor_linked_candidate = 1`: `14`
- `cytb5_positive = 1`: `33`
- `dek_positive = 1`: `11`
- `unresolved_but_specialized = 1`: `0`
- `max_target_interest_score`: `100`
- `mean_target_interest_score`: `60.7`

## Model-Provenance Notes

- CS1/PF01644 was assayed with a LOCAL_CUSTOM model in this atlas; this improves I/II/III and VI support but is not official Pfam validation.
- This report reflects the current atlas state only; it should not be described as full official Pfam validation unless all supporting models are official Pfam extractions.

## Highest-Interest Candidates

| Rank | Sequence ID | Class | Architecture | Score | Confidence | Motor-linked | Cyt-b5 | DEK | Motor signature |
| --- | --- | --- | --- | ---: | --- | ---: | ---: | ---: | --- |
| 1 | KAJ3225366.1 | V/VII | MMD + Cyt-b5 + CS2 + DEK | 100 | supported | 1 | 1 | 1 | motif_supported |
| 2 | KAJ3225427.1 | V/VII | MMD + Cyt-b5 + CS2 + DEK | 100 | supported | 1 | 1 | 1 | motif_supported |
| 3 | KAJ3233175.1 | V/VII | MMD + Cyt-b5 + CS2 + DEK | 100 | supported | 1 | 1 | 1 | motif_supported |
| 4 | KAJ3245816.1 | V/VII | MMD + Cyt-b5 + CS2 + DEK | 100 | supported | 1 | 1 | 1 | motif_supported |
| 5 | KAJ3246772.1 | V/VII | MMD + Cyt-b5 + CS2 + DEK | 100 | supported | 1 | 1 | 1 | motif_supported |
| 6 | KAJ3264305.1 | V/VII | MMD + Cyt-b5 + CS2 + DEK | 100 | supported | 1 | 1 | 1 | motif_supported |
| 7 | KAJ3398336.1 | V/VII | MMD + Cyt-b5 + CS2 + DEK | 100 | supported | 1 | 1 | 1 | motif_supported |
| 8 | KAJ3238984.1 | V/VII | MMD + Cyt-b5 + CS2 + DEK | 97 | supported | 1 | 1 | 1 | degenerate_mmd_like |
| 9 | KAJ3246982.1 | V/VII | MMD + Cyt-b5 + CS2 + DEK | 97 | supported | 1 | 1 | 1 | degenerate_mmd_like |
| 10 | KAJ3267275.1 | V/VII | MMD + Cyt-b5 + CS2 + DEK | 97 | supported | 1 | 1 | 1 | degenerate_mmd_like |

## Exports

- all candidates FASTA: `/private/tmp/chs_atlas_build_hmm_v6_final/species_exports/chytriomyces_hyalinus_all_candidates.fasta`
- motor-linked FASTA: `/private/tmp/chs_atlas_build_hmm_v6_final/species_exports/chytriomyces_hyalinus_motor_linked.fasta`
