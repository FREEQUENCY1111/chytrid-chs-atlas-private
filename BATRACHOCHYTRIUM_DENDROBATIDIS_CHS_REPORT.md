# Batrachochytrium dendrobatidis CHS Report

Date: 2026-03-09
Atlas source: `/private/tmp/chs_atlas_build_hmm_v6_final`
Run ID: `run_20260309T150144Z_5c0319db`
Pipeline version: `0.5.0`
Threshold mode: `evalue<=1e-05`

## Summary

- CHS candidates: `52`
- class distribution:
  - `I/II/III`: `10`
  - `IV`: `18`
  - `V/VII`: `9`
  - `V/VII-like`: `8`
  - `VI`: `7`
  - `Unclassified`: `0`
- `motor_linked_candidate = 1`: `17`
- `cytb5_positive = 1`: `35`
- `dek_positive = 1`: `9`
- `unresolved_but_specialized = 1`: `0`
- `max_target_interest_score`: `97`
- `mean_target_interest_score`: `67.0`

## Model-Provenance Notes

- CS1/PF01644 was assayed with a LOCAL_CUSTOM model in this atlas; this improves I/II/III and VI support but is not official Pfam validation.
- This report reflects the current atlas state only; it should not be described as full official Pfam validation unless all supporting models are official Pfam extractions.

## Highest-Interest Candidates

| Rank | Sequence ID | Class | Architecture | Score | Confidence | Motor-linked | Cyt-b5 | DEK | Motor signature |
| --- | --- | --- | --- | ---: | --- | ---: | ---: | ---: | --- |
| 1 | KAJ8322906.1 | V/VII | MMD + Cyt-b5 + CS2 + DEK | 97 | supported | 1 | 1 | 1 | degenerate_mmd_like |
| 2 | KAJ8327251.1 | V/VII | MMD + Cyt-b5 + CS2 + DEK | 97 | supported | 1 | 1 | 1 | degenerate_mmd_like |
| 3 | KAJ8327925.1 | V/VII | MMD + Cyt-b5 + CS2 + DEK | 97 | supported | 1 | 1 | 1 | degenerate_mmd_like |
| 4 | KAL5033367.1 | V/VII | MMD + Cyt-b5 + CS2 + DEK | 97 | supported | 1 | 1 | 1 | degenerate_mmd_like |
| 5 | KAL5035313.1 | V/VII | MMD + Cyt-b5 + CS2 + DEK | 97 | supported | 1 | 1 | 1 | degenerate_mmd_like |
| 6 | KAL5037294.1 | V/VII | MMD + Cyt-b5 + CS2 + DEK | 97 | supported | 1 | 1 | 1 | degenerate_mmd_like |
| 7 | XJO70737.1 | V/VII | MMD + Cyt-b5 + CS2 + DEK | 97 | supported | 1 | 1 | 1 | degenerate_mmd_like |
| 8 | XJO74445.1 | V/VII | MMD + Cyt-b5 + CS2 + DEK | 97 | supported | 1 | 1 | 1 | degenerate_mmd_like |
| 9 | XJO76261.1 | V/VII | MMD + Cyt-b5 + CS2 + DEK | 97 | supported | 1 | 1 | 1 | degenerate_mmd_like |
| 10 | KAJ8327923.1 | V/VII-like | MMD + Cyt-b5 + CS2 | 87 | supported | 1 | 1 | 0 | degenerate_mmd_like |

## Exports

- all candidates FASTA: `/private/tmp/chs_atlas_build_hmm_v6_final/species_exports/batrachochytrium_dendrobatidis_all_candidates.fasta`
- motor-linked FASTA: `/private/tmp/chs_atlas_build_hmm_v6_final/species_exports/batrachochytrium_dendrobatidis_motor_linked.fasta`
