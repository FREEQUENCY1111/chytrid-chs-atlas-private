# Environment Notes for Codex Online Handover

## Primary repository path

- `/workspace/chytrid-chs-atlas-private`

## Operational notes

- A separate nested repo can exist under similarly named atlas paths; verify `git rev-parse --show-toplevel` before assuming branch state.
- Some required inputs for a true full rerun may be local-only and absent from GitHub checkout.
- Root-level uncommitted assets may be present in some local environments; do not assume GitHub parity.

## Local dependency themes to verify

- HMM build/cache directories used in corrected domain detection runs
- Fallback genome and GFF assets used by coordinate-mapping workflows
- Tree QC input directories and starting-tree artifacts

## Minimal verification checklist for a fresh environment

1. Confirm active repo root.
2. Confirm required Pfam HMM profiles are present (PF00063, PF08766, PF08407, PF01644, PF03142, PF00173).
3. Confirm whether fallback genome/GFF assets are present.
4. Confirm whether tree QC seed inputs are present.
5. Record all missing assets before interpreting negative domain-detection results.

## Communication constraints

- Treat legacy outputs as provisional unless explicitly validated post-correction.
- Use FastTree wording: SH-like local support values.

