# VALIDATION_ROUND1

## Scope

- Validation Round 1 used only local authoritative files.
- No tree reruns, IQ-TREE reruns, classifier reruns, or primer regenerations were performed.
- `figures_clean/` is the current tree authority.
- `morning_review_package/` remains the current authority for endobioticum tables, representatives, and alignments.
- `primer_selection_package/` remains the current authority for uniqueness/clustering and conventional-PCR planning.

## Core checks

- Endobioticum candidate count is `16` in the current master table, current display table, classifier fallback table, morning CDS FASTA, and primer-selection CDS FASTA.
- Division 3 remains explicitly `0` endobioticum tips in the current tree authority.
- Current representatives remain `TPX47488.1, TPX39855.1, TPX48765.1, TPX46496.1, ABK35072.1`.
- Current interpretation remains canonical `I/II/III=5`, `INTERNAL_PROVISIONAL:IV-like=7`, canonical `V/VII=2`, and `INTERNAL_PROVISIONAL:V/VII-like=2`.
- `TPX41830.1` caution remains preserved in the current authoritative outputs.

## Round 1 outcome

- Pre-fix discrepancies recorded: `3`
- Discrepancies resolved in Round 1: `3`
- Remaining discrepancies after fixes: `0`

## Remaining internal risks

- No remaining critical discrepancies were left unresolved.

## Authority map note

- The final current/fallback/superseded path decisions are written in `FINAL_AUTHORITY_MAP.tsv`.
- Compact handoff files were patched only where approved; other stale tree-facing files remain retained for history and are now explicitly superseded by `figures_clean/` in this validation round.
