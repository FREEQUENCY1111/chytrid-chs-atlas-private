# CURRENT_STATE

## VALIDATED

- authoritative atlas root: `/tmp/chs_atlas_build_hmm_v6_final`
- authoritative downstream checkpoint package: `/Users/romanjavorek/chytrid_chs/tonights_primer_ready_deliverables`
- verified target-species candidate count: `16`
- verified class distribution: `I/II/III=5`, `IV=7`, `V/VII=2`, `V/VII-like=2`, `VI=0`
- motor-linked candidates: `4`
- Division 1 target-species tips: `5`
- Division 2 target-species tips: `11`
- Division 3 target-species tips: `0`
- the three highlighted division figures exist and Division 3 explicitly documents target-species absence
- the endobioticum-only tree is present as a retained current-session subset tree

## AUTHORITATIVE BUT FALLBACK-DEPENDENT

- `TABLES/CANDIDATE_TO_GENOME_MAPPING.tsv`
- `TABLES/GENE_STRUCTURE_TABLE.tsv`
- `TABLES/SUPERVISOR_SUMMARY.md`
- these files are the current best downstream outputs, but they depend on fallback local `Synchytrium endobioticum` genome assets because the authoritative atlas has no coordinate rows

## PROVISIONAL

- mapping/gene structure caveat candidate: `TPX41830.1`
- `TABLES/ENDOBIOTICUM_DISPLAY_TABLE.tsv` is a compact derived convenience table, not the primary technical authority
- the retained endobioticum-only tree is current-session and useful, but it is not part of the synced checkpoint package

## NOT IN SCOPE RIGHT NOW

- rerunning the atlas or large downstream analyses
- reinterpretation of stale repo-wide legacy outputs
- primer optimization or new ordering claims

## NEXT ACTIONS

1. Work from `TABLES/ENDOBIOTICUM_MASTER_TABLE.tsv` and `TABLES/SUPERVISOR_SUMMARY.md`, not old repo summaries.
2. If a task depends on mapping certainty, inspect `TABLES/CANDIDATE_TO_GENOME_MAPPING.tsv` and the fallback caveats before making stronger claims.
3. Use `FIGURES/division2_highlight_endobioticum.png` plus the master table as the main supervisor review entry point.
