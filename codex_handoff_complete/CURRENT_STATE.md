# CURRENT_STATE

## VALIDATED

- authoritative atlas root: `/tmp/chs_atlas_build_hmm_v6_final`
- current endobioticum table, representative, and alignment authority: `/Users/romanjavorek/chytrid_chs/morning_review_package`
- current tree authority: `/Users/romanjavorek/chytrid_chs/figures_clean`
- post-refactor classifier delta context: `/Users/romanjavorek/chytrid_chs/chytrid-chs-atlas-private/output/classifier_validation_20260310`
- verified target-species candidate count: `16`
- current endobioticum interpretation: `canonical I/II/III=5, INTERNAL_PROVISIONAL:IV-like=7, canonical V/VII=2, INTERNAL_PROVISIONAL:V/VII-like=2, Division 3/class VI in endobioticum=0`
- motor-linked candidates: `4`
- Division 1 target-species tips: `5`
- Division 2 target-species tips: `11`
- Division 3 target-species tips: `0`

## AUTHORITATIVE BUT FALLBACK-DEPENDENT

- `/Users/romanjavorek/chytrid_chs/morning_review_package/TABLES/ENDOBIOTICUM_MASTER_TABLE.tsv`
- `/Users/romanjavorek/chytrid_chs/morning_review_package/TABLES/ENDOBIOTICUM_DISPLAY_TABLE.tsv`
- `/Users/romanjavorek/chytrid_chs/primer_selection_package/TABLES/unique_locus_clusters.tsv`
- genome-backed mapping and structure context depend on validated local fallback Synchytrium genome assets because the atlas has no native coordinate rows

## PROVISIONAL

- `TPX41830.1` remains the translation-mismatch caution case
- compact handoff figures are retained for convenience only and are superseded for tree work by `/Users/romanjavorek/chytrid_chs/figures_clean`

## NOT IN SCOPE RIGHT NOW

- broad atlas reruns
- tree rerendering from the compact handoff package
- primer redesign from this compact handoff package

## NEXT ACTIONS

1. Use `/Users/romanjavorek/chytrid_chs/morning_review_package/TABLES/ENDOBIOTICUM_MASTER_TABLE.tsv` for current endobioticum interpretation.
2. Use `/Users/romanjavorek/chytrid_chs/figures_clean` for current IQ-TREE figures, support, and tree captions.
3. Use `/Users/romanjavorek/chytrid_chs/primer_selection_package` for current uniqueness and conventional-PCR planning context.
