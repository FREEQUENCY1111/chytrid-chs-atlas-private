# Figure QC

## Render status

- `division1_full_qc.pdf/.png` and `division1_presentation.pdf/.png` exist.
- `division2_full_qc.pdf/.png` and `division2_presentation.pdf/.png` exist.
- `division3_full_qc.pdf/.png` and `division3_presentation.pdf/.png` exist.
- `endobioticum_only_full_qc.pdf/.png` and `endobioticum_only_presentation.pdf/.png` exist.
- `division1_presentation_pruned.pdf/.png`, `division2_presentation_pruned.pdf/.png`, and `division3_presentation_pruned.pdf/.png` exist.
- No `endobioticum_only_presentation_pruned` file was written because no endobioticum-only tip was eligible for presentation-only pruning.

## Labeling and emphasis

- All accession labels are drawn for all tree tips.
- Non-endobioticum tips use small dark labels without color-coding by clade or class.
- Only `Synchytrium endobioticum` is highlighted strongly.
- Selected endobioticum representatives remain the easiest focal accessions to spot.
- No legends are drawn in the figure body.

## Support display

- QC trees use the IQ-TREE-supported topology and show the full available internal `SH-aLRT/UFBoot` labeling.
- Presentation trees keep the same topology but suppress low-value support labels for readability.
- The figure text does not describe these values generically as bootstrap.

## Biological consistency checks

- Division 1 still contains the five endobioticum Division 1 candidates.
- Division 2 still contains the eleven endobioticum Division 2 candidates.
- Division 3 explicitly contains zero `Synchytrium endobioticum` tips.
- The endobioticum-only tree retains all 16 focal accessions.
- No figure text presents the seven endobioticum `IV-like` sequences as canonical class IV.

## Long-branch handling

- Full QC trees remain the authoritative, taxon-complete figures.
- Pruned presentation trees, when present, remove only documented non-focal long-branch outliers.
- `ABK35072.1` is treated as an intentional Division 3 comparator and is not silently pruned.
- `KAJ3330707.1` is also retained in Division 3 because it is a divergent but still interpretable sequence, not a pruning-only artifact.
- The exact keep/remove calls are recorded in `/Users/romanjavorek/chytrid_chs/trees_qc/long_branch_audit.tsv` and `/Users/romanjavorek/chytrid_chs/trees_qc/long_branch_decisions.tsv`.
