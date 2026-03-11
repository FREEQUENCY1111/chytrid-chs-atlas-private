# Reference Gene Plan

This is a planning file, not a validated normalization claim. The current package is CHS-centric, so these candidates are gene-family recommendations for later mining and empirical stability testing in the same biological system.

## TEF1 / EF1-alpha
- Why consider it: Common fungal translation elongation factor target with strong prior use in pathogen RT-qPCR panels.
- Why it still needs validation here: Still needs isolate- and infection-stage stability testing in Synchytrium endobioticum.
- Validation priority: `HIGH`

## RPL13 or closely related 60S ribosomal protein
- Why consider it: Ribosomal proteins are frequently stable in fungal expression studies and usually amplify cleanly.
- Why it still needs validation here: Ribosome-associated genes can still shift with growth phase, so validation is mandatory.
- Validation priority: `HIGH`

## RPS18 or closely related 40S ribosomal protein
- Why consider it: Small-subunit ribosomal proteins are a standard parallel option when TEF1 is unstable.
- Why it still needs validation here: Needs direct Ct stability testing against infection stage and host background.
- Validation priority: `HIGH`

## Beta-tubulin
- Why consider it: Widely used structural candidate with many validated fungal assays in the literature.
- Why it still needs validation here: Cytoskeletal remodeling can alter expression, so do not assume stability without testing.
- Validation priority: `MEDIUM`

## Ubiquitin-conjugating / ubiquitin-related gene
- Why consider it: Often compact and assay-friendly, with moderate stability in many fungi.
- Why it still needs validation here: Stress and protein-turnover responses can move ubiquitin-related transcripts.
- Validation priority: `MEDIUM`

## Alpha-tubulin
- Why consider it: Useful backup structural reference if beta-tubulin performs poorly.
- Why it still needs validation here: Tubulin family members can be stage regulated; must be validated as a backup, not assumed.
- Validation priority: `MEDIUM`

## Actin
- Why consider it: Classic candidate that remains worth screening because assays are easy to build.
- Why it still needs validation here: Actin is frequently unstable during morphogenesis or host interaction, so treat as a low-priority candidate only.
- Validation priority: `LOW`

## GAPDH
- Why consider it: Common housekeeping candidate and easy to assay if transcriptome data are available later.
- Why it still needs validation here: Central carbon metabolism can shift strongly in infection assays; keep as exploratory only.
- Validation priority: `LOW`
