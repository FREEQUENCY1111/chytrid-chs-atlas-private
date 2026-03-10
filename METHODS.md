# Methods: Provenance-Rich Conservative Analysis of Chytrid CHS Candidates

## Scope and Status

This repository contains a chytrid chitin synthase (CHS) analysis workflow and
a terminal-queryable CHS atlas. Corrected accessory-domain mappings are fixed
in the active code:

- MMD -> PF00063
- DEK -> PF08766

Existing tables, trees, and figures should be treated as provisional unless
they can be tied directly to a corrected rerun with operational HMM-backed
domain detection.

## Sequence Inputs

Project documentation records an initial set of 1,410 protein sequences and
1,345 sequences retained after QC. Those values remain part of the project
record, but they were not freshly recomputed from the legacy pipeline here.

For the atlas, local proteome FASTA files are parsed directly and screened
without requiring BioPython in the CLI runtime.

## Analysis States

Three distinct states now need to be separated in reporting:

1. Conservative pre-HMM atlas state
   - candidate retention only
   - classes unresolved
2. 5-domain local/chytrid HMM-backed atlas state (`v5`)
   - CS1 remained `NOT_ASSAYED`
   - `I/II/III` compatibility labels remained provisional
3. 6-domain local/custom HMM-backed atlas state (`v6`)
   - CS1 is now assayed with a documented `LOCAL_CUSTOM` model
   - `VI` can now be assigned when CS1 is assayed absent

An official Pfam-complete state is still pending because the current `PF01644`
model is local custom rather than an official Pfam extraction.

## Domain Detection

### Monitored domains

The workflow monitors six domains relevant to chytrid CHS architecture:

- CS1N / PF08407
- CS1 / PF01644
- CS2 / PF03142
- Cyt-b5 / PF00173
- MMD / PF00063
- DEK / PF08766

### Three-state evidence model

Each domain is recorded as:

- `PRESENT`
- `ABSENT`
- `NOT_ASSAYED`

`NOT_ASSAYED` is used when the search was not performed or could not be
performed because required assets or software were unavailable. This state is
not interchangeable with `ABSENT`.

### HMM execution policy

The atlas supports three domain-search modes:

1. CLI HMMER mode
2. PyHMMER mode
3. disabled mode

If a model contains GA cutoffs, GA thresholds are preferred. Otherwise a
conservative fallback E-value threshold is used and recorded per run.

In the current validated rerun, HMMER CLI 3.4 is used through repo-local
wrappers in `hmmer_bin/`.

### Current model sources

Validated current model sources:

- PF08407 via `cs1n_chytrid.hmm` (`LOCAL_CHYTRID_PROFILE`)
- PF03142 via `cs2_chytrid.hmm` (`LOCAL_CHYTRID_PROFILE`)
- PF00173 via `cytb5_chytrid.hmm` (`LOCAL_CHYTRID_PROFILE`)
- PF00063 via `mmd_chytrid.hmm` (`LOCAL_CHYTRID_PROFILE`)
- PF08766 via `dek_chytrid.hmm` (`LOCAL_CHYTRID_PROFILE`)
- PF01644 via `pfam01644.hmm` (`LOCAL_CUSTOM`)

No current domain call should be described as official Pfam-backed unless the
asset carries the expected Pfam `ACC` value.

### Local custom CS1 completion

The current `PF01644` completion path is a reproducible local custom model,
built from:

- positive seed source:
  `chs_classifier/reference/div1_ref_sequences.fasta`
- archived coordinate source:
  `output/rpsblast_results.txt` `pfam01644` hits
- seed count: `65`

Conservative validation against the repo reference sets yielded:

- Division 1 hits: `65 / 65`
- Division 2 hits: `0 / 63`
- Division 3 hits: `2 / 66`

This improves classification coverage, but it does not justify describing the
current state as full official Pfam validation.

### Model provenance tracking

Each domain call records:

- backend
- threshold mode
- model filename
- model source
- model accession when available
- whether the model is official Pfam
- score, E-value, and coordinates

## Motif Validation

Candidate proteins are scanned for three conserved CHS-associated motifs:

- `QXXEY`
- `EDRXL`
- `QXRRW`

Motif presence is used:

- as a conservative fallback retention signal when CS2 cannot be assayed
- as a warning layer for possible truncation or unusual assemblies

In the validated v6 rerun, candidate retention is driven primarily by
`CS2 = PRESENT`; motif-only retention remains a fallback mode.

## Classification Logic

Class assignment is evidence-first and conservative:

- `I/II/III` requires CS2 with CS1N and/or CS1 support
- `IV` requires CS2 and Cyt-b5 present with MMD and DEK assayed absent
- `V/VII` requires CS2, Cyt-b5, MMD, and DEK present
- `V/VII-like` is used for a specialized accessory complement with one assayed
  accessory-domain absence
- `VI` requires CS2 present with the monitored alternative domains assayed absent
- `Unclassified` is retained when the evidence does not satisfy a fully
  supported rule

The atlas also records:

- `class_call_confidence`
- `class_call_basis`
- `class_call_note`

This is now particularly important for `I/II/III` interpretation: the current
v6 run supports these calls with a local custom CS1 model, but that is still a
different evidentiary state from official Pfam-backed validation.

## Specialized CHS Interpretation

Specialized architectures are surfaced through separate flags rather than by
forcing risky class calls. Reported flags include:

- `motor_linked_candidate`
- `mmd_positive`
- `cytb5_positive`
- `dek_positive`
- `cs2_core_positive`
- `likely_class_iv`
- `likely_class_v_vii`
- `unresolved_but_specialized`

Potential myosin-linked CHSs are summarized using:

- MMD state
- DEK state
- motor-linked candidate state
- a lightweight motor-signature summary (`motif_supported`,
  `degenerate_mmd_like`, `absent`, `not_assayed`)

PF00063 presence alone is not interpreted as proof of a functional motor domain.

## Target-Interest Prioritization

The atlas reports a conservative `target_interest_score` for ranking
structurally interesting candidates. This score is based on observed evidence
such as:

- CS2 core support
- accessory-domain support
- motor-link evidence
- motif support
- unresolved penalties
- truncation-warning penalties

It is a prioritization aid only and should not be described as a druggability
metric.

## Phylogenetic Reconstruction

The legacy repo tree artifacts remain provisional unless tied directly to a
corrected rerun.

In the current pass, atlas-derived phylogeny was regenerated from the final v6
atlas by:

1. extracting CS2 regions from the atlas database
2. aligning each class partition with MAFFT
3. building class-partition trees with FastTree
4. writing per-tip metadata tables for downstream plotting

Current atlas-derived tree outputs are stored under:

- `/tmp/chs_atlas_build_hmm_v6_final/atlas_phylogeny_run_20260309T150144Z_5c0319db`

FastTree node labels in these trees must be described as
`SH-like local support values`, not as bootstrap support.

## Reproducibility

Atlas runs write machine-readable provenance including:

- run id
- pipeline version
- input source
- HMM mode
- threshold mode
- tool versions
- asset manifest with resolved model filenames and sources
- git commit hash when available

If the repository is not a Git checkout, the git commit field is left
unavailable rather than guessed.

## Current Validated Rerun State

Validated atlas output for this pass:

- output: `/tmp/chs_atlas_build_hmm_v6_final`
- run id: `run_20260309T150144Z_5c0319db`
- backend: `cli_hmmer`
- threshold mode: `evalue<=1e-05`
- candidates: `1344`

Validated class distribution:

- `I/II/III`: `493`
- `IV`: `340`
- `V/VII`: `262`
- `VI`: `158`
- `V/VII-like`: `48`
- `Unclassified`: `43`

These numbers are appropriate for the current 6-domain local/custom HMM-backed
rerun state. They should not be described as full official Pfam-complete
validation until `PF01644` is replaced or confirmed by an official Pfam model
and the rerun is repeated.
