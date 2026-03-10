# CHS Atlas

Date: 2026-03-09

## Purpose

`chs` is a terminal-queryable local atlas for chytrid CHS candidates and
specialized target discovery.

It is designed to remain conservative:

- domain states are `PRESENT`, `ABSENT`, or `NOT_ASSAYED`
- corrected accessory mappings are fixed:
  - MMD -> PF00063
  - DEK -> PF08766
- specialized architectures are highlighted separately from forced class calls
- model provenance is recorded explicitly for every domain call

Current validated atlas state:

- output: `/tmp/chs_atlas_build_hmm_v6_final`
- backend: repo-local HMMER CLI wrappers
- threshold mode: `evalue<=1e-05`
- coverage: 6 monitored domains assayed
- CS1 / PF01644 source: `LOCAL_CUSTOM`

This is a validated 6-domain local/custom HMM-backed atlas. It is not an
official Pfam-complete validation state.

## Core Files

- CLI entry point: `./chs`
- implementation: `./chs_atlas.py`
- database: `atlas.sqlite`
- candidate table: `chs_candidates.tsv`
- domain table: `domain_hits.tsv`
- motif table: `motif_hits.tsv`
- species summary: `species_summary.tsv`
- specialized summary: `specialized_candidates.tsv`
- run metadata: `run_metadata.json`

## Supported Commands

### Build from a local proteome

```bash
PATH="/Users/romanjavorek/chytrid_chs:$PATH" chs build \
  --proteome /Users/romanjavorek/chytrid_chs/sequence-5.fasta \
  --out /tmp/chs_atlas_build_hmm_v6_final
```

Useful options:

- `--taxon "Species name"` overrides FASTA-derived species parsing
- `--hmm-dir /path/to/pfam_hmms` points to canonical or aliased assets
- `--min-length 700` controls motif-only retention when CS2 is not assayed

### Query one species

Detailed rows:

```bash
PATH="/Users/romanjavorek/chytrid_chs:$PATH" chs query \
  --species "Synchytrium endobioticum" \
  --out /tmp/chs_atlas_build_hmm_v6_final
```

Concise summary plus top candidates:

```bash
PATH="/Users/romanjavorek/chytrid_chs:$PATH" chs query \
  --species "Synchytrium endobioticum" \
  --summary \
  --out /tmp/chs_atlas_build_hmm_v6_final
```

Specialized myosin-focused summary:

```bash
PATH="/Users/romanjavorek/chytrid_chs:$PATH" chs query \
  --species "Synchytrium endobioticum" \
  --specialised myosin \
  --summary \
  --out /tmp/chs_atlas_build_hmm_v6_final
```

Useful query options:

- `--top 5` limits the returned rows or summary candidates
- `--json` returns machine-readable JSON

### Export FASTA

```bash
PATH="/Users/romanjavorek/chytrid_chs:$PATH" chs export \
  --species "Synchytrium endobioticum" \
  --fasta \
  --filter 'motor_linked_candidate=1' \
  --out /tmp/chs_atlas_build_hmm_v6_final
```

### Write a species report

```bash
PATH="/Users/romanjavorek/chytrid_chs:$PATH" chs report \
  --species "Synchytrium endobioticum" \
  --markdown /Users/romanjavorek/chytrid_chs/SYNCHYTRIUM_ENDOBIOTICUM_CHS_REPORT.md \
  --export-dir /tmp/chs_atlas_build_hmm_v6_final/species_exports \
  --out /tmp/chs_atlas_build_hmm_v6_final
```

### Summarise the atlas

```bash
PATH="/Users/romanjavorek/chytrid_chs:$PATH" chs map \
  --clade Chytridiomycota \
  --summary \
  --out /tmp/chs_atlas_build_hmm_v6_final
```

### Regenerate atlas-derived phylogeny

```bash
PATH="/Users/romanjavorek/chytrid_chs:$PATH" chs phylogeny \
  --out /tmp/chs_atlas_build_hmm_v6_final
```

This command extracts CS2 regions from the atlas DB, aligns them with MAFFT,
builds FastTree trees, and writes tip metadata tables for downstream plotting.

## Output Model

### Protein-level fields

The atlas exposes:

- sequence metadata
- CHS motif coordinates
- TM estimate and method
- ordered domain architecture
- `chs_class` and `chs_class_explanation`
- `class_call_confidence`
- `class_call_basis`
- `class_call_note`
- specialized flags:
  - `motor_linked_candidate`
  - `mmd_positive`
  - `cytb5_positive`
  - `dek_positive`
  - `cs2_core_positive`
  - `likely_class_iv`
  - `likely_class_v_vii`
  - `unresolved_but_specialized`
- `target_interest_score`
- `target_interest_basis`
- `truncation_warning`
- `evidence_summary`

### Domain-level fields

For each monitored domain, query output and flat exports include:

- state
- score
- E-value
- coordinates
- backend
- threshold mode
- `model_filename`
- `model_source`
- `model_accession`
- `model_is_official_pfam`
- note

### Run-level provenance

`run_metadata.json` records:

- run id
- pipeline version
- input source
- backend used
- threshold mode
- tool versions
- asset manifest with resolved model filenames and sources
- git commit hash when available

## Specialized Target-Discovery Layer

The atlas reports a conservative `target_interest_score`.

What it is:

- a prioritization score for structurally interesting CHS candidates
- based on observed evidence such as CS2 support, accessory domains, motor-link
  evidence, motif support, and unresolved/truncation penalties

What it is not:

- not a druggability score
- not a substitute for biological validation

## SQLite Schema

Implemented tables:

- `runs`
- `species`
- `proteins`
- `domain_hits`
- `motif_hits`
- `ipg_mappings`

`ipg_mappings` remains a placeholder table in the current atlas build.

## Phylogeny Output Layout

`chs phylogeny` writes:

- `raw_cs2_regions/*.fasta`
- `aligned_cs2_regions/*.aligned.fasta`
- `trees/*.fasttree.nwk`
- `tip_metadata/*.tip_metadata.tsv`
- `phylogeny_manifest.tsv`
- `phylogeny_metadata.json`

FastTree support values in these trees must be described as
`SH-like local support values`.

## Model-Source Interpretation

Current validated v6 rerun:

- `CS1N`, `CS2`, `Cyt-b5`, `MMD`, and `DEK` are assayed with
  `LOCAL_CHYTRID_PROFILE` models
- `CS1` is assayed with `LOCAL_CUSTOM`
- no current domain call is backed by an official Pfam `ACC`-tagged model

This means the atlas is now rerunnable across all six monitored domains, but it
should still not be described as full official Pfam validation.
