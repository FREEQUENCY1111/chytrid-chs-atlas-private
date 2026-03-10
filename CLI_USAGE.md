# CLI Usage

Date: 2026-03-09
Validated atlas source: `/tmp/chs_atlas_build_hmm_v6_final`

## Scope

The CHS Atlas CLI is now species-centric for common researcher workflows.
Species matching is case-insensitive, but the atlas preserves the exact species
names stored in `atlas.sqlite`.

If a species name does not match exactly, the CLI returns close matches rather
than guessing.

## Core Commands

### Species lookup

```bash
PATH="/Users/romanjavorek/chytrid_chs:$PATH" chs query \
  --species "Synchytrium endobioticum" \
  --summary \
  --out /tmp/chs_atlas_build_hmm_v6_final
```

Detailed row output with selected fields:

```bash
PATH="/Users/romanjavorek/chytrid_chs:$PATH" chs query \
  --species "synchytrium endobioticum" \
  --fields sequence_id,chs_class,division,domain_architecture,mmd_status,dek_status \
  --out /tmp/chs_atlas_build_hmm_v6_final
```

Example columns:

- `species`
- `chs_class`
- `division`
- `domain_architecture`
- `mmd_status`
- `dek_status`
- `sequence_id`
- `accession`

Advanced stable-identifier filters remain available:

```bash
PATH="/Users/romanjavorek/chytrid_chs:$PATH" chs query \
  --species "Synchytrium endobioticum" \
  --sequence-id TPX48765.1 \
  --out /tmp/chs_atlas_build_hmm_v6_final
```

```bash
PATH="/Users/romanjavorek/chytrid_chs:$PATH" chs query \
  --species "Synchytrium endobioticum" \
  --accession TPX48765 \
  --out /tmp/chs_atlas_build_hmm_v6_final
```

### Specialized CHS discovery

Myosin/MMD-positive candidates:

```bash
PATH="/Users/romanjavorek/chytrid_chs:$PATH" chs special \
  --species "Synchytrium endobioticum" \
  --specialised myosin \
  --out /tmp/chs_atlas_build_hmm_v6_final
```

All specialized candidates for a species:

```bash
PATH="/Users/romanjavorek/chytrid_chs:$PATH" chs special \
  --species "Synchytrium endobioticum" \
  --summary \
  --out /tmp/chs_atlas_build_hmm_v6_final
```

List every CHS candidate for a species:

```bash
PATH="/Users/romanjavorek/chytrid_chs:$PATH" chs list \
  --species "Synchytrium endobioticum" \
  --out /tmp/chs_atlas_build_hmm_v6_final
```

### Discover where a species appears in atlas-derived trees

```bash
PATH="/Users/romanjavorek/chytrid_chs:$PATH" chs where \
  --species "Synchytrium endobioticum" \
  --out /tmp/chs_atlas_build_hmm_v6_final
```

This reports which tree partitions currently contain the species, using the
atlas-derived tip metadata files rather than guessing from class names alone.

### Atlas-wide summaries

Species-grouped summary:

```bash
PATH="/Users/romanjavorek/chytrid_chs:$PATH" chs map \
  --clade Chytridiomycota \
  --group-by species \
  --summary \
  --out /tmp/chs_atlas_build_hmm_v6_final
```

DB-local clade summary from the query command:

```bash
PATH="/Users/romanjavorek/chytrid_chs:$PATH" chs query \
  --clade Chytridiomycota \
  --summary \
  --out /tmp/chs_atlas_build_hmm_v6_final
```

The current `--clade` label is descriptive only; it does not perform an
independent taxonomic filter beyond the local atlas contents.

### FASTA export

Motor-linked candidate export:

```bash
PATH="/Users/romanjavorek/chytrid_chs:$PATH" chs export \
  --species "Synchytrium endobioticum" \
  --filter motor_linked_candidate=1 \
  --fasta \
  --out /tmp/chs_atlas_build_hmm_v6_final
```

MMD-positive export with researcher-friendly alias:

```bash
PATH="/Users/romanjavorek/chytrid_chs:$PATH" chs export \
  --species "Synchytrium endobioticum" \
  --filter mmd_detected=1 \
  --fasta \
  --out /tmp/chs_atlas_build_hmm_v6_final
```

## Notes

- Domain states remain three-state in the atlas evidence model:
  `PRESENT`, `ABSENT`, `NOT_ASSAYED`.
- Do not interpret `NOT_ASSAYED` as `ABSENT`.
- The current atlas is validated as a 6-domain local/custom HMM-backed state.
  It is not an official Pfam-complete validation because `PF01644/CS1` is
  currently `LOCAL_CUSTOM`.
- When FastTree trees are discussed, support must be described as
  `SH-like local support values`.
