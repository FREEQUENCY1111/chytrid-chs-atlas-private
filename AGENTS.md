# AGENTS.md — Chytrid CHS Pipeline

## Mission
Maintain and improve this chytrid fungal chitin synthase (CHS) analysis pipeline while preserving scientific accuracy.

The pipeline analyzes CHS proteins from chytrid fungi through:

1. Quality control filtering
2. Domain architecture detection
3. CHS class assignment
4. Phylogenetic reconstruction
5. Genomic coordinate integration

AI agents working in this repository must preserve the distinction between **validated results**, **code implementations**, and **planned work**.

---

## Ground Truth

Validated facts:

- Accessory domain mappings corrected in code
  - MMD → PF00063
  - DEK → PF08766

Previous incorrect mappings:

- PF11700
- PF08310

Dataset statistics:

- 1,410 input sequences
- 1,345 sequences passed QC
- Current phylogenetic trees contain 991 sequences
- 354 sequences remain unclassified

Phylogeny terminology:

FastTree support values must be described as:

**SH-like local support values**

Never describe them as bootstrap values.

---

## Output Status

Existing output tables and trees may predate the corrected HMM-backed rerun.

Unless explicitly verified otherwise, treat outputs as **provisional artifacts**.

---

## Key Files

Core pipeline:

- `comprehensive_chs_pipeline_fixed.py`

Visualization:

- `comprehensive_chs_analysis_enhanced_viz.R`

NCBI integration:

- `ncbi_protein_ipg_mapper.py`
- `integrate_ncbi_metadata.py`

Documentation:

- `PROJECT_CONTEXT.md`
- `CODEX_TASKS.md`
- `METHODS.md`

---

## Pipeline Phases

### Phase 1 — QC
- length filtering
- CS2 detection

### Phase 2 — Metadata
- isoform grouping
- strain parsing

### Phase 3 — Domain Architecture

Domains of interest:

- CS1N PF08407
- CS1 PF01644
- CS2 PF03142
- Cyt-b5 PF00173
- MMD PF00063
- DEK PF08766

### Phase 4 — Phylogeny

- MAFFT alignment
- FastTree inference
- R visualization with ggtree

### Phase 5 — Genomic Integration

- NCBI IPG mapping
- metadata merge

---

## HMM Asset Requirements

Required Pfam profiles:

- PF00063
- PF08766
- PF08407
- PF01644
- PF03142
- PF00173

If assets are missing:

- Do not fabricate domain calls
- Do not rely on weak heuristics
- Clearly report the missing assets

If a Pfam library exists locally, extract models with:


Do not use `hmmsearch` to extract HMM models.

---

## Operational Rules

Agents must:

- verify the repository structure before editing code
- read PROJECT_CONTEXT.md and CODEX_TASKS.md before acting
- preserve backward compatibility in output formats where possible
- avoid overstating validation
- clearly document any changes

Agents must NOT:

- claim full HMM validation unless rerun results exist
- claim all sequences are phylogenetically placed
- describe FastTree support as bootstrap

---

## Priority Workflow

1. Verify repository structure
2. Audit domain detection runtime path
3. Verify HMM asset availability
4. Activate corrected HMM domain detection
5. Rerun classification pipeline if assets are available
6. Regenerate phylogenetic trees
7. Integrate NCBI coordinate metadata
8. Update documentation

---

## Deliverables

When major work is performed, update or create:

- EXECUTION_SUMMARY.md
- VALIDATION_NOTES.md
- HMM_ASSET_REQUIREMENTS.md
- RERUN_COMMANDS.md

These files should describe:

- what was verified
- what was changed
- what remains blocked
