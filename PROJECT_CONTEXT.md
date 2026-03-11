# Chytrid CHS Analysis Pipeline - Project Context for Codex

## 2026-03-11 Supersession Note

This file is retained as historical project context, not as the sole current
authority source.

Current local authority now lives in:

- `validation_round1/VALIDATION_ROUND1.md`
- `figures_clean/`
- `morning_review_package/`
- `primer_selection_package/`
- `chytrid-chs-atlas-private/output/classifier_validation_20260310/`

Use `AUTHORITY_MAP_REFRESH.md` and `CURRENT_LOCAL_AUDIT.md` first when working
from the current local repo state.

## Repository Overview

This repository contains a computational pipeline for phylogenetic analysis of chitin synthase (CHS) proteins from chytrid fungi. The pipeline processes protein sequences through quality control, domain architecture detection, CHS class assignment, phylogenetic reconstruction, and genomic coordinate integration.

**⚠️ Critical Handoff Note:** Existing output tables should be treated as provisional unless explicitly labeled as generated after the corrected HMM rerun.

## Current Ground-Truth State

### ✅ VALIDATED Results
- **Input processed:** 1,345 sequences passed quality control (≥700 aa)
- **Phylogenetic trees generated:** 991 sequences successfully placed in trees
- **Tree method:** FastTree approximate maximum likelihood with SH-like local support values
- **Sequences remaining:** 354 sequences currently unclassified
- **QC rejection:** 65 sequences failed length filtering

### 🔧 CODE IMPLEMENTED BUT NOT RERUN
**Critical Domain Mapping Bug Fixed in Code:**
```python
# CORRECTED mappings in comprehensive_chs_pipeline_fixed.py:
'MMD': 'pfam00063.hmm',      # Myosin head domain (PF00063) - FIXED
'DEK': 'pfam08766.hmm',      # DEK C-terminal domain (PF08766) - FIXED

# Previous INCORRECT mappings:
'MMD': 'pfam11700.hmm',      # PF11700 = Atg22-like family (WRONG)
'DEK': 'pfam08310.hmm',      # PF08310 = LGFP repeat family (WRONG)
```

**Status:** Code corrected but pipeline has NOT been rerun with fixed mappings. Existing domain detection outputs reflect pre-correction mappings and may misclassify Class V/VII sequences.

**Additional Code-Ready Components:**
- HMM-first detection framework implemented
- Conservative fallback logic for missing HMM assets
- Enhanced classification logic for Class V/VII sequences
- NCBI integration scripts functional

### 📋 PLANNED / IN PROGRESS
- **NCBI coordinate mapping:** IPG mapping in progress but not fully integrated
- **Full six-domain HMM rerun:** Pending HMM asset acquisition
- **Reclassification analysis:** Expected reduction in unclassified sequences
- **Updated trees/figures:** Post-rerun visualization regeneration

## Pipeline Architecture

### Phase 1: Quality Control
- Length filtering (≥700 amino acids)
- CS2 domain detection for CHS validation
- Rejection logging with detailed reasons

### Phase 2: Metadata Processing
- Sequence header parsing for species/strain information
- Isoform identification and grouping
- Taxonomic assignment validation

### Phase 3: Domain Architecture Detection
**Target Domains:**
- CS1N (N-terminal): PF08407
- CS1 (Catalytic): PF01644
- CS2 (C-terminal): PF03142
- Cyt-b5 (Cytochrome b5): PF00173
- MMD (Myosin motor): PF00063 *(corrected in code)*
- DEK (DEK C-terminal): PF08766 *(corrected in code)*

**Detection Strategy:**
- HMM-first approach with HMMER 3.4
- Conservative E-value threshold: ≤1×10⁻⁵
- Pattern-based fallback for missing HMM profiles
- Scientific safeguards prevent unreliable classification

### Phase 4: Phylogenetic Analysis
- **Alignment:** MAFFT version 7.450 with auto parameter selection
- **Tree inference:** FastTree 2.1.10 (approximate maximum likelihood)
- **Support estimation:** SH-like local support values (NOT bootstrap)
- **Model:** WAG amino acid substitution with gamma-distributed rates

### Phase 5: Genomic Integration
- NCBI IPG (Identical Protein Groups) coordinate mapping
- Rate-limited API access (0.5s delays)
- Taxonomic validation against NCBI records

## Key Source Files

### Core Pipeline Scripts
- **`comprehensive_chs_pipeline_fixed.py`** - Main pipeline with corrected domain mappings. Contains HMM-first detection framework and conservative fallback logic. Key methods for Codex review: `_run_enhanced_domain_detection()`, `_hmm_search_domain()`, `_check_hmm_assets()`.

- **`comprehensive_chs_analysis_enhanced_viz.R`** - Tree visualization using ggtree. Generates publication-quality phylogenetic figures with domain architecture annotations. Outputs PDF/PNG formats.

- **`ncbi_protein_ipg_mapper.py`** - NCBI coordinate integration via IPG database. Implements rate-limited API access and handles versioned accessions. Currently executing but not fully integrated.

- **`integrate_ncbi_metadata.py`** - Data merging and validation for genomic coordinates. Performs species name consistency checking and coordinate quality assessment.

### Current Output Structure
```
chs_analysis_output/
├── phase1_qc/
│   ├── length_filtered.fasta       # 1,345 sequences passed QC
│   └── rejection_report.csv        # 65 sequences rejected
├── phase2_isoforms/
│   └── master_metadata_table.csv   # Species/strain annotations
├── phase3_domains/
│   └── comprehensive_domain_table.csv  # ⚠️ PROVISIONAL - uses old mappings
└── phase4_trees/
    ├── division_*_tree.nwk         # Phylogenetic trees (991 sequences)
    └── division_*_enhanced.pdf     # Tree visualizations
```

## Critical Missing Assets

**Required HMM Profiles (5 of 6 missing):**
```
❌ pfam00063.hmm (MMD/Myosin) - BLOCKING for Class V/VII detection
❌ pfam08766.hmm (DEK_C) - BLOCKING for Class V/VII detection
❌ pfam08407.hmm (CS1N) - Important for Class I/II/III detection
❌ pfam01644.hmm (CS1) - Important for Class I/II/III detection
❌ pfam03142.hmm (CS2) - Core domain (currently using patterns)
✅ PF00173*.hmm (Cyt-b5) - Available (4 variants)
```

## Known Limitations

### 🚨 Critical Domain Detection Issues
- **Existing domain results use incorrect Pfam mappings**
- **Current Class V/VII assignments likely underestimated or wrong**
- **354 unclassified sequences may be reclassifiable after HMM rerun**
- **CS1 domain shows 0 detections (suspicious, needs HMM validation)**

### ⚠️ Output Data Caveats
- **FastTree support values are SH-like local support values, not bootstrap values**
- **NCBI IPG mappings may be one-to-many or absent for some proteins**
- **Existing output tables should be treated as provisional unless explicitly labeled as post-rerun**

## CHS Classification Scheme

- **Class I/II/III:** CS1N and/or CS1 domains with CS2
- **Class IV:** CS2 + Cytochrome b5, lacking myosin domains
- **Class V/VII:** Complete accessory complement (MMD + DEK + Cyt-b5) with CS2
- **Class VI:** CS2 only, lacking accessory domains
- **Unclassified:** Unusual combinations not fitting standard classes

## Dependencies

### Required Software
```
Python 3.9+
  - biopython >= 1.78
  - pandas >= 1.3.0
  - requests >= 2.25.0

HMMER >= 3.3.2
MAFFT >= 7.450
FastTree >= 2.1.10

R >= 4.2.0
  - ggtree >= 3.0.0
  - ggplot2 >= 3.3.0
```

## Current Status Summary

### ✅ Code-Corrected and Partially Validated
- Quality control pipeline (1,345 sequences processed)
- Metadata extraction and isoform detection
- Phylogenetic reconstruction workflow (current trees cover 991 sequences)
- Tree visualization framework
- NCBI integration scripts (functional, in progress)

### 🔧 Code-Ready but Requires Asset Procurement and Execution
- Corrected domain detection mappings (in code, not executed)
- HMM-first detection framework with safeguards
- Enhanced classification logic for Class V/VII sequences
- Complete six-domain HMM-backed validation

### 📋 Planned Extensions
- Expanded validation dataset (10-20 manually curated sequences)
- Gene synteny analysis using coordinate data
- Positive selection analysis on catalytic domains
- Docker containerization for reproducible deployment

## Important Terminology for Codex

- **Support Values:** Use "SH-like local support" (FastTree implementation), NOT "bootstrap"
- **Domain Detection:** Specify "HMM-based" vs "pattern-based" methods used
- **Tree Inference:** "Approximate maximum likelihood" (FastTree method)
- **Classification Status:** Distinguish "provisional" vs "validated" classes
- **Pipeline State:** "Code-corrected" not "production-ready"

This context provides Codex with an accurate foundation for safe development continuation without overstating current completion status.
