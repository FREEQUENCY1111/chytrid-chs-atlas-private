# Codex Development Tasks - Chytrid CHS Pipeline

## 2026-03-11 Supersession Note

This file is retained as a historical task ledger from older pipeline phases.
It predates the current validated local authority chain.

Before using any task list here, check:

- `CURRENT_LOCAL_AUDIT.md`
- `AUTHORITY_MAP_REFRESH.md`
- `validation_round1/VALIDATION_ROUND1.md`
- `figures_clean/TREE_CONTEXT_NOTES.md`
- `morning_review_package/START_HERE.md`

Do not use this file alone to infer the current post-refactor endobioticum
state.

## Priority Task Overview

This document outlines specific tasks for Codex to audit, refactor, and extend the chytrid CHS analysis pipeline. Tasks are ordered by critical dependencies and scientific impact.

**⚠️ Important:** Existing output tables should be treated as provisional unless explicitly labeled as generated after the corrected HMM rerun.

## 🚨 CRITICAL PRIORITY (Execute in Order)

### Task 1: Acquire/Organize Required Pfam HMM Assets
**Status:** BLOCKING - Required for accurate domain detection
**Why it matters:** 5 of 6 HMM profiles missing; current domain results use incorrect mappings

**Action Required:**
```bash
# Download Pfam database
wget ftp://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz
gunzip Pfam-A.hmm.gz

# Extract individual domain profiles
hmmfetch Pfam-A.hmm PF00063 > pfam00063.hmm  # MMD (Myosin) - CRITICAL
hmmfetch Pfam-A.hmm PF08766 > pfam08766.hmm  # DEK C-terminal - CRITICAL
hmmfetch Pfam-A.hmm PF08407 > pfam08407.hmm  # CS1N
hmmfetch Pfam-A.hmm PF01644 > pfam01644.hmm  # CS1
hmmfetch Pfam-A.hmm PF03142 > pfam03142.hmm  # CS2
```

**Success Criteria:** All 6 HMM profiles present and functional
**Risk:** Class V/VII detection impossible without PF00063 and PF08766

### Task 2: Validate Active HMM Runtime Path
**Status:** CRITICAL - Verify HMM-first detection works
**Files to inspect:** `comprehensive_chs_pipeline_fixed.py`

**Key methods to audit:**
- `_run_enhanced_domain_detection()` - HMM-first logic implementation
- `_hmm_search_domain()` - HMMER execution wrapper
- `_check_hmm_assets()` - Asset validation before processing

**Validation Requirements:**
- Confirm E-value threshold (1e-5) correctly applied
- Verify HMM results take precedence over pattern fallbacks
- Test behavior when HMM files missing vs present
- Validate conservative fallback logic for critical domains (MMD, DEK)

**Success Criteria:** HMM-first detection confirmed functional
**Caveat:** FastTree support values are SH-like local support values, not bootstrap values

### Task 3: Rerun Corrected Domain Detection
**Status:** CRITICAL - Current domain results use incorrect mappings
**Files to execute:** `comprehensive_chs_pipeline_fixed.py`

**Command:**
```bash
python3 comprehensive_chs_pipeline_fixed.py sequence-5.fasta \
    --output chs_analysis_rerun \
    --hmm_dir . \
    --allow_legacy_heuristics=false
```

**Expected Changes:**
- Accurate Class V/VII detection using PF00063 (Myosin) and PF08766 (DEK_C)
- Potential reclassification of sequences currently in 354 unclassified
- CS1 domain detection validation (currently suspicious 0 detected)
- Reduction in unclassified sequences

**Success Criteria:** Biologically meaningful Class V/VII counts (expect >0)
**Risk:** Current 354 unclassified may indicate systematic domain detection issues

### Task 4: Recompute CHS Class Assignments
**Status:** HIGH - Validate classification logic with corrected domains
**Files to inspect:** Classification logic in `comprehensive_chs_pipeline_fixed.py`

**Review focus:**
```python
# Verify classification criteria implementation:
if mmd_present and dek_present and cytb5_present and cs2_present:
    chs_class = 'V/VII'
elif mmd_present and cs2_present and not dek_present:
    chs_class = 'V/VII-like'
# ... etc
```

**Test Cases Required:**
- Class V/VII: Complete accessory domain complement
- Class IV: CS2 + Cyt-b5, no myosin domains
- Class VI: CS2 only
- Edge cases: Unusual domain combinations

**Success Criteria:** Classification logic matches biological expectations
**Caveat:** Previous class distributions should be considered provisional

### Task 5: Regenerate Trees and Figures
**Status:** HIGH - Update phylogenetic analysis with corrected classifications
**Files to inspect:** `comprehensive_chs_analysis_enhanced_viz.R`

**Requirements:**
- Maintain coverage of 991+ sequences in trees
- Correctly interpret SH-like local support values (NOT bootstrap)
- Update domain architecture annotations
- Validate division-based tree splitting logic

**Expected Outputs:**
- Updated Newick trees with corrected classifications
- Publication-quality visualizations with proper support value interpretation
- Tree quality metrics and validation

**Success Criteria:** Trees reflect corrected domain architectures
**Risk:** Classification changes may alter tree structure

### Task 6: Complete NCBI IPG Integration
**Status:** HIGH - Code implemented, execution in progress
**Files to monitor:** `ncbi_protein_ipg_mapper.py`, `integrate_ncbi_metadata.py`

**Tasks:**
1. Monitor NCBI mapping completion status
2. Validate coordinate integration results
3. Generate enhanced metadata with genomic context
4. Create validation report for success rates

**Expected Deliverables:**
- `enhanced_master_metadata.csv` with coordinates
- Integration validation report with success metrics
- Species name consistency analysis

**Success Criteria:** 60-80% coordinate mapping rate
**Caveat:** NCBI IPG mappings may be one-to-many or absent for some proteins

### Task 7: Reassess Unclassified Sequences
**Status:** MEDIUM - Analyze impact of corrected domain detection
**Goal:** Reduce unclassified count from current 354 sequences

**Analysis Required:**
- Compare pre/post correction classification results
- Document sequences that change classification
- Identify remaining unclassified sequences and reasons
- Assess biological plausibility of new classifications

**Success Criteria:** Meaningful reduction in unclassified sequences
**Documentation:** Clear change tracking for transparency

### Task 8: Update Documentation/Results After Rerun
**Status:** MEDIUM - Ensure all documentation reflects corrected state

**Files to update:**
- Results summaries with corrected statistics
- Methods descriptions with validated domain mappings
- Classification distributions (provisional → validated)
- Tree interpretation guidelines

**Key Updates:**
- Replace provisional class distributions with validated results
- Document domain detection method validation
- Update support value interpretation guidelines
- Confirm reproducibility instructions

**Success Criteria:** Documentation matches validated pipeline state

## 🔍 AUDIT CHECKLIST

### Pre-Rerun Validation
- [ ] All 6 HMM profiles acquired and functional
- [ ] HMM-first detection logic verified in code
- [ ] Asset checking mechanism tested
- [ ] Conservative fallback behavior confirmed

### Post-Rerun Validation
- [ ] Domain detection results biologically plausible
- [ ] Class V/VII sequences detected (expect >0)
- [ ] CS1 domain detection resolved (currently 0)
- [ ] Unclassified sequences reduced from 354

### Scientific Accuracy
- [ ] SH-like support values correctly described (not bootstrap)
- [ ] Domain mappings biologically validated (PF00063, PF08766)
- [ ] Classification scheme matches literature
- [ ] NCBI mapping limitations acknowledged

### Output Quality
- [ ] New results explicitly labeled as post-correction
- [ ] Provisional outputs clearly marked
- [ ] Change documentation comprehensive
- [ ] Reproducibility confirmed

## ⚠️ CRITICAL WARNINGS FOR CODEX

### Do NOT Assume
- Current domain detection results are accurate (use old mappings)
- All 1,345 sequences are correctly classified (354 unclassified)
- Complete HMM validation exists (5 of 6 profiles missing)
- Bootstrap support exists (FastTree uses SH-like support)

### Always Verify
- HMM file availability before claiming HMM-based detection
- Actual reclassification impact after rerun
- NCBI mapping success rates and limitations
- Support value interpretation methodology

### Required Cautions
- Existing output tables should be treated as provisional
- FastTree support values are SH-like local support, not bootstrap
- NCBI IPG mappings may be one-to-many or absent
- Current 354 unclassified sequences indicate detection limitations

This task prioritization ensures systematic validation of the corrected pipeline while maintaining scientific accuracy and transparency about current limitations.
