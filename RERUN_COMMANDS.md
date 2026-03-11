# Rerun Commands

Date: 2026-03-09

## 2026-03-10 Tree Support Commands

Authoritative alignment preparation and IQ-TREE rerun helpers:

```bash
chmod +x /Users/romanjavorek/chytrid_chs/scripts/rebuild_iqtree_chs_trees.sh
chmod +x /Users/romanjavorek/chytrid_chs/scripts/prepare_iqtree_start_tree.R
chmod +x /Users/romanjavorek/chytrid_chs/scripts/render_iqtree_chs_trees.R
```

Validated direct IQ-TREE command pattern used in this pass:

```bash
conda run -n bioinfo iqtree \
  -s /Users/romanjavorek/chytrid_chs/trees_qc/inputs/<partition>.aligned.fasta \
  -t /Users/romanjavorek/chytrid_chs/trees_qc/<partition>_iqtree.treefile \
  --seqtype AA \
  -m <best_model> \
  --ninit 10 \
  --ntop 5 \
  --nstop 20 \
  --nmax 60 \
  -alrt 1000 \
  -B 1000 \
  -bnni \
  -T <threads> \
  --seed 20260310 \
  --prefix /Users/romanjavorek/chytrid_chs/trees_qc/<partition>_iqtree \
  --redo
```

Completed examples:

```bash
conda run -n bioinfo iqtree \
  -s /Users/romanjavorek/chytrid_chs/trees_qc/inputs/endobioticum_only.aligned.fasta \
  --seqtype AA \
  -m MFP \
  -mset LG,WAG,JTT,VT,Blosum62,Dayhoff \
  -mrate G4,I+G4,R4 \
  --ninit 20 \
  --ntop 10 \
  --nstop 50 \
  -alrt 1000 \
  -B 1000 \
  -bnni \
  -T 1 \
  --seed 20260310 \
  --prefix /Users/romanjavorek/chytrid_chs/trees_qc/endobioticum_only_iqtree \
  --redo

conda run -n bioinfo iqtree \
  -s /Users/romanjavorek/chytrid_chs/trees_qc/inputs/division3.aligned.fasta \
  -t /Users/romanjavorek/chytrid_chs/trees_qc/division3_iqtree.treefile \
  --seqtype AA \
  -m LG+G4 \
  --ninit 10 \
  --ntop 5 \
  --nstop 20 \
  --nmax 60 \
  -alrt 1000 \
  -B 1000 \
  -bnni \
  -T 1 \
  --seed 20260310 \
  --prefix /Users/romanjavorek/chytrid_chs/trees_qc/division3_iqtree \
  --redo

conda run -n bioinfo iqtree \
  -s /Users/romanjavorek/chytrid_chs/trees_qc/inputs/division1.aligned.fasta \
  -t /Users/romanjavorek/chytrid_chs/trees_qc/division1_iqtree.treefile \
  --seqtype AA \
  -m LG+R4 \
  --ninit 10 \
  --ntop 5 \
  --nstop 20 \
  --nmax 60 \
  -alrt 1000 \
  -B 1000 \
  -bnni \
  -T 4 \
  --seed 20260310 \
  --prefix /Users/romanjavorek/chytrid_chs/trees_qc/division1_iqtree \
  --redo

conda run -n bioinfo iqtree \
  -s /Users/romanjavorek/chytrid_chs/trees_qc/inputs/division2.aligned.fasta \
  -t /Users/romanjavorek/chytrid_chs/trees_qc/division2_iqtree.treefile \
  --seqtype AA \
  -m LG+R4 \
  --ninit 10 \
  --ntop 5 \
  --nstop 20 \
  --nmax 60 \
  -alrt 1000 \
  -B 1000 \
  -bnni \
  -T 4 \
  --seed 20260310 \
  --prefix /Users/romanjavorek/chytrid_chs/trees_qc/division2_iqtree \
  --redo
```

Final figure and audit render from the completed IQ-TREE outputs:

```bash
Rscript /Users/romanjavorek/chytrid_chs/scripts/render_iqtree_chs_trees.R
```

## Commands Executed In This Pass

Environment and discovery:

```bash
pwd
python --version
python - <<'PY'
import sys, pandas, Bio
print(sys.executable)
print(pandas.__version__)
print(Bio.__version__)
PY
python /Users/romanjavorek/chytrid_chs/chs_atlas.py --help
python /Users/romanjavorek/chytrid_chs/chs_atlas.py query --help
python /Users/romanjavorek/chytrid_chs/chs_atlas.py report --help
python /Users/romanjavorek/chytrid_chs/chs_atlas.py phylogeny --help
python /Users/romanjavorek/chytrid_chs/build_cs1_custom_hmm.py --help
PATH="/Users/romanjavorek/chytrid_chs:$PATH" chs --help
```

PF01644 / CS1 source search:

```bash
find /Users/romanjavorek/chytrid_chs -maxdepth 6 -type f \( -iname '*01644*' -o -iname 'PF01644*' -o -iname '*Chitin_synth_1*' -o -iname '*cs1*.hmm' -o -iname '*cs1*.faa' -o -iname '*cs1*.fasta' \) | sort
find /Users/romanjavorek -maxdepth 6 -type f \( -iname 'Pfam-A.hmm' -o -iname 'Pfam-A.hmm.gz' -o -iname '*01644*.hmm' -o -iname 'PF01644*' -o -iname '*Chitin_synth_1*' \) 2>/dev/null | sort
rg -n "PF01644|Chitin_synth_1|pfam01644|cs1" /Users/romanjavorek/chytrid_chs/output/rpsblast_results.txt /Users/romanjavorek/chytrid_chs/build_cs1n_hmm.py /Users/romanjavorek/chytrid_chs/chs_classifier
```

Reference-set validation and tests:

```bash
python -m unittest test_chs_atlas.py
```

Build the local custom CS1 model:

```bash
python /Users/romanjavorek/chytrid_chs/build_cs1_custom_hmm.py
```

Build the corrected final v6 atlas:

```bash
python /Users/romanjavorek/chytrid_chs/chs_atlas.py build \
  --proteome /Users/romanjavorek/chytrid_chs/sequence-5.fasta \
  --out /tmp/chs_atlas_build_hmm_v6_final
```

Query and export validation against the final v6 atlas:

```bash
PATH="/Users/romanjavorek/chytrid_chs:$PATH" chs query \
  --species "Synchytrium endobioticum" \
  --summary \
  --out /tmp/chs_atlas_build_hmm_v6_final

PATH="/Users/romanjavorek/chytrid_chs:$PATH" chs query \
  --species "Synchytrium endobioticum" \
  --specialised myosin \
  --summary \
  --out /tmp/chs_atlas_build_hmm_v6_final

PATH="/Users/romanjavorek/chytrid_chs:$PATH" chs export \
  --species "Synchytrium endobioticum" \
  --fasta \
  --filter 'motor_linked_candidate=1' \
  --out /tmp/chs_atlas_build_hmm_v6_final

PATH="/Users/romanjavorek/chytrid_chs:$PATH" chs map \
  --clade Chytridiomycota \
  --summary \
  --out /tmp/chs_atlas_build_hmm_v6_final
```

Generate flagship species reports:

```bash
python - <<'PY'
import sys
sys.path.insert(0, '/Users/romanjavorek/chytrid_chs')
from chs_atlas import main
jobs = [
    ['report', '--species', 'Synchytrium endobioticum', '--markdown', '/Users/romanjavorek/chytrid_chs/SYNCHYTRIUM_ENDOBIOTICUM_CHS_REPORT.md', '--export-dir', '/tmp/chs_atlas_build_hmm_v6_final/species_exports', '--out', '/tmp/chs_atlas_build_hmm_v6_final'],
    ['report', '--species', 'Batrachochytrium dendrobatidis', '--markdown', '/Users/romanjavorek/chytrid_chs/BATRACHOCHYTRIUM_DENDROBATIDIS_CHS_REPORT.md', '--export-dir', '/tmp/chs_atlas_build_hmm_v6_final/species_exports', '--out', '/tmp/chs_atlas_build_hmm_v6_final'],
    ['report', '--species', 'Chytriomyces hyalinus', '--markdown', '/Users/romanjavorek/chytrid_chs/CHYTRIOMYCES_HYALINUS_CHS_REPORT.md', '--export-dir', '/tmp/chs_atlas_build_hmm_v6_final/species_exports', '--out', '/tmp/chs_atlas_build_hmm_v6_final'],
]
for argv in jobs:
    main(argv)
PY
```

Regenerate atlas-derived phylogeny:

```bash
python /Users/romanjavorek/chytrid_chs/chs_atlas.py phylogeny \
  --out /tmp/chs_atlas_build_hmm_v6_final
```

## Repeat The Current Validated v6 Workflow

```bash
python /Users/romanjavorek/chytrid_chs/build_cs1_custom_hmm.py

python /Users/romanjavorek/chytrid_chs/chs_atlas.py build \
  --proteome /Users/romanjavorek/chytrid_chs/sequence-5.fasta \
  --out /tmp/chs_atlas_build_hmm_v6_final

python /Users/romanjavorek/chytrid_chs/chs_atlas.py phylogeny \
  --out /tmp/chs_atlas_build_hmm_v6_final
```

## Optional Future Official Pfam Completion

If a local `Pfam-A.hmm` becomes available later, extract `PF01644` with:

## 2026-03-10 Morning Review Package

This morning package reused the validated atlas, the post-refactor classifier
rerun, and the existing tree topologies. It did not rebuild the atlas or rerun
the broad phylogeny.

```bash
/opt/anaconda3/bin/python /Users/romanjavorek/chytrid_chs/generate_morning_review_package.py
```

Outputs:

- `/Users/romanjavorek/chytrid_chs/morning_review_package/START_HERE.md`
- `/Users/romanjavorek/chytrid_chs/morning_review_package/REVIEW_SUMMARY.md`
- `/Users/romanjavorek/chytrid_chs/morning_review_package/SUPERVISOR_TALK_TRACK.md`
- `/Users/romanjavorek/chytrid_chs/morning_review_package/FIGURES/*.pdf`
- `/Users/romanjavorek/chytrid_chs/morning_review_package/FIGURES/*.png`
- `/Users/romanjavorek/chytrid_chs/morning_review_package/TABLES/*.tsv`
- `/Users/romanjavorek/chytrid_chs/morning_review_package/ALIGNMENTS/*.fasta`

## 2026-03-10 Tree Refinement Pass

This pass refined the existing morning-package tree figures, support renders,
and long-branch audit tables without rebuilding the atlas.

```bash
/opt/anaconda3/bin/python /Users/romanjavorek/chytrid_chs/refine_morning_review_trees.py
```

Outputs:

- `/Users/romanjavorek/chytrid_chs/morning_review_package/FIGURES/division1_support_qc.pdf`
- `/Users/romanjavorek/chytrid_chs/morning_review_package/FIGURES/division2_support_qc.pdf`
- `/Users/romanjavorek/chytrid_chs/morning_review_package/FIGURES/division3_support_qc.pdf`
- `/Users/romanjavorek/chytrid_chs/morning_review_package/FIGURES/endobioticum_only_support_qc.pdf`
- `/Users/romanjavorek/chytrid_chs/morning_review_package/FIGURES/division1_clean_full.pdf`
- `/Users/romanjavorek/chytrid_chs/morning_review_package/FIGURES/division2_clean_full.pdf`
- `/Users/romanjavorek/chytrid_chs/morning_review_package/FIGURES/division3_clean_full.pdf`
- `/Users/romanjavorek/chytrid_chs/morning_review_package/FIGURES/division2_clean_pruned.pdf`
- `/Users/romanjavorek/chytrid_chs/morning_review_package/FIGURES/division3_clean_pruned.pdf`
- `/Users/romanjavorek/chytrid_chs/morning_review_package/TABLES/long_branch_audit.tsv`
- `/Users/romanjavorek/chytrid_chs/morning_review_package/TABLES/long_branch_decisions.tsv`

## 2026-03-10 RT-qPCR Planning Package

This pass reused the post-refactor morning review package, current representative
set, and annotation-backed CDS extraction to create a conservative RT-qPCR
design-review package.

```bash
/opt/anaconda3/bin/python /Users/romanjavorek/chytrid_chs/generate_primer_design_review.py
```

Outputs:

- `/Users/romanjavorek/chytrid_chs/primer_design_review/ASSAY_STRATEGY.md`
- `/Users/romanjavorek/chytrid_chs/primer_design_review/REPRESENTATIVE_TARGETS.md`
- `/Users/romanjavorek/chytrid_chs/primer_design_review/CLASS_STATE_MARKER_REVIEW.md`
- `/Users/romanjavorek/chytrid_chs/primer_design_review/REFERENCE_GENE_PLAN.md`
- `/Users/romanjavorek/chytrid_chs/primer_design_review/TABLES/*.tsv`
- `/Users/romanjavorek/chytrid_chs/primer_design_review/PRIMER_DRAFTS/*.tsv`
- `/Users/romanjavorek/chytrid_chs/primer_design_review/ALIGNMENTS/*`

```bash
hmmfetch -o /Users/romanjavorek/chytrid_chs/pfam_hmms/pfam01644.hmm /path/to/Pfam-A.hmm PF01644
```

Then rebuild the atlas and phylogeny from scratch.

## 2026-03-10 Conventional PCR Primer-Selection Package

This pass reused the morning review package, the post-refactor classifier
state, and the validated fallback genome mappings to create the broader
conventional-PCR planning package for the 16 endobioticum CHS loci.

```bash
/opt/anaconda3/bin/python /Users/romanjavorek/chytrid_chs/generate_primer_selection_package.py
```

Outputs:

- `/Users/romanjavorek/chytrid_chs/primer_selection_package/START_HERE.md`
- `/Users/romanjavorek/chytrid_chs/primer_selection_package/PRIMER_SELECTION_SUMMARY.md`
- `/Users/romanjavorek/chytrid_chs/primer_selection_package/UNIQUE_LOCUS_STRATEGY.md`
- `/Users/romanjavorek/chytrid_chs/primer_selection_package/TABLES/*.tsv`
- `/Users/romanjavorek/chytrid_chs/primer_selection_package/SEQUENCES/*.fasta`
- `/Users/romanjavorek/chytrid_chs/primer_selection_package/ALIGNMENTS/*`
- `/Users/romanjavorek/chytrid_chs/primer_selection_package/PRIMERS/*`
- `/Users/romanjavorek/chytrid_chs/primer_selection_package/QC/*`
- `/Users/romanjavorek/chytrid_chs/primer_selection_package/MANIFESTS/*`

## Interpretation Rules

- Do not describe FastTree support as bootstrap.
- Do not claim accessory-domain absence unless the relevant domain was assayed.
- Do not describe the current v6 atlas as official Pfam-complete validation.
- FastTree node labels in atlas-derived trees are SH-like local support values.

## Validation Round 1

This is a consistency pass, not a rerun:

```bash
cd /Users/romanjavorek/chytrid_chs
python3 scripts/validate_round1.py
```

Expected outputs:

- `/Users/romanjavorek/chytrid_chs/validation_round1/VALIDATION_ROUND1.md`
- `/Users/romanjavorek/chytrid_chs/validation_round1/ROUND1_DISCREPANCIES.tsv`
- `/Users/romanjavorek/chytrid_chs/validation_round1/ROUND1_FIXED_FILES.md`
- `/Users/romanjavorek/chytrid_chs/validation_round1/FINAL_AUTHORITY_MAP.tsv`

Guardrails:

- do not rerun trees
- do not rerun classifier logic
- do not regenerate primer outputs
- patch only the approved compact-handoff files and the morning-package
  `START_HERE.md`
