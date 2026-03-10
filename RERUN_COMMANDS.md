# Rerun Commands

Date: 2026-03-09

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

```bash
hmmfetch -o /Users/romanjavorek/chytrid_chs/pfam_hmms/pfam01644.hmm /path/to/Pfam-A.hmm PF01644
```

Then rebuild the atlas and phylogeny from scratch.

## Interpretation Rules

- Do not describe FastTree support as bootstrap.
- Do not claim accessory-domain absence unless the relevant domain was assayed.
- Do not describe the current v6 atlas as official Pfam-complete validation.
- FastTree node labels in atlas-derived trees are SH-like local support values.
