# HMM Asset Requirements

Date: 2026-03-09

## Canonical Asset Contract

Place domain models in a single directory such as `./pfam_hmms/` using these
canonical filenames:

- `pfam00063.hmm` for MMD / PF00063
- `pfam08766.hmm` for DEK / PF08766
- `pfam08407.hmm` for CS1N / PF08407
- `pfam01644.hmm` for CS1 / PF01644
- `pfam03142.hmm` for CS2 / PF03142
- `pfam00173.hmm` for Cyt-b5 / PF00173

Corrected accessory mappings must remain:

- MMD -> PF00063
- DEK -> PF08766

## Provenance Policy

The atlas records model provenance explicitly for every domain call.

Expected `model_source` values:

- `OFFICIAL_PFAM`
- `LOCAL_CUSTOM`
- `LOCAL_CHYTRID_PROFILE`
- `MISSING`
- `NOT_ASSAYED`

Interpretation rules:

- `OFFICIAL_PFAM` is only assigned when the HMM header carries a matching Pfam
  `ACC` value for the expected domain.
- `LOCAL_CHYTRID_PROFILE` is used for the existing repo-local chytrid-trained
  models.
- `LOCAL_CUSTOM` is used for non-Pfam local models, including the new CS1
  completion model.
- `MISSING` means the asset was not available.
- `NOT_ASSAYED` means the asset may exist, but the search was not run.

`NOT_ASSAYED` must never be collapsed into `ABSENT`.

## Current Validated Local Inventory

Validated against `/tmp/chs_atlas_build_hmm_v6_final/run_metadata.json`:

| Canonical file | Resolved model | Model source | Official Pfam |
| --- | --- | --- | --- |
| `pfam08407.hmm` | `cs1n_chytrid.hmm` | `LOCAL_CHYTRID_PROFILE` | no |
| `pfam03142.hmm` | `cs2_chytrid.hmm` | `LOCAL_CHYTRID_PROFILE` | no |
| `pfam00173.hmm` | `cytb5_chytrid.hmm` | `LOCAL_CHYTRID_PROFILE` | no |
| `pfam00063.hmm` | `mmd_chytrid.hmm` | `LOCAL_CHYTRID_PROFILE` | no |
| `pfam08766.hmm` | `dek_chytrid.hmm` | `LOCAL_CHYTRID_PROFILE` | no |
| `pfam01644.hmm` | `pfam01644.hmm` | `LOCAL_CUSTOM` | no |

The current atlas is therefore 6-domain local/custom-backed, not official
Pfam-complete.

## Rebuilding the Local Custom CS1 Model

The validated local custom CS1 completion path is:

```bash
python /Users/romanjavorek/chytrid_chs/build_cs1_custom_hmm.py
```

This writes:

- `/Users/romanjavorek/chytrid_chs/pfam_hmms/pfam01644.hmm`
- `/Users/romanjavorek/chytrid_chs/pfam_hmms/pfam01644_seed_domains.fasta`
- `/Users/romanjavorek/chytrid_chs/pfam_hmms/pfam01644_seed_aligned.fasta`
- `/Users/romanjavorek/chytrid_chs/pfam_hmms/pfam01644_seed_metadata.tsv`
- `/Users/romanjavorek/chytrid_chs/pfam_hmms/pfam01644_validation_summary.tsv`
- `/Users/romanjavorek/chytrid_chs/pfam_hmms/pfam01644_build_manifest.json`

Construction basis:

- positive seed set: `chs_classifier/reference/div1_ref_sequences.fasta`
- archived coordinate source: `output/rpsblast_results.txt` `pfam01644` hits
- validation panels: `div1_ref_sequences.fasta`, `div2_ref_sequences.fasta`,
  `div3_ref_sequences.fasta`

Validated summary from `pfam01644_validation_summary.tsv`:

- `div1_ref`: `65 / 65`
- `div2_ref`: `0 / 63`
- `div3_ref`: `2 / 66`

## Runtime Requirements

At least one HMM backend must be available:

1. CLI HMMER mode
   - `hmmsearch`
   - `hmmscan`
   - optionally `hmmfetch`
2. PyHMMER mode
   - `pyhmmer`

Validated current state:

- active backend: repo-local HMMER CLI wrappers
- `pyhmmer`: unavailable

If neither backend is available, domain states must remain `NOT_ASSAYED`.

## Optional Official Pfam Completion

If a local `Pfam-A.hmm` becomes available later, extract official models with
`hmmfetch`:

```bash
mkdir -p /Users/romanjavorek/chytrid_chs/pfam_hmms
hmmfetch -o /Users/romanjavorek/chytrid_chs/pfam_hmms/pfam00063.hmm /path/to/Pfam-A.hmm PF00063
hmmfetch -o /Users/romanjavorek/chytrid_chs/pfam_hmms/pfam08766.hmm /path/to/Pfam-A.hmm PF08766
hmmfetch -o /Users/romanjavorek/chytrid_chs/pfam_hmms/pfam08407.hmm /path/to/Pfam-A.hmm PF08407
hmmfetch -o /Users/romanjavorek/chytrid_chs/pfam_hmms/pfam01644.hmm /path/to/Pfam-A.hmm PF01644
hmmfetch -o /Users/romanjavorek/chytrid_chs/pfam_hmms/pfam03142.hmm /path/to/Pfam-A.hmm PF03142
hmmfetch -o /Users/romanjavorek/chytrid_chs/pfam_hmms/pfam00173.hmm /path/to/Pfam-A.hmm PF00173
```

Only that path should be described as official Pfam-backed `PF01644`
completion.

## Threshold Policy

- Prefer GA thresholds when the model contains GA cutoffs and the backend can
  use them.
- Otherwise use a conservative fallback E-value threshold.
- The validated v6 rerun used `evalue<=1e-05`.
- Record the effective threshold mode, backend, and model provenance in
  `run_metadata.json`.
