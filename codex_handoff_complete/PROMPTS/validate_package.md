Validate this handoff package without rerunning the analysis.

Checklist:
1. Confirm the key figures exist in `FIGURES/`.
2. Confirm `TABLES/ENDOBIOTICUM_MASTER_TABLE.tsv` has the expected columns and 16 rows.
3. Confirm Division 3 absence is explicitly documented in `START_HERE.md`, `CURRENT_STATE.md`, and `TABLES/SUPERVISOR_SUMMARY.md`.
4. Confirm mapping/gene structure caveats are labeled fallback-dependent.
5. Confirm atlas files were mirrored into `ATLAS_SNAPSHOT/` so the package does not depend entirely on `/tmp`.
6. Flag any stale path references to old packages.
