# Copy/Paste Briefing for Codex Online

Use this as the initial message in a new Codex Online chat.

---

You are entering the chytrid CHS pipeline repo. Before making edits, read:

- `AGENTS.md`
- `PROJECT_CONTEXT.md`
- `CODEX_TASKS.md`

Current authoritative state:

- Corrected domain mappings are implemented in code:
  - MMD → PF00063
  - DEK → PF08766
- Previous mappings (PF11700 and PF08310) are incorrect.
- Existing output tables and trees may predate corrected HMM-backed rerun and should be treated as provisional unless verified.
- Current project counts:
  - 1,410 input sequences
  - 1,345 passed QC
  - 991 currently placed in trees
  - 354 currently unclassified
- FastTree support values must be described as **SH-like local support values** (never bootstrap).

Local-only dependencies and context exist outside GitHub and are documented in:

- `codex_online_handover/LOCAL_ONLY_PATHS.tsv`
- `codex_online_handover/ENVIRONMENT_NOTES.md`
- `codex_online_handover/LOCAL_GITHUB_GAP_SUMMARY.md`

Important interpretation guidance:

- Distinguish validated results vs code-implemented-but-not-rerun vs planned work.
- Do not claim full HMM validation unless rerun results exist.
- Do not claim all sequences are phylogenetically placed.

Short execution priority:

1. Verify repo structure and runtime path for domain detection.
2. Verify required HMM assets are actually present.
3. If assets are present, run corrected HMM-backed rerun.
4. Recompute class assignments and regenerate trees.
5. Integrate NCBI metadata and update docs with cautious language.

If blocked by missing assets, report exact missing files and stop short of fabricated domain calls.

---

