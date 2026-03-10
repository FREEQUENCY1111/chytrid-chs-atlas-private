# Chytrid CHS Atlas and Deliverables

This repository contains the chytrid chitin synthase (CHS) analysis codebase,
the current corrected atlas tooling, and the curated handoff/deliverable
packages needed for supervisor review and follow-on AI sessions.

This is a prepared GitHub snapshot, not a dump of every scratch file ever
produced in the project.

## What Is Authoritative

- `codex_handoff_complete/`
  - the full portable handoff package for a fresh Codex or Claude session
- `tonights_primer_ready_deliverables/`
  - the current synced downstream checkpoint package kept inside the repo
- `codex_export_for_new_chat/`
  - the compact endobioticum-focused export subset
- `todays_deliverables/`
  - the earlier validated supervisor-review package and retained subset tree
- `chs_atlas.py`, `chs`, `comprehensive_chs_pipeline_fixed.py`
  - the core atlas / pipeline entry points used for the validated v6 state

## Current Validated State

- validated atlas state: v6 local/custom HMM-backed atlas
- atlas candidate count: `1344`
- target species: `Synchytrium endobioticum`
- target-species candidate count: `16`
- target-species class split: `I/II/III=5`, `IV=7`, `V/VII=2`,
  `V/VII-like=2`, `VI=0`
- motor-linked target-species candidates: `4`
- Division 3 / Class VI target-species tips: `0`
- mapping and gene-structure outputs remain fallback-dependent because the
  authoritative atlas has no native coordinate rows

FastTree support values in this repository must be described as
`SH-like local support values`, not bootstrap values.

## Start Here

For a human reviewer:

1. Read [README.md](/Users/romanjavorek/chytrid_chs/README.md).
2. Open [codex_handoff_complete/START_HERE.md](/Users/romanjavorek/chytrid_chs/codex_handoff_complete/START_HERE.md).
3. Open [codex_handoff_complete/TABLES/SUPERVISOR_SUMMARY.md](/Users/romanjavorek/chytrid_chs/codex_handoff_complete/TABLES/SUPERVISOR_SUMMARY.md).
4. Review [codex_handoff_complete/TABLES/ENDOBIOTICUM_MASTER_TABLE.tsv](/Users/romanjavorek/chytrid_chs/codex_handoff_complete/TABLES/ENDOBIOTICUM_MASTER_TABLE.tsv).

For a new Codex session:

1. Read [AGENTS.md](/Users/romanjavorek/chytrid_chs/AGENTS.md),
   [PROJECT_CONTEXT.md](/Users/romanjavorek/chytrid_chs/PROJECT_CONTEXT.md),
   and [CODEX_TASKS.md](/Users/romanjavorek/chytrid_chs/CODEX_TASKS.md).
2. Open [codex_handoff_complete/START_HERE.md](/Users/romanjavorek/chytrid_chs/codex_handoff_complete/START_HERE.md).
3. Paste [codex_handoff_complete/CODEX_PASTE_READY.md](/Users/romanjavorek/chytrid_chs/codex_handoff_complete/CODEX_PASTE_READY.md) into the new chat.

For a new Claude session:

1. Open [codex_handoff_complete/PROMPTS/next_claude_session.md](/Users/romanjavorek/chytrid_chs/codex_handoff_complete/PROMPTS/next_claude_session.md).

## Repository Notes

- The repo contains many historical root-level outputs that predate the
  validated v6 atlas rerun. They are not the recommended starting point.
- The GitHub upload plan and curated inclusion list are documented in
  [GITHUB_UPLOAD_PLAN.md](/Users/romanjavorek/chytrid_chs/GITHUB_UPLOAD_PLAN.md)
  and
  [GITHUB_FILE_INVENTORY.tsv](/Users/romanjavorek/chytrid_chs/GITHUB_FILE_INVENTORY.tsv).
- No GitHub push is performed from this repo-prep step.
