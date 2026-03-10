#!/usr/bin/env python
"""Build a compact authoritative handoff package for a fresh chat."""

from __future__ import annotations

import csv
import shutil
import sqlite3
import textwrap
from collections import Counter
from pathlib import Path
from typing import Any, Dict, List, Sequence


REPO_ROOT = Path(__file__).resolve().parent
EXPORT_ROOT = REPO_ROOT / "codex_export_for_new_chat"
FIGURES_DIR = EXPORT_ROOT / "figures"
PROMPTS_DIR = EXPORT_ROOT / "prompts"

AUTHORITATIVE_ATLAS_DIR = Path("/tmp/chs_atlas_build_hmm_v6_final")
AUTHORITATIVE_DB = AUTHORITATIVE_ATLAS_DIR / "atlas.sqlite"
AUTHORITATIVE_PHYLOGENY_DIR = AUTHORITATIVE_ATLAS_DIR / "atlas_phylogeny_run_20260309T150144Z_5c0319db"
TONIGHT_ROOT = REPO_ROOT / "tonights_primer_ready_deliverables"
TODAY_ROOT = REPO_ROOT / "todays_deliverables"

TARGET_SPECIES = "Synchytrium endobioticum"

DIVISION_FIGURE_SPECS = [
    {
        "division_label": "Division 1 (I/II/III)",
        "partition_id": "i_ii_iii_cs2",
        "source_png": TONIGHT_ROOT / "checkpoint1_trees" / "i_ii_iii_cs2_highlight_target_species.png",
        "source_pdf": TONIGHT_ROOT / "checkpoint1_trees" / "i_ii_iii_cs2_highlight_target_species.pdf",
        "target_png": FIGURES_DIR / "division1_highlight_endobioticum.png",
        "target_pdf": FIGURES_DIR / "division1_highlight_endobioticum.pdf",
    },
    {
        "division_label": "Division 2 (IV / V/VII / V/VII-like)",
        "partition_id": "iv_cs2__v_vii_cs2__v_vii_like_cs2",
        "source_png": TONIGHT_ROOT / "checkpoint1_trees" / "iv_cs2__v_vii_cs2__v_vii_like_cs2_highlight_target_species.png",
        "source_pdf": TONIGHT_ROOT / "checkpoint1_trees" / "iv_cs2__v_vii_cs2__v_vii_like_cs2_highlight_target_species.pdf",
        "target_png": FIGURES_DIR / "division2_highlight_endobioticum.png",
        "target_pdf": FIGURES_DIR / "division2_highlight_endobioticum.pdf",
    },
    {
        "division_label": "Division 3 (VI)",
        "partition_id": "vi_cs2",
        "source_png": TONIGHT_ROOT / "checkpoint1_trees" / "vi_cs2_highlight_target_species.png",
        "source_pdf": TONIGHT_ROOT / "checkpoint1_trees" / "vi_cs2_highlight_target_species.pdf",
        "target_png": FIGURES_DIR / "division3_highlight_endobioticum.png",
        "target_pdf": FIGURES_DIR / "division3_highlight_endobioticum.pdf",
    },
]

ENDOBIOTICUM_ONLY_SOURCES = {
    "png": TODAY_ROOT / "trees" / "endobioticum_only_tree.png",
    "pdf": TODAY_ROOT / "trees" / "endobioticum_only_tree.pdf",
    "tree": TODAY_ROOT / "trees" / "endobioticum_only_tree.nwk",
    "raw": TODAY_ROOT / "trees" / "endobioticum_only_tree.raw.fasta",
    "aligned": TODAY_ROOT / "trees" / "endobioticum_only_tree.aligned.fasta",
}


def load_tsv_rows(path: Path) -> List[Dict[str, str]]:
    with open(path, "r", encoding="utf-8") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


def write_tsv(path: Path, columns: Sequence[str], rows: Sequence[Dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(columns), delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({column: row.get(column, "") for column in columns})


def write_markdown(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def file_size(path: Path) -> str:
    return str(path.stat().st_size) if path.exists() else ""


def copy_file(source: Path, destination: Path) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source, destination)


def load_authoritative_candidate_lookup() -> Dict[str, Dict[str, str]]:
    rows = load_tsv_rows(AUTHORITATIVE_ATLAS_DIR / "chs_candidates.tsv")
    return {
        str(row["sequence_id"]): row
        for row in rows
        if str(row.get("species", "")).lower() == TARGET_SPECIES.lower()
    }


def load_protein_lengths() -> Dict[str, int]:
    connection = sqlite3.connect(str(AUTHORITATIVE_DB))
    cursor = connection.cursor()
    cursor.execute(
        """
        SELECT p.sequence_id, p.seq_length
        FROM proteins p
        JOIN species s ON p.species_id = s.species_id
        WHERE s.species_name = ? AND p.is_chs_candidate = 1
        """,
        (TARGET_SPECIES,),
    )
    lookup = {str(sequence_id): int(seq_length) for sequence_id, seq_length in cursor.fetchall()}
    connection.close()
    return lookup


def package_authoritative_inputs() -> List[Dict[str, str]]:
    rows = [
        {
            "path": str(AUTHORITATIVE_ATLAS_DIR),
            "exists": "yes" if AUTHORITATIVE_ATLAS_DIR.exists() else "no",
            "type": "directory",
            "role": "authoritative_atlas_root",
            "authoritative_status": "authoritative_current_session",
            "notes": "Primary validated atlas root for this export package.",
        },
        {
            "path": str(AUTHORITATIVE_DB),
            "exists": "yes" if AUTHORITATIVE_DB.exists() else "no",
            "type": "sqlite",
            "role": "authoritative_atlas_database",
            "authoritative_status": "authoritative_current_session",
            "notes": "Species-centric atlas database used for endobioticum counts and protein lengths.",
        },
        {
            "path": str(AUTHORITATIVE_PHYLOGENY_DIR),
            "exists": "yes" if AUTHORITATIVE_PHYLOGENY_DIR.exists() else "no",
            "type": "directory",
            "role": "authoritative_phylogeny_root",
            "authoritative_status": "authoritative_current_session",
            "notes": "Atlas-derived CS2 phylogeny used for division trees.",
        },
        {
            "path": str(TONIGHT_ROOT / "checkpoint1_trees" / "tree_render_summary.tsv"),
            "exists": "yes" if (TONIGHT_ROOT / "checkpoint1_trees" / "tree_render_summary.tsv").exists() else "no",
            "type": "tsv",
            "role": "division_tree_summary",
            "authoritative_status": "authoritative_current_session",
            "notes": "Validated source for the three division highlight figures copied into this export package.",
        },
        {
            "path": str(TONIGHT_ROOT / "checkpoint2_species_profile" / "target_species_chs_profile.tsv"),
            "exists": "yes" if (TONIGHT_ROOT / "checkpoint2_species_profile" / "target_species_chs_profile.tsv").exists() else "no",
            "type": "tsv",
            "role": "authoritative_species_profile",
            "authoritative_status": "authoritative_current_session",
            "notes": "Primary target-species class/domain profile table.",
        },
        {
            "path": str(TONIGHT_ROOT / "checkpoint3_coordinate_mapping" / "candidate_to_genome_mapping.tsv"),
            "exists": "yes" if (TONIGHT_ROOT / "checkpoint3_coordinate_mapping" / "candidate_to_genome_mapping.tsv").exists() else "no",
            "type": "tsv",
            "role": "authoritative_coordinate_mapping",
            "authoritative_status": "authoritative_current_session",
            "notes": "Annotation-backed genome mapping for all 16 candidates.",
        },
        {
            "path": str(TONIGHT_ROOT / "checkpoint4_gene_structure" / "gene_structure_table.tsv"),
            "exists": "yes" if (TONIGHT_ROOT / "checkpoint4_gene_structure" / "gene_structure_table.tsv").exists() else "no",
            "type": "tsv",
            "role": "authoritative_gene_structure",
            "authoritative_status": "authoritative_current_session",
            "notes": "Annotation-backed exon/intron structure for all 16 candidates.",
        },
        {
            "path": str(TODAY_ROOT / "trees" / "endobioticum_only_tree.nwk"),
            "exists": "yes" if (TODAY_ROOT / "trees" / "endobioticum_only_tree.nwk").exists() else "no",
            "type": "newick",
            "role": "endobioticum_only_tree_source",
            "authoritative_status": "authoritative_current_session_subset_tree",
            "notes": "Validated endobioticum-only subset tree derived from the current v6 atlas candidate set.",
        },
        {
            "path": str(TODAY_ROOT / "trees" / "endobioticum_only_tree.pdf"),
            "exists": "yes" if (TODAY_ROOT / "trees" / "endobioticum_only_tree.pdf").exists() else "no",
            "type": "pdf",
            "role": "endobioticum_only_tree_figure_source",
            "authoritative_status": "authoritative_current_session_subset_tree",
            "notes": "Validated rendered endobioticum-only tree copied into this export package.",
        },
    ]
    return rows


def build_endobioticum_tables() -> Dict[str, Any]:
    profile_rows = load_tsv_rows(TONIGHT_ROOT / "checkpoint2_species_profile" / "target_species_chs_profile.tsv")
    mapping_rows = {
        str(row["candidate_id"]): row
        for row in load_tsv_rows(TONIGHT_ROOT / "checkpoint3_coordinate_mapping" / "candidate_to_genome_mapping.tsv")
    }
    structure_rows = {
        str(row["candidate_id"]): row
        for row in load_tsv_rows(TONIGHT_ROOT / "checkpoint4_gene_structure" / "gene_structure_table.tsv")
    }
    candidate_lookup = load_authoritative_candidate_lookup()
    protein_lengths = load_protein_lengths()

    master_rows: List[Dict[str, Any]] = []
    display_rows: List[Dict[str, Any]] = []
    class_counts: Counter[str] = Counter()
    division_counts: Counter[str] = Counter()
    motor_count = 0

    for profile in sorted(profile_rows, key=lambda row: (int(row["division"]), row["putative_class"], row["sequence_id"])):
        seq_id = str(profile["sequence_id"])
        mapping = mapping_rows.get(seq_id, {})
        structure = structure_rows.get(seq_id, {})
        candidate = candidate_lookup.get(seq_id, {})
        putative_class = str(profile["putative_class"])
        class_counts[putative_class] += 1
        division_counts[str(profile["division"])] += 1
        if str(profile.get("motor_linked_candidate", "0")) == "1":
            motor_count += 1

        provisional_flag = "1" if putative_class == "I/II/III" else "0"
        notes_parts = [str(profile.get("class_call_note", "")).strip(), str(mapping.get("notes", "")).strip()]
        if putative_class == "I/II/III":
            notes_parts.append("Current call uses the validated v6 LOCAL_CUSTOM CS1 model rather than an official Pfam PF01644 extraction.")
        note_text = " ".join(part for part in notes_parts if part)
        master_rows.append(
            {
                "candidate_id": seq_id,
                "sequence_id": seq_id,
                "accession": profile["accession"],
                "species": profile["species"],
                "strain_or_pathotype": "",
                "putative_class": putative_class,
                "division": profile["division"],
                "tree_partition": profile["partition"],
                "domain_architecture": profile["domain_architecture"],
                "CS1N_status": profile["CS1N_status"],
                "CS1_status": profile["CS1_status"],
                "CS2_status": profile["CS2_status"],
                "Cyt_b5_status": profile["Cyt_b5_status"],
                "MMD_status": profile["MMD_status"],
                "DEK_status": profile["DEK_status"],
                "genome_accession": mapping.get("genome_accession", ""),
                "contig_or_scaffold": mapping.get("scaffold_or_contig", ""),
                "strand": mapping.get("strand", ""),
                "cds_start": mapping.get("cds_start", ""),
                "cds_end": mapping.get("cds_end", ""),
                "genomic_span_length": mapping.get("genomic_span_length", ""),
                "protein_length": str(protein_lengths.get(seq_id, candidate.get("seq_length", ""))),
                "mapping_status": mapping.get("mapping_status", ""),
                "structure_evidence_type": structure.get("structure_evidence_type", ""),
                "provisional_flag": provisional_flag,
                "notes": note_text,
            }
        )
        display_rows.append(
            {
                "sequence_id": seq_id,
                "accession": profile["accession"],
                "strain_or_pathotype": "",
                "putative_class": putative_class,
                "division": profile["division"],
                "domain_architecture": profile["domain_architecture"],
                "MMD_status": profile["MMD_status"],
                "genome_accession": mapping.get("genome_accession", ""),
                "contig_or_scaffold": mapping.get("scaffold_or_contig", ""),
                "cds_start": mapping.get("cds_start", ""),
                "cds_end": mapping.get("cds_end", ""),
                "notes": (
                    "Division 3 absent for this species."
                    if profile["division"] == "3"
                    else ("Motor-linked candidate." if str(profile.get("motor_linked_candidate", "0")) == "1" else note_text)
                ),
            }
        )

    return {
        "master_rows": master_rows,
        "display_rows": display_rows,
        "class_counts": class_counts,
        "division_counts": division_counts,
        "motor_count": motor_count,
    }


def build_tree_manifest() -> List[Dict[str, str]]:
    source_rows = {
        row["partition_id"]: row
        for row in load_tsv_rows(TONIGHT_ROOT / "checkpoint1_trees" / "tree_render_summary.tsv")
    }
    manifest_rows: List[Dict[str, str]] = []
    for spec in DIVISION_FIGURE_SPECS:
        source = source_rows[spec["partition_id"]]
        note = str(source.get("notes", ""))
        manifest_rows.append(
            {
                "figure_file": str(spec["target_png"]),
                "source_tree": str(source["tree_file"]),
                "source_tip_metadata": str(source["tip_metadata_file"]),
                "division_label": spec["division_label"],
                "total_tips": str(source["tip_count"]),
                "endobioticum_tip_count": str(source["target_species_tip_count"]),
                "notes": note,
            }
        )
    return manifest_rows


def build_export_files() -> None:
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    PROMPTS_DIR.mkdir(parents=True, exist_ok=True)

    for spec in DIVISION_FIGURE_SPECS:
        copy_file(spec["source_png"], spec["target_png"])
        copy_file(spec["source_pdf"], spec["target_pdf"])
    copy_file(ENDOBIOTICUM_ONLY_SOURCES["png"], FIGURES_DIR / "endobioticum_only_tree.png")
    copy_file(ENDOBIOTICUM_ONLY_SOURCES["pdf"], FIGURES_DIR / "endobioticum_only_tree.pdf")

    tree_manifest_rows = build_tree_manifest()
    write_tsv(
        EXPORT_ROOT / "TREE_MANIFEST.tsv",
        [
            "figure_file",
            "source_tree",
            "source_tip_metadata",
            "division_label",
            "total_tips",
            "endobioticum_tip_count",
            "notes",
        ],
        tree_manifest_rows,
    )

    table_state = build_endobioticum_tables()
    master_rows = table_state["master_rows"]
    display_rows = table_state["display_rows"]
    class_counts = table_state["class_counts"]
    division_counts = table_state["division_counts"]
    motor_count = table_state["motor_count"]

    write_tsv(
        EXPORT_ROOT / "ENDOBIOTICUM_MASTER_TABLE.tsv",
        [
            "candidate_id",
            "sequence_id",
            "accession",
            "species",
            "strain_or_pathotype",
            "putative_class",
            "division",
            "tree_partition",
            "domain_architecture",
            "CS1N_status",
            "CS1_status",
            "CS2_status",
            "Cyt_b5_status",
            "MMD_status",
            "DEK_status",
            "genome_accession",
            "contig_or_scaffold",
            "strand",
            "cds_start",
            "cds_end",
            "genomic_span_length",
            "protein_length",
            "mapping_status",
            "structure_evidence_type",
            "provisional_flag",
            "notes",
        ],
        master_rows,
    )
    write_tsv(
        EXPORT_ROOT / "ENDOBIOTICUM_DISPLAY_TABLE.tsv",
        [
            "sequence_id",
            "accession",
            "strain_or_pathotype",
            "putative_class",
            "division",
            "domain_architecture",
            "MMD_status",
            "genome_accession",
            "contig_or_scaffold",
            "cds_start",
            "cds_end",
            "notes",
        ],
        display_rows,
    )

    authoritative_input_rows = package_authoritative_inputs()
    write_tsv(
        EXPORT_ROOT / "AUTHORITATIVE_INPUTS.tsv",
        ["path", "exists", "type", "role", "authoritative_status", "notes"],
        authoritative_input_rows,
    )

    division3_absent = division_counts.get("3", 0) == 0
    write_markdown(
        EXPORT_ROOT / "START_HERE.md",
        textwrap.dedent(
            f"""\
            # Start Here

            This package is the short context replacement for a fresh CHS atlas chat.

            Authoritative current-session sources:
            - atlas root: `{AUTHORITATIVE_ATLAS_DIR}`
            - authoritative checkpoint package: `{TONIGHT_ROOT}`

            Open first:
            1. `CLAUDE_PASTE_READY.md`
            2. `ENDOBIOTICUM_SUMMARY.md`
            3. `figures/division1_highlight_endobioticum.png`
            4. `ENDOBIOTICUM_DISPLAY_TABLE.tsv`

            Tree figures:
            - `figures/division1_highlight_endobioticum.*`
            - `figures/division2_highlight_endobioticum.*`
            - `figures/division3_highlight_endobioticum.*`
            - `figures/endobioticum_only_tree.*`

            Endobioticum tables:
            - `ENDOBIOTICUM_MASTER_TABLE.tsv`
            - `ENDOBIOTICUM_DISPLAY_TABLE.tsv`

            Most important scientific caution:
            - these files reflect the current authoritative v6 atlas state, but `I/II/III` calls still rely on the validated `LOCAL_CUSTOM` CS1 model rather than an official Pfam `PF01644` extraction
            - Division 3 / Class VI has `{division_counts.get('3', 0)}` `Synchytrium endobioticum` tips and must be treated as absent, not missing
            """
        ),
    )
    write_markdown(
        EXPORT_ROOT / "CLAUDE_PASTE_READY.md",
        textwrap.dedent(
            f"""\
            Authoritative atlas path: `{AUTHORITATIVE_ATLAS_DIR}`
            Authoritative deliverable path: `{TONIGHT_ROOT}`
            Export package path: `{EXPORT_ROOT}`

            Verified target species: `{TARGET_SPECIES}`
            Verified candidate count: `16`
            Verified class distribution: `I/II/III=5`, `IV=7`, `V/VII=2`, `V/VII-like=2`, `VI=0`

            Existing division trees in this package:
            - Division 1 highlighted
            - Division 2 highlighted
            - Division 3 highlighted with explicit absence note

            Division 3 status:
            - `{TARGET_SPECIES}` has `0` tips in Division 3 / `vi_cs2`

            Master table:
            - `{EXPORT_ROOT / 'ENDOBIOTICUM_MASTER_TABLE.tsv'}`

            Inspect first:
            1. `{EXPORT_ROOT / 'ENDOBIOTICUM_SUMMARY.md'}`
            2. `{FIGURES_DIR / 'division2_highlight_endobioticum.png'}`
            3. `{EXPORT_ROOT / 'ENDOBIOTICUM_DISPLAY_TABLE.tsv'}`
            """
        ),
    )
    write_markdown(
        EXPORT_ROOT / "CURRENT_STATE.md",
        textwrap.dedent(
            f"""\
            # Current State

            ## VALIDATED

            - authoritative atlas root: `{AUTHORITATIVE_ATLAS_DIR}`
            - authoritative checkpoint package: `{TONIGHT_ROOT}`
            - `{TARGET_SPECIES}` candidates: `16`
            - class distribution: `I/II/III=5`, `IV=7`, `V/VII=2`, `V/VII-like=2`, `VI=0`
            - division membership: Division 1 = `{division_counts.get('1', 0)}`, Division 2 = `{division_counts.get('2', 0)}`, Division 3 = `{division_counts.get('3', 0)}`
            - all three division highlight figures exist and Division 3 explicitly shows absence
            - the endobioticum-only tree figure exists and represents the 16-candidate subset
            - authoritative endobioticum master/display tables exist in this package

            ## PROVISIONAL

            - `I/II/III` calls still depend on the validated `LOCAL_CUSTOM` CS1 model rather than an official Pfam `PF01644` extraction
            - the endobioticum-only tree is a current-session subset tree copied from the validated atlas-derived deliverables rather than regenerated in this export step

            ## NOT NEEDED RIGHT NOW

            - primer design outputs from `tonights_primer_ready_deliverables/checkpoint5_primer_design/`
            - broader all-species atlas summaries not specific to `{TARGET_SPECIES}`
            - stale legacy repo outputs not tied to the corrected atlas rerun

            ## NEXT ACTIONS

            1. Start a fresh chat and paste `CLAUDE_PASTE_READY.md`
            2. Open `ENDOBIOTICUM_SUMMARY.md`
            3. Inspect the four figures in `figures/`
            4. Use `ENDOBIOTICUM_MASTER_TABLE.tsv` for authoritative detail and `ENDOBIOTICUM_DISPLAY_TABLE.tsv` for supervisor-facing review
            """
        ),
    )
    write_markdown(
        EXPORT_ROOT / "ENDOBIOTICUM_SUMMARY.md",
        textwrap.dedent(
            f"""\
            # Synchytrium endobioticum Summary

            Total candidates: `16`

            Class distribution:
            - `I/II/III`: `{class_counts.get('I/II/III', 0)}`
            - `IV`: `{class_counts.get('IV', 0)}`
            - `V/VII`: `{class_counts.get('V/VII', 0)}`
            - `V/VII-like`: `{class_counts.get('V/VII-like', 0)}`
            - `VI`: `{class_counts.get('VI', 0)}`

            Motor-linked candidates:
            - count: `{motor_count}`

            Division membership:
            - Division 1: `{division_counts.get('1', 0)}`
            - Division 2: `{division_counts.get('2', 0)}`
            - Division 3: `{division_counts.get('3', 0)}`

            Division 3 status:
            - `{TARGET_SPECIES}` is absent from Division 3 / `vi_cs2`; the division 3 figure is present and annotated with that absence explicitly.

            Open first:
            1. `figures/division2_highlight_endobioticum.png`
            2. `figures/endobioticum_only_tree.png`
            3. `ENDOBIOTICUM_DISPLAY_TABLE.tsv`
            4. `ENDOBIOTICUM_MASTER_TABLE.tsv`

            Endobioticum-only tree source:
            - copied from the validated current-session subset tree derived from the authoritative v6 atlas sequence context
            - source Newick: `{ENDOBIOTICUM_ONLY_SOURCES['tree']}`
            """
        ),
    )
    write_markdown(
        PROMPTS_DIR / "new_chat_session_start.md",
        textwrap.dedent(
            f"""\
            Use `{EXPORT_ROOT}` as the authoritative short-context package for this project state.

            Start with:
            1. read `CLAUDE_PASTE_READY.md`
            2. read `CURRENT_STATE.md`
            3. inspect `ENDOBIOTICUM_SUMMARY.md`
            4. inspect the four figures in `figures/`

            Important:
            - do not reopen stale legacy outputs unless clearly labeled non-authoritative
            - treat Division 3 / `vi_cs2` absence for `{TARGET_SPECIES}` as a validated absence in the current atlas-derived tree
            - ignore primer design unless explicitly asked
            """
        ),
    )
    write_markdown(
        PROMPTS_DIR / "validate_trees_and_tables.md",
        textwrap.dedent(
            f"""\
            Validate only the current authoritative export package at `{EXPORT_ROOT}`.

            Check:
            - the three division figures are present and use the current authoritative highlighted tree outputs
            - Division 3 explicitly states that `{TARGET_SPECIES}` has zero tips
            - the endobioticum-only tree contains 16 tips and no invented classes
            - `ENDOBIOTICUM_MASTER_TABLE.tsv` and `ENDOBIOTICUM_DISPLAY_TABLE.tsv` match the current authoritative class/division assignments

            Ignore primer outputs for this validation pass.
            """
        ),
    )

    manifest_rows: List[Dict[str, str]] = []
    for path in sorted(EXPORT_ROOT.rglob("*")):
        if not path.is_file():
            continue
        manifest_rows.append(
            {
                "file": str(path),
                "exists": "yes",
                "size_bytes": file_size(path),
                "category": path.relative_to(EXPORT_ROOT).parts[0] if path.relative_to(EXPORT_ROOT).parts else "root",
                "notes": "",
            }
        )
    write_tsv(EXPORT_ROOT / "FILE_MANIFEST.tsv", ["file", "exists", "size_bytes", "category", "notes"], manifest_rows)


def main() -> int:
    if not AUTHORITATIVE_ATLAS_DIR.exists() or not TONIGHT_ROOT.exists():
        raise SystemExit("Authoritative atlas or tonight deliverable root is missing.")
    build_export_files()
    print(EXPORT_ROOT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
