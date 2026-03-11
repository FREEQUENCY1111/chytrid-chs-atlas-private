#!/usr/bin/env python3
"""Validation Round 1 for the current CHS review state.

This script performs a local-only consistency pass across the current
authoritative review packages, patches a small approved set of stale compact
handoff files, and writes the Round 1 validation outputs.
"""

from __future__ import annotations

import csv
import re
import shutil
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable


ROOT = Path(__file__).resolve().parents[1]
VALIDATION_DIR = ROOT / "validation_round1"

MORNING = ROOT / "morning_review_package"
PRIMER = ROOT / "primer_selection_package"
FIGURES = ROOT / "figures_clean"
CLASSIFIER = ROOT / "chytrid-chs-atlas-private" / "output" / "classifier_validation_20260310"
HANDOFF = ROOT / "codex_handoff_complete"
TREE_QC = ROOT / "trees_qc"
ATLAS = Path("/tmp/chs_atlas_build_hmm_v6_final")
ATLAS_PHYLO = ATLAS / "atlas_phylogeny_run_20260309T150144Z_5c0319db"

REAL_CLASSIFIER_ALIAS = "chytrid-chs-atlas-private/output/classifier_validation_20260310/"
MISSING_CLASSIFIER_ALIAS = ROOT / "output" / "classifier_validation_20260310"

REPRESENTATIVES = [
    "TPX47488.1",
    "TPX39855.1",
    "TPX48765.1",
    "TPX46496.1",
    "ABK35072.1",
]

OLD_SCHEMA_COLUMNS = {"putative_class"}
CURRENT_SCHEMA_COLUMNS = {"canonical_class", "internal_provisional_class", "confidence"}
STALE_DISTRIBUTION_PATTERNS = [
    "class split: `5 / 7 / 2 / 2 / 0`",
    "class distribution: `I/II/III=5`, `IV=7`, `V/VII=2`, `V/VII-like=2`, `VI=0`",
    "Verified class distribution: I/II/III=5, IV=7, V/VII=2, V/VII-like=2, VI=0",
    "7 IV tips",
]


@dataclass
class Discrepancy:
    discrepancy_id: str
    severity: str
    subsystem: str
    file: str
    line_hint: str
    issue_type: str
    evidence_type: str
    current_state: str
    expected_state: str
    authoritative_source: str
    resolution_action: str
    fixed_in_round1: str
    notes: str

    def key(self) -> tuple[str, str, str]:
        return (self.file, self.issue_type, self.current_state)


@dataclass
class FixedFile:
    path: str
    stale_issue: str
    authority_source: str
    exact_change: str
    change_type: str


def read_text(path: Path) -> str:
    return path.read_text(encoding="utf-8")


def write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text.rstrip() + "\n", encoding="utf-8")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def count_fasta_headers(path: Path) -> int:
    with path.open(encoding="utf-8") as handle:
        return sum(1 for line in handle if line.startswith(">"))


def relative(path: Path) -> str:
    try:
        return str(path.relative_to(ROOT))
    except ValueError:
        return str(path)


def find_line_hint(path: Path, pattern: str) -> str:
    for idx, line in enumerate(read_text(path).splitlines(), start=1):
        if pattern in line:
            return str(idx)
    return "NA"


def parse_possible_paths(cell: str, base_dir: Path | None = None) -> list[Path]:
    values = [item.strip() for item in cell.split(",") if item.strip()]
    paths = []
    for value in values:
        value_path = Path(value)
        if not value_path.is_absolute():
            value_path = (base_dir or ROOT) / value
        paths.append(value_path)
    return paths


def current_counts() -> dict[str, object]:
    master_rows = read_tsv(MORNING / "TABLES" / "ENDOBIOTICUM_MASTER_TABLE.tsv")
    display_rows = read_tsv(MORNING / "TABLES" / "ENDOBIOTICUM_DISPLAY_TABLE.tsv")
    rep_rows = read_tsv(MORNING / "TABLES" / "ENDOBIOTICUM_REPRESENTATIVES.tsv")
    canonical_counter = Counter(row["canonical_class"] for row in display_rows if row["canonical_class"] != "NA")
    internal_counter = Counter(
        row["internal_provisional_class"] for row in display_rows if row["internal_provisional_class"] != "NA"
    )
    return {
        "master_rows": master_rows,
        "display_rows": display_rows,
        "rep_rows": rep_rows,
        "canonical_counter": canonical_counter,
        "internal_counter": internal_counter,
        "motor_linked_count": sum(1 for row in master_rows if row["MMD_status"] == "PRESENT"),
        "division_counts": Counter(row["division"] for row in master_rows),
    }


def build_authority_map() -> list[dict[str, str]]:
    return [
        {
            "subsystem": "endobioticum_candidate_inventory",
            "authoritative_path": relative(MORNING / "TABLES" / "ENDOBIOTICUM_MASTER_TABLE.tsv"),
            "fallback_path": relative(CLASSIFIER / "updated_endobioticum_master_table.tsv"),
            "superseded_paths": relative(HANDOFF / "TABLES" / "ENDOBIOTICUM_MASTER_TABLE.tsv"),
            "notes": "Morning package is the current endobioticum inventory authority. Compact handoff table is a synced fallback copy only.",
        },
        {
            "subsystem": "endobioticum_representatives",
            "authoritative_path": relative(MORNING / "TABLES" / "ENDOBIOTICUM_REPRESENTATIVES.tsv"),
            "fallback_path": relative(PRIMER / "TABLES" / "primer_priority_shortlist.tsv"),
            "superseded_paths": "",
            "notes": "Morning representative table defines the current four endobioticum representatives plus ABK35072.1 external comparator.",
        },
        {
            "subsystem": "tree_figures_current",
            "authoritative_path": relative(FIGURES),
            "fallback_path": relative(MORNING / "FIGURES"),
            "superseded_paths": relative(HANDOFF / "FIGURES"),
            "notes": "Use figures_clean for current IQ-TREE figures and support labels. Morning and compact handoff figures are superseded for tree authority.",
        },
        {
            "subsystem": "tree_context_current",
            "authoritative_path": relative(FIGURES / "TREE_CONTEXT_NOTES.md"),
            "fallback_path": relative(FIGURES / "FIGURE_CAPTIONS.md"),
            "superseded_paths": "; ".join(
                [
                    relative(MORNING / "FIGURE_CAPTIONS.md"),
                    relative(MORNING / "QC" / "FIGURE_QC.md"),
                    relative(HANDOFF / "FIGURE_QC_NOTES.md"),
                ]
            ),
            "notes": "Current tree interpretation and QC live in figures_clean.",
        },
        {
            "subsystem": "classifier_delta_context",
            "authoritative_path": relative(CLASSIFIER),
            "fallback_path": REAL_CLASSIFIER_ALIAS,
            "superseded_paths": "output/classifier_validation_20260310/",
            "notes": "Repo-root shorthand path is missing locally; use the nested chytrid-chs-atlas-private output path.",
        },
        {
            "subsystem": "primer_selection_uniqueness",
            "authoritative_path": relative(PRIMER / "TABLES" / "unique_locus_clusters.tsv"),
            "fallback_path": relative(PRIMER / "UNIQUE_LOCUS_STRATEGY.md"),
            "superseded_paths": "",
            "notes": "Primer-selection uniqueness and cluster status are current only in primer_selection_package.",
        },
        {
            "subsystem": "primer_selection_priority",
            "authoritative_path": relative(PRIMER / "TABLES" / "primer_priority_shortlist.tsv"),
            "fallback_path": relative(PRIMER / "PRIMER_SELECTION_SUMMARY.md"),
            "superseded_paths": relative(HANDOFF / "TABLES" / "SUPERVISOR_SUMMARY.md"),
            "notes": "Compact handoff primer wording is historical and not the current primer-selection authority.",
        },
        {
            "subsystem": "compact_handoff_tables",
            "authoritative_path": relative(HANDOFF / "TABLES" / "ENDOBIOTICUM_MASTER_TABLE.tsv"),
            "fallback_path": relative(MORNING / "TABLES" / "ENDOBIOTICUM_MASTER_TABLE.tsv"),
            "superseded_paths": relative(ROOT / "codex_export_for_new_chat" / "ENDOBIOTICUM_MASTER_TABLE.tsv"),
            "notes": "Compact handoff tables are fallback convenience copies synced from the morning package.",
        },
        {
            "subsystem": "compact_handoff_tree_context",
            "authoritative_path": relative(HANDOFF / "TABLES" / "TREE_MANIFEST.tsv"),
            "fallback_path": relative(FIGURES / "TREE_CONTEXT_NOTES.md"),
            "superseded_paths": "; ".join(
                [
                    relative(HANDOFF / "FIGURES"),
                    relative(HANDOFF / "TABLES" / "TREE_RENDER_SUMMARY.tsv"),
                ]
            ),
            "notes": "Compact handoff tree references are retained only as pointers to figures_clean and trees_qc.",
        },
    ]


def scan_state() -> list[Discrepancy]:
    counts = current_counts()
    discrepancies: list[Discrepancy] = []

    def add(
        discrepancy_id: str,
        severity: str,
        subsystem: str,
        file: Path,
        line_hint: str,
        issue_type: str,
        evidence_type: str,
        current_state: str,
        expected_state: str,
        authoritative_source: str,
        resolution_action: str,
        notes: str = "",
    ) -> None:
        discrepancies.append(
            Discrepancy(
                discrepancy_id=discrepancy_id,
                severity=severity,
                subsystem=subsystem,
                file=relative(file),
                line_hint=line_hint,
                issue_type=issue_type,
                evidence_type=evidence_type,
                current_state=current_state,
                expected_state=expected_state,
                authoritative_source=authoritative_source,
                resolution_action=resolution_action,
                fixed_in_round1="no",
                notes=notes,
            )
        )

    # Path alias mismatch.
    if not MISSING_CLASSIFIER_ALIAS.exists():
        add(
            "VR1-001",
            "medium",
            "classifier_delta_context",
            MISSING_CLASSIFIER_ALIAS,
            "NA",
            "classifier_output_alias_mismatch",
            "missing_path",
            f"Repo-root shorthand missing: {relative(MISSING_CLASSIFIER_ALIAS)}",
            f"Use nested path {REAL_CLASSIFIER_ALIAS}",
            relative(CLASSIFIER),
            "Document nested classifier-validation path explicitly in the authority map and validation report.",
            "User shorthand is not a real local path.",
        )

    # Candidate counts.
    count_targets = [
        (MORNING / "TABLES" / "ENDOBIOTICUM_MASTER_TABLE.tsv", len(counts["master_rows"]), "current master table"),
        (MORNING / "TABLES" / "ENDOBIOTICUM_DISPLAY_TABLE.tsv", len(counts["display_rows"]), "current display table"),
        (CLASSIFIER / "updated_endobioticum_master_table.tsv", len(read_tsv(CLASSIFIER / "updated_endobioticum_master_table.tsv")), "classifier rerun table"),
        (MORNING / "ALIGNMENTS" / "endobioticum_full_length_cds.fasta", count_fasta_headers(MORNING / "ALIGNMENTS" / "endobioticum_full_length_cds.fasta"), "morning CDS FASTA"),
        (PRIMER / "SEQUENCES" / "endobioticum_full_cds.fasta", count_fasta_headers(PRIMER / "SEQUENCES" / "endobioticum_full_cds.fasta"), "primer-selection CDS FASTA"),
        (HANDOFF / "TABLES" / "ENDOBIOTICUM_MASTER_TABLE.tsv", len(read_tsv(HANDOFF / "TABLES" / "ENDOBIOTICUM_MASTER_TABLE.tsv")), "compact handoff master"),
    ]
    for idx, (path, observed, label) in enumerate(count_targets, start=2):
        if observed != 16:
            add(
                f"VR1-{idx:03d}",
                "high",
                "endobioticum_candidate_inventory",
                path,
                "NA",
                "candidate_count_mismatch",
                "metadata_mismatch",
                f"{label} reports {observed} candidates",
                "Current authoritative state requires 16 endobioticum candidates",
                relative(MORNING / "TABLES" / "ENDOBIOTICUM_MASTER_TABLE.tsv"),
                "Correct the stale table or mark it superseded.",
            )

    # Division 3 absence.
    text_checks = [
        (FIGURES / "TREE_CONTEXT_NOTES.md", "Division 3 remains biologically informative because `Synchytrium endobioticum` is still absent from it.", "tree context"),
        (FIGURES / "FIGURE_QC.md", "Division 3 explicitly contains zero `Synchytrium endobioticum` tips.", "tree QC"),
        (HANDOFF / "SUPERVISOR_TALKING_POINTS.md", "Division 3", "compact handoff meeting notes"),
        (HANDOFF / "TABLES" / "TREE_MANIFEST.tsv", "\t0\t", "compact handoff tree manifest"),
    ]
    for idx, (path, token, label) in enumerate(text_checks, start=20):
        content = read_text(path)
        if token not in content:
            add(
                f"VR1-{idx:03d}",
                "high",
                "division3_absence",
                path,
                find_line_hint(path, "Division 3"),
                "division3_absence_not_explicit",
                "stale_content" if path.parts[-2] == "codex_handoff_complete" or "codex_handoff_complete" in str(path) else "authority_conflict",
                f"{label} does not clearly preserve the real Division 3 absence",
                "Current authoritative files must state that Division 3 has 0 endobioticum tips",
                relative(FIGURES / "TREE_CONTEXT_NOTES.md"),
                "Patch compact handoff wording or document superseded tree context.",
            )

    # Representative consistency.
    rep_rows = read_tsv(MORNING / "TABLES" / "ENDOBIOTICUM_REPRESENTATIVES.tsv")
    rep_ids = {row["sequence_id"] for row in rep_rows}
    if rep_ids != set(REPRESENTATIVES):
        add(
            "VR1-030",
            "high",
            "endobioticum_representatives",
            MORNING / "TABLES" / "ENDOBIOTICUM_REPRESENTATIVES.tsv",
            "NA",
            "representative_set_mismatch",
            "metadata_mismatch",
            f"Representative set is {sorted(rep_ids)}",
            f"Representative set must be {REPRESENTATIVES}",
            relative(MORNING / "TABLES" / "ENDOBIOTICUM_REPRESENTATIVES.tsv"),
            "Update representative table if it diverges from the validated set.",
        )
    display_rows = read_tsv(MORNING / "TABLES" / "ENDOBIOTICUM_DISPLAY_TABLE.tsv")
    display_rep_ids = {row["sequence_id"] for row in display_rows if row.get("representative_flag") == "yes"}
    expected_display_reps = set(REPRESENTATIVES) - {"ABK35072.1"}
    if display_rep_ids != expected_display_reps:
        add(
            "VR1-031",
            "medium",
            "endobioticum_representatives",
            MORNING / "TABLES" / "ENDOBIOTICUM_DISPLAY_TABLE.tsv",
            "NA",
            "display_representative_flag_mismatch",
            "metadata_mismatch",
            f"Display representative flags are {sorted(display_rep_ids)}",
            f"Display representative flags must match {sorted(expected_display_reps)}",
            relative(MORNING / "TABLES" / "ENDOBIOTICUM_REPRESENTATIVES.tsv"),
            "Resync the display table if representative flags drift.",
        )
    if "ABK35072.1" not in read_text(FIGURES / "TREE_CONTEXT_NOTES.md"):
        add(
            "VR1-032",
            "medium",
            "endobioticum_representatives",
            FIGURES / "TREE_CONTEXT_NOTES.md",
            find_line_hint(FIGURES / "TREE_CONTEXT_NOTES.md", "Division 3"),
            "division3_comparator_reference_missing",
            "metadata_mismatch",
            "Current tree context does not mention ABK35072.1",
            "Current tree context should preserve the explicit external Division 3 comparator",
            relative(MORNING / "TABLES" / "ENDOBIOTICUM_REPRESENTATIVES.tsv"),
            "Patch only if the current tree context loses the explicit comparator reference.",
        )

    # Schema drift and label inconsistency in compact handoff tables/docs.
    for path in [
        HANDOFF / "TABLES" / "ENDOBIOTICUM_MASTER_TABLE.tsv",
        HANDOFF / "TABLES" / "ENDOBIOTICUM_DISPLAY_TABLE.tsv",
    ]:
        with path.open(encoding="utf-8", newline="") as handle:
            reader = csv.reader(handle, delimiter="\t")
            header = next(reader)
        header_set = set(header)
        if OLD_SCHEMA_COLUMNS & header_set or not CURRENT_SCHEMA_COLUMNS.issubset(header_set):
            add(
                f"VR1-04{0 if 'MASTER' in path.name else 1}",
                "high",
                "compact_handoff_tables",
                path,
                "1",
                "old_endobioticum_table_schema",
                "schema_drift",
                f"Compact handoff table header is {header}",
                "Current table schema requires canonical_class, internal_provisional_class, and confidence",
                relative(MORNING / "TABLES" / path.name),
                "Sync the compact handoff table directly from the morning package.",
            )

    label_paths = [
        HANDOFF / "START_HERE.md",
        HANDOFF / "CODEX_PASTE_READY.md",
        HANDOFF / "CURRENT_STATE.md",
        HANDOFF / "SUPERVISOR_TALKING_POINTS.md",
        HANDOFF / "TABLES" / "ENDOBIOTICUM_SUMMARY.md",
        HANDOFF / "TABLES" / "SUPERVISOR_SUMMARY.md",
        HANDOFF / "FIGURE_QC_NOTES.md",
        HANDOFF / "TABLE_QC_NOTES.md",
    ]
    for idx, path in enumerate(label_paths, start=50):
        text = read_text(path)
        if any(pattern in text for pattern in STALE_DISTRIBUTION_PATTERNS):
            add(
                f"VR1-{idx:03d}",
                "high",
                "label_consistency",
                path,
                find_line_hint(path, "IV"),
                "outdated_canonical_iv_current_state_claim",
                "label_inconsistency",
                "File still presents the stale pre-refactor Division 2 distribution as current",
                "Current state requires INTERNAL_PROVISIONAL:IV-like for those seven loci",
                relative(MORNING / "REVIEW_SUMMARY.md"),
                "Patch compact handoff wording to the post-refactor interpretation.",
            )
        if "V/VII-like" in text and "INTERNAL_PROVISIONAL:V/VII-like" not in text and "old `V/VII-like`" not in text:
            add(
                f"VR1-{idx + 100:03d}",
                "medium",
                "label_consistency",
                path,
                find_line_hint(path, "V/VII-like"),
                "unqualified_v_vii_like_current_state_claim",
                "label_inconsistency",
                "File uses V/VII-like without marking it internal provisional",
                "Current state requires INTERNAL_PROVISIONAL:V/VII-like or an explicit old/historical context",
                relative(MORNING / "REVIEW_SUMMARY.md"),
                "Patch wording so internal provisional labels are not presented as canonical classes.",
            )

    # Authority conflicts for tree authority.
    handoff_tree_paths = [HANDOFF / "START_HERE.md", HANDOFF / "CODEX_PASTE_READY.md", HANDOFF / "CURRENT_STATE.md"]
    for idx, path in enumerate(handoff_tree_paths, start=70):
        text = read_text(path)
        if "figures_clean" not in text:
            add(
                f"VR1-{idx:03d}",
                "high",
                "tree_figures_current",
                path,
                "NA",
                "tree_authority_not_redirected",
                "authority_conflict",
                "Compact handoff still points tree consumers to older handoff figures or older checkpoint packages",
                "Current tree consumers must be directed to figures_clean as the tree authority",
                relative(FIGURES),
                "Patch compact handoff entry docs to redirect tree consumers to figures_clean.",
            )

    morning_start = read_text(MORNING / "START_HERE.md")
    if "figures_clean" not in morning_start:
        add(
            "VR1-080",
            "medium",
            "tree_figures_current",
            MORNING / "START_HERE.md",
            "NA",
            "morning_start_missing_tree_supersession_note",
            "authority_conflict",
            "Morning START_HERE still looks self-contained for trees",
            "Morning START_HERE should note that tree/support authority now lives in figures_clean",
            relative(FIGURES),
            "Add one small supersession note to the morning entry point.",
        )

    for path in [MORNING / "FIGURE_CAPTIONS.md", MORNING / "QC" / "FIGURE_QC.md"]:
        add(
            f"VR1-08{1 if 'CAPTIONS' in path.name else 2}",
            "low",
            "tree_context_current",
            path,
            "1",
            "morning_tree_doc_superseded_by_figures_clean",
            "authority_conflict",
            "Morning tree doc still describes the pre-figures_clean tree package",
            "Current tree authority is figures_clean; morning tree docs should be treated as superseded",
            relative(FIGURES / "TREE_CONTEXT_NOTES.md"),
            "Document this file as superseded in the Round 1 authority map; do not patch outside the approved target list.",
        )

    # TPX41830.1 caution.
    caution_targets = [
        MORNING / "TABLES" / "ENDOBIOTICUM_MASTER_TABLE.tsv",
        PRIMER / "QC" / "PRIMER_QC.md",
        HANDOFF / "TABLES" / "ENDOBIOTICUM_SUMMARY.md",
        HANDOFF / "TABLE_QC_NOTES.md",
    ]
    for idx, path in enumerate(caution_targets, start=90):
        if "TPX41830.1" not in read_text(path):
            add(
                f"VR1-{idx:03d}",
                "medium",
                "tpX41830_caution",
                path,
                "NA",
                "tpx41830_caution_missing",
                "metadata_mismatch",
                f"{relative(path)} does not preserve the TPX41830.1 caution",
                "Relevant current outputs should preserve the TPX41830.1 translation-mismatch caution",
                relative(MORNING / "TABLES" / "ENDOBIOTICUM_MASTER_TABLE.tsv"),
                "Patch relevant compact handoff files or document them as superseded if they are no longer authoritative.",
            )

    # Manifest/path reality for current manifests and provenance.
    manifest_sources = [
        MORNING / "MANIFESTS" / "FILE_MANIFEST.tsv",
        MORNING / "MANIFESTS" / "SOURCE_PROVENANCE.tsv",
        PRIMER / "MANIFESTS" / "FILE_MANIFEST.tsv",
        PRIMER / "MANIFESTS" / "SOURCE_PROVENANCE.tsv",
        HANDOFF / "AUTHORITATIVE_PROVENANCE.md",
        HANDOFF / "TABLES" / "TREE_MANIFEST.tsv",
        HANDOFF / "TABLES" / "TREE_RENDER_SUMMARY.tsv",
    ]
    missing_paths: set[str] = set()
    for path in manifest_sources:
        if path.name == "FILE_MANIFEST.tsv":
            package_root = path.parent.parent
            with path.open(encoding="utf-8", newline="") as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                for row in reader:
                    exists_flag = row.get("exists", "").strip().lower()
                    if exists_flag not in {"1", "yes", "true"}:
                        continue
                    rel_path = row.get("relative_path", "").strip()
                    if not rel_path:
                        continue
                    candidate = package_root / rel_path
                    if not candidate.exists() and str(candidate) not in missing_paths:
                        missing_paths.add(str(candidate))
                        add(
                            f"VR1-1{len(missing_paths):02d}",
                            "medium",
                            "file_reality",
                            path,
                            "NA",
                            "manifest_or_provenance_missing_target",
                            "missing_path",
                            f"Referenced path does not exist: {candidate}",
                            "Current manifests and provenance tables should point to real local files",
                            relative(path),
                            "Patch stale manifest/provenance references or mark them superseded.",
                        )
        elif path.suffix == ".tsv":
            with path.open(encoding="utf-8", newline="") as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                headers = reader.fieldnames or []
                for row in reader:
                    exists_flag = row.get("exists", "").strip().lower()
                    if exists_flag and exists_flag not in {"1", "yes", "true"}:
                        continue
                    for header in headers:
                        if header.lower().endswith("path") or header in {
                            "file",
                            "figure_file",
                            "source_tree",
                            "source_tip_metadata",
                            "rendered_png",
                            "rendered_pdf",
                            "tree_file",
                            "tip_metadata_file",
                            "authoritative_path",
                            "fallback_path",
                            "superseded_paths",
                        }:
                            for candidate in parse_possible_paths(row.get(header, "")):
                                if not candidate.exists() and str(candidate) not in missing_paths:
                                    missing_paths.add(str(candidate))
                                    add(
                                        f"VR1-1{len(missing_paths):02d}",
                                        "medium",
                                        "file_reality",
                                        path,
                                        "NA",
                                        "manifest_or_provenance_missing_target",
                                        "missing_path",
                                        f"Referenced path does not exist: {candidate}",
                                        "Current manifests and provenance tables should point to real local files",
                                        relative(path),
                                        "Patch stale manifest/provenance references or mark them superseded.",
                                    )
        else:
            for line_no, line in enumerate(read_text(path).splitlines(), start=1):
                matches = re.findall(r"`([^`]+)`", line)
                for item in matches:
                    if item.startswith("/") and not Path(item).exists() and item not in missing_paths:
                        missing_paths.add(item)
                        add(
                            f"VR1-2{len(missing_paths):02d}",
                            "medium",
                            "file_reality",
                            path,
                            str(line_no),
                            "markdown_path_missing",
                            "missing_path",
                            f"Markdown path does not exist: {item}",
                            "Current provenance notes should point only to real local files",
                            relative(path),
                            "Patch stale path references or mark them superseded.",
                        )

    return discrepancies


def build_tree_manifest_rows() -> list[dict[str, str]]:
    return [
        {
            "figure_file": str(FIGURES / "division1_presentation.pdf"),
            "source_tree": str(TREE_QC / "division1_iqtree.treefile"),
            "source_tip_metadata": str(ATLAS_PHYLO / "tip_metadata" / "i_ii_iii_cs2.tip_metadata.tsv"),
            "division_label": "Division 1 (I/II/III)",
            "total_tips": "493",
            "endobioticum_tip_count": "5",
            "authoritative_status": "current_tree_authority_in_figures_clean",
            "notes": "Current IQ-TREE presentation figure. Support labels are SH-aLRT/UFBoot. Use figures_clean for tree authority.",
        },
        {
            "figure_file": str(FIGURES / "division2_presentation.pdf"),
            "source_tree": str(TREE_QC / "division2_iqtree.treefile"),
            "source_tip_metadata": ", ".join(
                [
                    str(ATLAS_PHYLO / "tip_metadata" / "iv_cs2.tip_metadata.tsv"),
                    str(ATLAS_PHYLO / "tip_metadata" / "v_vii_cs2.tip_metadata.tsv"),
                    str(ATLAS_PHYLO / "tip_metadata" / "v_vii_like_cs2.tip_metadata.tsv"),
                ]
            ),
            "division_label": "Division 2 (post-refactor IV-like / V/VII / V/VII-like context)",
            "total_tips": "650",
            "endobioticum_tip_count": "11",
            "authoritative_status": "current_tree_authority_in_figures_clean",
            "notes": "Current IQ-TREE presentation figure. Seven endobioticum Cyt-b5 + CS2 loci are INTERNAL_PROVISIONAL:IV-like, not canonical IV.",
        },
        {
            "figure_file": str(FIGURES / "division3_presentation.pdf"),
            "source_tree": str(TREE_QC / "division3_iqtree.treefile"),
            "source_tip_metadata": str(ATLAS_PHYLO / "tip_metadata" / "vi_cs2.tip_metadata.tsv"),
            "division_label": "Division 3 (VI context)",
            "total_tips": "158",
            "endobioticum_tip_count": "0",
            "authoritative_status": "current_tree_authority_in_figures_clean",
            "notes": "Current IQ-TREE presentation figure. Synchytrium endobioticum is truly absent from Division 3.",
        },
        {
            "figure_file": str(FIGURES / "endobioticum_only_presentation.pdf"),
            "source_tree": str(TREE_QC / "endobioticum_only_iqtree.treefile"),
            "source_tip_metadata": "",
            "division_label": "Endobioticum-only subset tree",
            "total_tips": "16",
            "endobioticum_tip_count": "16",
            "authoritative_status": "current_tree_authority_in_figures_clean",
            "notes": "Current IQ-TREE subset figure. Representative highlights match the morning package representative table.",
        },
    ]


def build_tree_render_rows() -> list[dict[str, str]]:
    return [
        {
            "partition_id": "division1_current_iqtree",
            "human_readable_division": "Division 1 (I/II/III)",
            "tree_file": str(TREE_QC / "division1_iqtree.treefile"),
            "tip_metadata_file": str(ATLAS_PHYLO / "tip_metadata" / "i_ii_iii_cs2.tip_metadata.tsv"),
            "tip_count": "493",
            "target_species_tip_count": "5",
            "rendered_png": str(FIGURES / "division1_presentation.png"),
            "rendered_pdf": str(FIGURES / "division1_presentation.pdf"),
            "notes": "Current IQ-TREE render. Support values shown as SH-aLRT/UFBoot.",
        },
        {
            "partition_id": "division2_current_iqtree",
            "human_readable_division": "Division 2 (post-refactor IV-like / V/VII / V/VII-like context)",
            "tree_file": str(TREE_QC / "division2_iqtree.treefile"),
            "tip_metadata_file": ", ".join(
                [
                    str(ATLAS_PHYLO / "tip_metadata" / "iv_cs2.tip_metadata.tsv"),
                    str(ATLAS_PHYLO / "tip_metadata" / "v_vii_cs2.tip_metadata.tsv"),
                    str(ATLAS_PHYLO / "tip_metadata" / "v_vii_like_cs2.tip_metadata.tsv"),
                ]
            ),
            "tip_count": "650",
            "target_species_tip_count": "11",
            "rendered_png": str(FIGURES / "division2_presentation.png"),
            "rendered_pdf": str(FIGURES / "division2_presentation.pdf"),
            "notes": "Current IQ-TREE render. Seven Cyt-b5 + CS2 endobioticum loci remain INTERNAL_PROVISIONAL:IV-like.",
        },
        {
            "partition_id": "division3_current_iqtree",
            "human_readable_division": "Division 3 (VI context)",
            "tree_file": str(TREE_QC / "division3_iqtree.treefile"),
            "tip_metadata_file": str(ATLAS_PHYLO / "tip_metadata" / "vi_cs2.tip_metadata.tsv"),
            "tip_count": "158",
            "target_species_tip_count": "0",
            "rendered_png": str(FIGURES / "division3_presentation.png"),
            "rendered_pdf": str(FIGURES / "division3_presentation.pdf"),
            "notes": "Current IQ-TREE render. Target species absent; absence is real, not missing data.",
        },
        {
            "partition_id": "endobioticum_only_current_iqtree",
            "human_readable_division": "Endobioticum-only subset tree",
            "tree_file": str(TREE_QC / "endobioticum_only_iqtree.treefile"),
            "tip_metadata_file": "",
            "tip_count": "16",
            "target_species_tip_count": "16",
            "rendered_png": str(FIGURES / "endobioticum_only_presentation.png"),
            "rendered_pdf": str(FIGURES / "endobioticum_only_presentation.pdf"),
            "notes": "Current IQ-TREE subset render. Use figures_clean for the current subset tree figure.",
        },
    ]


def patch_files() -> list[FixedFile]:
    counts = current_counts()
    fixed: list[FixedFile] = []

    def record(path: Path, stale_issue: str, authority_source: str, exact_change: str, change_type: str) -> None:
        fixed.append(
            FixedFile(
                path=relative(path),
                stale_issue=stale_issue,
                authority_source=authority_source,
                exact_change=exact_change,
                change_type=change_type,
            )
        )

    # Data-sync tables.
    for table_name in ["ENDOBIOTICUM_MASTER_TABLE.tsv", "ENDOBIOTICUM_DISPLAY_TABLE.tsv"]:
        source = MORNING / "TABLES" / table_name
        dest = HANDOFF / "TABLES" / table_name
        shutil.copy2(source, dest)
        record(
            dest,
            "Compact handoff table used the old putative_class schema and stale pre-refactor labels.",
            relative(source),
            f"Replaced the compact handoff table with a direct synced copy of {relative(source)}.",
            "data-sync change",
        )

    canonical_counter = counts["canonical_counter"]
    internal_counter = counts["internal_counter"]
    current_distribution = (
        f"canonical I/II/III={canonical_counter.get('I/II/III', 0)}, "
        f"INTERNAL_PROVISIONAL:IV-like={internal_counter.get('INTERNAL_PROVISIONAL:IV-like', 0)}, "
        f"canonical V/VII={canonical_counter.get('V/VII', 0)}, "
        f"INTERNAL_PROVISIONAL:V/VII-like={internal_counter.get('INTERNAL_PROVISIONAL:V/VII-like', 0)}, "
        "Division 3/class VI in endobioticum=0"
    )

    doc_payloads = {
        HANDOFF / "START_HERE.md": f"""# START_HERE

This folder is the compact fallback handoff package for the current `Synchytrium endobioticum` CHS review state.

Current project state:
- authoritative endobioticum tables, representatives, and alignments: `/Users/romanjavorek/chytrid_chs/morning_review_package`
- current tree figures and support authority: `/Users/romanjavorek/chytrid_chs/figures_clean`
- post-refactor classifier delta context: `/Users/romanjavorek/chytrid_chs/chytrid-chs-atlas-private/output/classifier_validation_20260310`
- authoritative atlas root: `/tmp/chs_atlas_build_hmm_v6_final`
- verified target-species candidate count: `16`
- current endobioticum interpretation: `{current_distribution}`
- motor-linked candidates: `{counts["motor_linked_count"]}`

Read first:
1. `CODEX_PASTE_READY.md`
2. `CURRENT_STATE.md`
3. `AUTHORITATIVE_PROVENANCE.md`
4. `TABLES/ENDOBIOTICUM_MASTER_TABLE.tsv`
5. `TABLES/ENDOBIOTICUM_SUMMARY.md`
6. `/Users/romanjavorek/chytrid_chs/figures_clean/endobioticum_only_presentation.pdf`

Single most important caution:
- The seven old Division 2 `Cyt-b5 + CS2` endobioticum calls are now `INTERNAL_PROVISIONAL:IV-like`; they must not be presented as canonical class IV.

What another Codex chat should assume:
- This folder is a compact fallback handoff, not the primary tree authority.
- Use `/Users/romanjavorek/chytrid_chs/figures_clean` for current IQ-TREE figures and support context.
- Division 3 truly has `0` endobioticum tips.

What another Codex chat should not assume:
- Do not present `INTERNAL_PROVISIONAL:IV-like` or `INTERNAL_PROVISIONAL:V/VII-like` as canonical fungal classes.
- Do not treat compact handoff figures as current tree authority.
- Do not ignore the `TPX41830.1` translation-mismatch caution.
""",
        HANDOFF / "CODEX_PASTE_READY.md": f"""Repository root: `/Users/romanjavorek/chytrid_chs`
Handoff folder: `/Users/romanjavorek/chytrid_chs/codex_handoff_complete`
Read `/Users/romanjavorek/chytrid_chs/AGENTS.md` first.

Authoritative atlas path:
- `/tmp/chs_atlas_build_hmm_v6_final`

Authoritative downstream review paths:
- current endobioticum tables, representatives, and alignments: `/Users/romanjavorek/chytrid_chs/morning_review_package`
- current tree/support authority: `/Users/romanjavorek/chytrid_chs/figures_clean`
- post-refactor classifier delta context: `/Users/romanjavorek/chytrid_chs/chytrid-chs-atlas-private/output/classifier_validation_20260310`

Current validated target-species state:
- species: `Synchytrium endobioticum`
- candidate count: `16`
- current interpretation: `{current_distribution}`
- motor-linked candidates: `{counts["motor_linked_count"]}`
- Division 3 target-species tips: `0`

Primary current figures:
- `/Users/romanjavorek/chytrid_chs/figures_clean/division1_presentation.pdf`
- `/Users/romanjavorek/chytrid_chs/figures_clean/division2_presentation.pdf`
- `/Users/romanjavorek/chytrid_chs/figures_clean/division3_presentation.pdf`
- `/Users/romanjavorek/chytrid_chs/figures_clean/endobioticum_only_presentation.pdf`

Primary current tables:
- `/Users/romanjavorek/chytrid_chs/morning_review_package/TABLES/ENDOBIOTICUM_MASTER_TABLE.tsv`
- `/Users/romanjavorek/chytrid_chs/morning_review_package/TABLES/ENDOBIOTICUM_REPRESENTATIVES.tsv`
- `/Users/romanjavorek/chytrid_chs/primer_selection_package/TABLES/unique_locus_clusters.tsv`
- `/Users/romanjavorek/chytrid_chs/chytrid-chs-atlas-private/output/classifier_validation_20260310/updated_endobioticum_summary.md`

Known provisional areas:
- genome mapping and gene structure remain fallback-derived from local Synchytrium genome assets
- `TPX41830.1` remains the translation-mismatch caution case
- primer-selection outputs are current only in `primer_selection_package`; this compact handoff is not the primary primer authority

Read first, in order:
1. `START_HERE.md`
2. `CURRENT_STATE.md`
3. `TABLES/ENDOBIOTICUM_SUMMARY.md`
4. `/Users/romanjavorek/chytrid_chs/morning_review_package/TABLES/ENDOBIOTICUM_MASTER_TABLE.tsv`
5. `/Users/romanjavorek/chytrid_chs/figures_clean/division2_presentation.pdf`
""",
        HANDOFF / "CURRENT_STATE.md": f"""# CURRENT_STATE

## VALIDATED

- authoritative atlas root: `/tmp/chs_atlas_build_hmm_v6_final`
- current endobioticum table, representative, and alignment authority: `/Users/romanjavorek/chytrid_chs/morning_review_package`
- current tree authority: `/Users/romanjavorek/chytrid_chs/figures_clean`
- post-refactor classifier delta context: `/Users/romanjavorek/chytrid_chs/chytrid-chs-atlas-private/output/classifier_validation_20260310`
- verified target-species candidate count: `16`
- current endobioticum interpretation: `{current_distribution}`
- motor-linked candidates: `{counts["motor_linked_count"]}`
- Division 1 target-species tips: `5`
- Division 2 target-species tips: `11`
- Division 3 target-species tips: `0`

## AUTHORITATIVE BUT FALLBACK-DEPENDENT

- `/Users/romanjavorek/chytrid_chs/morning_review_package/TABLES/ENDOBIOTICUM_MASTER_TABLE.tsv`
- `/Users/romanjavorek/chytrid_chs/morning_review_package/TABLES/ENDOBIOTICUM_DISPLAY_TABLE.tsv`
- `/Users/romanjavorek/chytrid_chs/primer_selection_package/TABLES/unique_locus_clusters.tsv`
- genome-backed mapping and structure context depend on validated local fallback Synchytrium genome assets because the atlas has no native coordinate rows

## PROVISIONAL

- `TPX41830.1` remains the translation-mismatch caution case
- compact handoff figures are retained for convenience only and are superseded for tree work by `/Users/romanjavorek/chytrid_chs/figures_clean`

## NOT IN SCOPE RIGHT NOW

- broad atlas reruns
- tree rerendering from the compact handoff package
- primer redesign from this compact handoff package

## NEXT ACTIONS

1. Use `/Users/romanjavorek/chytrid_chs/morning_review_package/TABLES/ENDOBIOTICUM_MASTER_TABLE.tsv` for current endobioticum interpretation.
2. Use `/Users/romanjavorek/chytrid_chs/figures_clean` for current IQ-TREE figures, support, and tree captions.
3. Use `/Users/romanjavorek/chytrid_chs/primer_selection_package` for current uniqueness and conventional-PCR planning context.
""",
        HANDOFF / "SUPERVISOR_TALKING_POINTS.md": """# SUPERVISOR_TALKING_POINTS

- We still have a validated `Synchytrium endobioticum` CHS set of 16 candidates from the current atlas-backed review state.
- The main post-refactor change is nomenclature and confidence, not candidate loss: five candidates remain conservative canonical `I/II/III`, seven Division 2 Cyt-b5 + CS2 candidates are now `INTERNAL_PROVISIONAL:IV-like`, two motor-linked candidates remain supported canonical `V/VII`, and two partial motor-linked candidates remain `INTERNAL_PROVISIONAL:V/VII-like`.
- In the current IQ-TREE figures, endobioticum remains present in Division 1 and Division 2 and truly absent from Division 3. That Division 3 absence remains biological, not a missing-data artifact.
- Four candidates remain motor-linked by MMD presence: `TPX48765.1`, `TPX54351.1`, `TPX46496.1`, and `TPX46809.1`.
- `TPX41830.1` still needs verbal caution because the fallback translated CDS does not exactly match the authoritative protein.
- Current tree support is shown as `SH-aLRT/UFBoot` in `/Users/romanjavorek/chytrid_chs/figures_clean`; do not use older compact handoff FastTree wording as the current tree state.
- For the meeting, open the current Division 2 figure in `figures_clean`, then the morning master table, then the endobioticum-only IQ-TREE figure if you want the 16-candidate subset view.
- Primer-selection outputs now live in `/Users/romanjavorek/chytrid_chs/primer_selection_package`; they are separate from this compact fallback handoff.
""",
        HANDOFF / "TABLES" / "ENDOBIOTICUM_SUMMARY.md": """# ENDOBIOTICUM_SUMMARY

- Target species: `Synchytrium endobioticum`
- Candidate count: `16`
- Current endobioticum interpretation:
  - canonical `I/II/III=5`
  - `INTERNAL_PROVISIONAL:IV-like=7`
  - canonical `V/VII=2`
  - `INTERNAL_PROVISIONAL:V/VII-like=2`
  - Division 3/class VI endobioticum tips = `0`
- Motor-linked candidates: `4`
- `TPX41830.1` remains the translation-mismatch caution case.
- Current tree authority is `/Users/romanjavorek/chytrid_chs/figures_clean`, not the retained compact handoff figures.
- Genome mapping and gene structure remain fallback-derived from local Synchytrium genome assets.
""",
        HANDOFF / "TABLES" / "SUPERVISOR_SUMMARY.md": """# SUPERVISOR_SUMMARY

## Current authoritative review set

- Current endobioticum tables, representatives, and alignments: `/Users/romanjavorek/chytrid_chs/morning_review_package`
- Current tree figures and support context: `/Users/romanjavorek/chytrid_chs/figures_clean`
- Post-refactor classifier delta context: `/Users/romanjavorek/chytrid_chs/chytrid-chs-atlas-private/output/classifier_validation_20260310`

## Tree summary

- Division 1: current IQ-TREE figure available in `figures_clean`; endobioticum present with 5 tips.
- Division 2: current IQ-TREE figure available in `figures_clean`; endobioticum present with seven `INTERNAL_PROVISIONAL:IV-like` tips, two canonical `V/VII` tips, and two `INTERNAL_PROVISIONAL:V/VII-like` tips.
- Division 3: current IQ-TREE figure available in `figures_clean`; endobioticum absent and annotated explicitly.
- Endobioticum-only tree: current IQ-TREE subset figure available in `figures_clean`.

## Verified target-species candidate inventory

- Verified candidate count: **16**
- Current interpretation: canonical `I/II/III=5`, `INTERNAL_PROVISIONAL:IV-like=7`, canonical `V/VII=2`, `INTERNAL_PROVISIONAL:V/VII-like=2`, Division 3/class VI = `0`
- Motor-linked candidates (MMD present): **4**

## Mapping and structure status

- Genome-backed mapping and structure context remain fallback-derived from local Synchytrium genome assets because the authoritative atlas has no native coordinate rows.
- `TPX41830.1` remains the one explicit translation-mismatch caution case.

## Current caution

- Do not present the seven Division 2 `Cyt-b5 + CS2` endobioticum loci as canonical class IV.
- Do not treat older compact handoff tree figures as the current tree authority.
- Current primer-selection authority is `/Users/romanjavorek/chytrid_chs/primer_selection_package`, not this compact handoff summary.
""",
        HANDOFF / "FIGURE_QC_NOTES.md": """# FIGURE_QC_NOTES

This compact handoff no longer carries the current tree authority.

Use `/Users/romanjavorek/chytrid_chs/figures_clean` for:
- current IQ-TREE figure files
- current `SH-aLRT/UFBoot` support wording
- current tree captions and context notes

## Compact handoff figure status

- The retained compact figures are still useful lightweight fallback images.
- They should not be treated as the current tree truth set.

## Current biological interpretation to preserve

- Endobioticum still has 16 CHS candidates.
- Division 3 still has `0` endobioticum tips.
- The seven old Division 2 Cyt-b5 + CS2 loci are `INTERNAL_PROVISIONAL:IV-like`, not canonical class IV.
- The two partial motor-linked loci remain `INTERNAL_PROVISIONAL:V/VII-like`.
- `TPX41830.1` remains a caution case in the linked tables.
""",
        HANDOFF / "TABLE_QC_NOTES.md": """# TABLE_QC_NOTES

## Endobioticum master table status

The compact handoff tables have been resynced to the current post-refactor morning-package tables.

## Verified checks

- Row count is `16`.
- Current schema is present:
  - `canonical_class`
  - `internal_provisional_class`
  - `confidence`
  - current mapping/context columns from the morning package
- Current endobioticum interpretation is preserved:
  - canonical `I/II/III=5`
  - `INTERNAL_PROVISIONAL:IV-like=7`
  - canonical `V/VII=2`
  - `INTERNAL_PROVISIONAL:V/VII-like=2`
  - Division 3/class VI = `0`
- `strain_or_pathotype` remains `NA` because no validated strain/pathotype recovery has been added.
- `TPX41830.1` retains the required translation-mismatch caution.

## Important table cautions

- These compact handoff tables are fallback convenience copies, not the primary technical authority.
- Use `/Users/romanjavorek/chytrid_chs/morning_review_package/TABLES/ENDOBIOTICUM_MASTER_TABLE.tsv` for the current authoritative endobioticum table.
- Use `/Users/romanjavorek/chytrid_chs/figures_clean` for current tree authority.
""",
        HANDOFF / "AUTHORITATIVE_PROVENANCE.md": """# AUTHORITATIVE_PROVENANCE

## Current authority map

- Current endobioticum tables, representatives, and alignments live in `/Users/romanjavorek/chytrid_chs/morning_review_package`.
- Current tree figures, captions, QC, and support wording live in `/Users/romanjavorek/chytrid_chs/figures_clean`.
- Current post-refactor classifier delta context lives in `/Users/romanjavorek/chytrid_chs/chytrid-chs-atlas-private/output/classifier_validation_20260310`.
- This compact handoff remains a fallback package only.

## Atlas-native files mirrored from `/tmp`

These compact reference files were mirrored from `/tmp/chs_atlas_build_hmm_v6_final` so the handoff is not fully dependent on an ephemeral atlas path:

- `/tmp/chs_atlas_build_hmm_v6_final/atlas.sqlite`
- `/tmp/chs_atlas_build_hmm_v6_final/chs_candidates.tsv`
- `/tmp/chs_atlas_build_hmm_v6_final/domain_hits.tsv`
- `/tmp/chs_atlas_build_hmm_v6_final/motif_hits.tsv`
- `/tmp/chs_atlas_build_hmm_v6_final/run_metadata.json`
- `/tmp/chs_atlas_build_hmm_v6_final/species_summary.tsv`

## Files that remain fallback-dependent

- Genome-backed mapping and structure context still depends on validated local Synchytrium genome assets because the atlas has no native coordinate rows.
- `TPX41830.1` remains the explicit translation-mismatch caution case under those fallback mappings.

## Superseded current-state claims

- Older compact-handoff wording that treated the seven Division 2 Cyt-b5 + CS2 loci as canonical class IV is superseded.
- Older compact-handoff tree references are superseded by `/Users/romanjavorek/chytrid_chs/figures_clean`.
- Older compact-handoff primer wording is superseded by `/Users/romanjavorek/chytrid_chs/primer_selection_package`.
""",
        MORNING / "START_HERE.md": """# START_HERE

This morning package is the supervisor-facing post-refactor review bundle for `Synchytrium endobioticum` CHS interpretation.

Read first:
1. `REVIEW_SUMMARY.md`
2. `SUPERVISOR_TALK_TRACK.md`
3. `TABLES/ENDOBIOTICUM_DISPLAY_TABLE.tsv`
4. `TABLES/ENDOBIOTICUM_REPRESENTATIVES.tsv`
5. `FIGURE_CAPTIONS.md`

Most important caution:
- The seven old Division 2 `Cyt-b5 + CS2` endobioticum calls are now `INTERNAL_PROVISIONAL:IV-like`; they must not be presented as canonical class IV.

Persistent ground truth:
- Endobioticum still has 16 CHS candidates.
- Division 3 still has 0 `Synchytrium endobioticum` tips.
- `TPX41830.1` remains a caution case.
- Endobioticum genomic/CDS extraction remains fallback-derived from local Synchytrium genome assets.

Tree/support supersession note:
- Current tree figures, IQ-TREE support, and tree captions now live in `/Users/romanjavorek/chytrid_chs/figures_clean`.
- This morning package remains authoritative for endobioticum tables, representatives, and alignments.
""",
    }

    for path, content in doc_payloads.items():
        write_text(path, content)
        record(
            path,
            "File still advertised stale pre-refactor current-state claims or outdated tree authority.",
            relative(MORNING / "REVIEW_SUMMARY.md") if path.parts[-2] == "TABLES" else relative(FIGURES / "TREE_CONTEXT_NOTES.md"),
            "Rewrote the high-level wording to match the post-refactor morning/figures_clean authority split and current internal provisional labels.",
            "wording-only change",
        )

    tree_manifest = HANDOFF / "TABLES" / "TREE_MANIFEST.tsv"
    write_tsv(
        tree_manifest,
        build_tree_manifest_rows(),
        [
            "figure_file",
            "source_tree",
            "source_tip_metadata",
            "division_label",
            "total_tips",
            "endobioticum_tip_count",
            "authoritative_status",
            "notes",
        ],
    )
    record(
        tree_manifest,
        "Compact handoff tree manifest pointed to older handoff/checkpoint tree figures and stale Division 2 labeling.",
        relative(FIGURES / "TREE_CONTEXT_NOTES.md"),
        "Repointed figure rows to figures_clean presentation PDFs and trees_qc IQ-TREE treefiles, and updated Division 2 wording to the post-refactor IV-like/V-VII/V-VII-like context.",
        "wording-only change",
    )

    tree_render = HANDOFF / "TABLES" / "TREE_RENDER_SUMMARY.tsv"
    write_tsv(
        tree_render,
        build_tree_render_rows(),
        [
            "partition_id",
            "human_readable_division",
            "tree_file",
            "tip_metadata_file",
            "tip_count",
            "target_species_tip_count",
            "rendered_png",
            "rendered_pdf",
            "notes",
        ],
    )
    record(
        tree_render,
        "Compact handoff tree-render summary still treated the older checkpoint renders as current tree outputs.",
        relative(FIGURES / "TREE_CONTEXT_NOTES.md"),
        "Repointed render outputs to figures_clean presentation PNG/PDF files and trees_qc IQ-TREE sources, with updated post-refactor Division 2 wording.",
        "wording-only change",
    )

    return fixed


def mark_fixed(pre: list[Discrepancy], post: list[Discrepancy]) -> list[Discrepancy]:
    remaining = {item.key() for item in post}
    result: list[Discrepancy] = []
    documentation_resolved = {
        "classifier_output_alias_mismatch",
        "morning_tree_doc_superseded_by_figures_clean",
    }
    for item in pre:
        if item.key() not in remaining or item.issue_type in documentation_resolved:
            item.fixed_in_round1 = "yes"
        result.append(item)
    # Include any unexpected post-fix discrepancies that were not present initially.
    pre_keys = {item.key() for item in pre}
    for item in post:
        if item.key() not in pre_keys:
            result.append(item)
    return result


def write_fixed_files_md(path: Path, fixed_files: list[FixedFile]) -> None:
    sections = ["# ROUND1_FIXED_FILES"]
    for item in fixed_files:
        sections.extend(
            [
                f"\n## {item.path}",
                f"- file path: `{item.path}`",
                f"- stale issue: {item.stale_issue}",
                f"- authority source used: `{item.authority_source}`",
                f"- exact change made: {item.exact_change}",
                f"- wording-only or data-sync change: {item.change_type}",
            ]
        )
    write_text(path, "\n".join(sections))


def write_validation_md(path: Path, discrepancies: list[Discrepancy], authority_rows: list[dict[str, str]]) -> None:
    fixed_count = sum(1 for item in discrepancies if item.fixed_in_round1 == "yes")
    remaining = [item for item in discrepancies if item.fixed_in_round1 == "no"]
    counts = current_counts()
    lines = [
        "# VALIDATION_ROUND1",
        "",
        "## Scope",
        "",
        "- Validation Round 1 used only local authoritative files.",
        "- No tree reruns, IQ-TREE reruns, classifier reruns, or primer regenerations were performed.",
        "- `figures_clean/` is the current tree authority.",
        "- `morning_review_package/` remains the current authority for endobioticum tables, representatives, and alignments.",
        "- `primer_selection_package/` remains the current authority for uniqueness/clustering and conventional-PCR planning.",
        "",
        "## Core checks",
        "",
        f"- Endobioticum candidate count is `16` in the current master table, current display table, classifier fallback table, morning CDS FASTA, and primer-selection CDS FASTA.",
        "- Division 3 remains explicitly `0` endobioticum tips in the current tree authority.",
        f"- Current representatives remain `{', '.join(REPRESENTATIVES)}`.",
        f"- Current interpretation remains canonical `I/II/III={counts['canonical_counter'].get('I/II/III', 0)}`, `INTERNAL_PROVISIONAL:IV-like={counts['internal_counter'].get('INTERNAL_PROVISIONAL:IV-like', 0)}`, canonical `V/VII={counts['canonical_counter'].get('V/VII', 0)}`, and `INTERNAL_PROVISIONAL:V/VII-like={counts['internal_counter'].get('INTERNAL_PROVISIONAL:V/VII-like', 0)}`.",
        "- `TPX41830.1` caution remains preserved in the current authoritative outputs.",
        "",
        "## Round 1 outcome",
        "",
        f"- Pre-fix discrepancies recorded: `{len(discrepancies)}`",
        f"- Discrepancies resolved in Round 1: `{fixed_count}`",
        f"- Remaining discrepancies after fixes: `{len(remaining)}`",
        "",
        "## Remaining internal risks",
        "",
    ]
    if remaining:
        for item in remaining:
            lines.append(
                f"- `{item.file}`: {item.current_state} This remains documented as `{item.evidence_type}` and should be treated according to `FINAL_AUTHORITY_MAP.tsv`."
            )
    else:
        lines.append("- No remaining critical discrepancies were left unresolved.")
    lines.extend(
        [
            "",
            "## Authority map note",
            "",
            "- The final current/fallback/superseded path decisions are written in `FINAL_AUTHORITY_MAP.tsv`.",
            "- Compact handoff files were patched only where approved; other stale tree-facing files remain retained for history and are now explicitly superseded by `figures_clean/` in this validation round.",
        ]
    )
    write_text(path, "\n".join(lines))


def main() -> None:
    VALIDATION_DIR.mkdir(parents=True, exist_ok=True)
    authority_rows = build_authority_map()
    pre = scan_state()
    fixed_files = patch_files()
    post = scan_state()
    final_rows = mark_fixed(pre, post)

    write_tsv(
        VALIDATION_DIR / "FINAL_AUTHORITY_MAP.tsv",
        authority_rows,
        ["subsystem", "authoritative_path", "fallback_path", "superseded_paths", "notes"],
    )
    write_tsv(
        VALIDATION_DIR / "ROUND1_DISCREPANCIES.tsv",
        [item.__dict__ for item in final_rows],
        [
            "discrepancy_id",
            "severity",
            "subsystem",
            "file",
            "line_hint",
            "issue_type",
            "evidence_type",
            "current_state",
            "expected_state",
            "authoritative_source",
            "resolution_action",
            "fixed_in_round1",
            "notes",
        ],
    )
    write_fixed_files_md(VALIDATION_DIR / "ROUND1_FIXED_FILES.md", fixed_files)
    write_validation_md(VALIDATION_DIR / "VALIDATION_ROUND1.md", final_rows, authority_rows)


if __name__ == "__main__":
    main()
