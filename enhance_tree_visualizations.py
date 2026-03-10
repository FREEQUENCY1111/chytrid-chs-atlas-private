#!/usr/bin/env python
"""Enhance today's CHS tree visuals for supervisor presentation."""

from __future__ import annotations

import csv
import os
import tempfile
from collections import Counter
from copy import deepcopy
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

TARGET_SPECIES = "Synchytrium endobioticum"
DELIVERABLE_ROOT = Path(__file__).resolve().parent / "todays_deliverables"
TREES_DIR = DELIVERABLE_ROOT / "trees"
TABLES_DIR = DELIVERABLE_ROOT / "tables"
ENHANCED_DIR = TREES_DIR / "enhanced"
MANIFEST_PATH = DELIVERABLE_ROOT / "manifests" / "tree_enhancement_manifest.tsv"
SUMMARY_PATH = DELIVERABLE_ROOT / "summaries" / "TREE_ENHANCEMENT_SUMMARY.md"

DIVISION_COLORS = {
    "1": "#1f77b4",
    "2": "#ff7f0e",
    "3": "#2ca02c",
    "": "#7f7f7f",
}

CLASS_COLORS = {
    "I/II/III": "#d6eaf8",
    "IV": "#fde0c5",
    "V/VII": "#f5b7b1",
    "V/VII-like": "#fadbd8",
    "VI": "#d4efdf",
    "Unclassified": "#e5e7e9",
}

PRESENTATION_SPECS = [
    {
        "stem": "i_ii_iii_cs2",
        "title": "Division 1 / `i_ii_iii_cs2` CS2 Tree",
        "tree": TREES_DIR / "i_ii_iii_cs2_tree.nwk",
        "tip_metadata": TABLES_DIR / "i_ii_iii_cs2_tip_metadata.tsv",
        "division": "1",
    },
    {
        "stem": "iv_cs2__v_vii_cs2__v_vii_like_cs2",
        "title": "Division 2 Combined CS2 Tree",
        "tree": TREES_DIR / "iv_cs2__v_vii_cs2__v_vii_like_cs2_tree.nwk",
        "tip_metadata": TABLES_DIR / "iv_cs2__v_vii_cs2__v_vii_like_cs2_tip_metadata.tsv",
        "division": "2",
    },
    {
        "stem": "vi_cs2",
        "title": "Division 3 / `vi_cs2` CS2 Tree",
        "tree": TREES_DIR / "vi_cs2_tree.nwk",
        "tip_metadata": TABLES_DIR / "vi_cs2_tip_metadata.tsv",
        "division": "3",
    },
]

ENDOBIOTICUM_SPEC = {
    "stem": "endobioticum_only_tree",
    "title": "Synchytrium endobioticum CHS-only CS2 Tree",
    "tree": TREES_DIR / "endobioticum_only_tree.nwk",
    "tip_metadata": TABLES_DIR / "endobioticum_only_tip_metadata.tsv",
}


@dataclass
class ManifestRow:
    output_file: str
    generated: str
    source_files: str
    file_size_bytes: str
    tip_count: str
    highlighted_tip_count: str
    notes: str


def load_tsv_rows(path: Path) -> List[Dict[str, str]]:
    with open(path, "r", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return [dict(row) for row in reader]


def write_tsv(path: Path, columns: Sequence[str], rows: Sequence[Dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(columns), delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({column: row.get(column, "") for column in columns})


def write_markdown(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(text)


def load_tree(tree_path: Path):
    os.environ.setdefault("MPLCONFIGDIR", tempfile.mkdtemp(prefix="chs_mpl_"))
    from Bio import Phylo

    tree = Phylo.read(str(tree_path), "newick")
    try:
        tree.root_at_midpoint()
    except Exception:
        pass
    tree.ladderize()
    return tree


def prune_tree_to_ids(tree: Any, keep_ids: Sequence[str]) -> Any:
    pruned = deepcopy(tree)
    keep = set(keep_ids)
    for terminal in list(pruned.get_terminals()):
        if str(terminal.name) not in keep:
            try:
                pruned.prune(terminal)
            except Exception:
                pass
    return pruned


def species_rows(rows: Sequence[Dict[str, str]], species: str = TARGET_SPECIES) -> List[Dict[str, str]]:
    return [row for row in rows if row.get("species", "").lower() == species.lower()]


def class_value(row: Dict[str, str]) -> str:
    return row.get("putative_class") or row.get("chs_class") or "Unclassified"


def division_value(row: Dict[str, str], default_division: str = "") -> str:
    return row.get("division") or default_division


def figure_modules():
    os.environ.setdefault("MPLCONFIGDIR", tempfile.mkdtemp(prefix="chs_mpl_"))
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.gridspec import GridSpec
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    from Bio import Phylo

    plt.rcParams.update(
        {
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "font.size": 10,
            "axes.titlesize": 15,
            "axes.titleweight": "bold",
            "savefig.bbox": "tight",
        }
    )
    return plt, GridSpec, Line2D, Patch, Phylo


def add_summary_panel(
    ax: Any,
    title: str,
    subtitle: str,
    total_tips: int,
    highlighted_rows: Sequence[Dict[str, str]],
    detail_rows: Sequence[Dict[str, str]],
    note: str,
) -> None:
    class_counts = Counter(class_value(row) for row in detail_rows)
    ax.axis("off")
    y = 0.98
    ax.text(0.0, y, title, fontsize=15, fontweight="bold", va="top")
    y -= 0.08
    ax.text(0.0, y, subtitle, fontsize=10, color="#555555", va="top")
    y -= 0.12
    ax.text(0.0, y, f"Total tips: {total_tips}", fontsize=11, fontweight="bold", va="top")
    y -= 0.06
    ax.text(0.0, y, f"{TARGET_SPECIES} tips: {len(highlighted_rows)}", fontsize=11, fontweight="bold", va="top")
    y -= 0.1
    ax.text(0.0, y, "Target class distribution", fontsize=11, fontweight="bold", va="top")
    y -= 0.06
    if class_counts:
        for class_name, count in sorted(class_counts.items()):
            ax.text(0.02, y, f"{class_name}: {count}", fontsize=10, va="top")
            y -= 0.05
    else:
        ax.text(0.02, y, "Absent from this partition", fontsize=10, color="#7a4a00", va="top")
        y -= 0.06
    y -= 0.02
    ax.text(0.0, y, "Notes", fontsize=11, fontweight="bold", va="top")
    y -= 0.06
    ax.text(
        0.0,
        y,
        note,
        fontsize=9.5,
        color="#444444",
        va="top",
        wrap=True,
    )


def render_overview(spec: Dict[str, str]) -> List[ManifestRow]:
    plt, GridSpec, Line2D, Patch, Phylo = figure_modules()
    tree = load_tree(spec["tree"])
    tip_rows = load_tsv_rows(spec["tip_metadata"])
    highlight_rows = species_rows(tip_rows)
    highlight_ids = {row["sequence_id"] for row in highlight_rows}
    total_tips = len(tree.get_terminals())

    for terminal in tree.get_terminals():
        name = str(terminal.name or "")
        terminal.color = "#d4d7dc"
        if name in highlight_ids:
            terminal.color = "#c62828"

    fig = plt.figure(figsize=(18, max(10, min(40, 5 + total_tips * 0.06))), dpi=200)
    gs = GridSpec(1, 2, width_ratios=[4.8, 1.6], figure=fig)
    ax_tree = fig.add_subplot(gs[0, 0])
    ax_stats = fig.add_subplot(gs[0, 1])

    def label_func(clade: Any) -> Optional[str]:
        if not clade.is_terminal():
            return None
        name = str(clade.name or "")
        return name if name in highlight_ids else None

    Phylo.draw(tree, axes=ax_tree, do_show=False, label_func=label_func, show_confidence=False)
    for text in ax_tree.texts:
        seq_id = text.get_text().strip()
        if seq_id in highlight_ids:
            row = next(item for item in highlight_rows if item["sequence_id"] == seq_id)
            fill = CLASS_COLORS.get(class_value(row), "#fee0d2")
            text.set_color("#8b0000")
            text.set_fontweight("bold")
            text.set_bbox(dict(facecolor=fill, edgecolor="#8b0000", boxstyle="round,pad=0.18"))

    subtitle = "FastTree SH-like local support values; midpoint-rooted for display only"
    note = (
        f"{TARGET_SPECIES} is highlighted in red with class-colored label boxes."
        if highlight_rows
        else f"{TARGET_SPECIES} is absent from this partition; no highlight was applied."
    )
    ax_tree.set_title(f"{spec['title']}\n{subtitle}", pad=18)
    add_summary_panel(ax_stats, spec["title"], subtitle, total_tips, highlight_rows, highlight_rows, note)

    legend_handles = [
        Line2D([0], [0], color="#c62828", lw=2, label=f"{TARGET_SPECIES} branches"),
        Line2D([0], [0], color="#d4d7dc", lw=2, label="Other branches"),
    ]
    legend_handles.extend(
        Patch(facecolor=color, edgecolor="#666666", label=class_name)
        for class_name, color in CLASS_COLORS.items()
        if any(class_value(row) == class_name for row in highlight_rows)
    )
    ax_stats.legend(handles=legend_handles, loc="lower left", frameon=True, title="Highlight scheme")

    svg_path = ENHANCED_DIR / f"{spec['stem']}_presentation.svg"
    pdf_path = ENHANCED_DIR / f"{spec['stem']}_presentation.pdf"
    svg_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(svg_path)
    fig.savefig(pdf_path)
    plt.close(fig)

    return [
        ManifestRow(
            output_file=str(svg_path),
            generated="yes",
            source_files=f"{spec['tree']}; {spec['tip_metadata']}",
            file_size_bytes=str(svg_path.stat().st_size),
            tip_count=str(total_tips),
            highlighted_tip_count=str(len(highlight_rows)),
            notes=note,
        ),
        ManifestRow(
            output_file=str(pdf_path),
            generated="yes",
            source_files=f"{spec['tree']}; {spec['tip_metadata']}",
            file_size_bytes=str(pdf_path.stat().st_size),
            tip_count=str(total_tips),
            highlighted_tip_count=str(len(highlight_rows)),
            notes=note,
        ),
    ]


def render_detail_view(spec: Dict[str, str]) -> List[ManifestRow]:
    plt, GridSpec, Line2D, Patch, Phylo = figure_modules()
    tree = load_tree(spec["tree"])
    tip_rows = load_tsv_rows(spec["tip_metadata"])
    highlight_rows = species_rows(tip_rows)
    highlight_ids = [row["sequence_id"] for row in highlight_rows]

    svg_path = ENHANCED_DIR / f"{spec['stem']}_detail_endobioticum.svg"
    pdf_path = ENHANCED_DIR / f"{spec['stem']}_detail_endobioticum.pdf"
    svg_path.parent.mkdir(parents=True, exist_ok=True)

    if not highlight_rows:
        fig = plt.figure(figsize=(10, 5), dpi=200)
        ax = fig.add_subplot(1, 1, 1)
        ax.axis("off")
        ax.text(0.02, 0.9, spec["title"], fontsize=15, fontweight="bold", va="top")
        ax.text(
            0.02,
            0.68,
            f"{TARGET_SPECIES} has 0 tips in this partition.\nThe overview figure is still valid, but no species-only detail subtree exists here.",
            fontsize=12,
            va="top",
        )
        ax.text(0.02, 0.38, "FastTree SH-like local support values; midpoint-rooted for display only", fontsize=10, color="#555555")
        fig.savefig(svg_path)
        fig.savefig(pdf_path)
        plt.close(fig)
        note = f"{TARGET_SPECIES} absent from partition; generated an explicit absence detail panel."
        return [
            ManifestRow(str(svg_path), "yes", f"{spec['tree']}; {spec['tip_metadata']}", str(svg_path.stat().st_size), "0", "0", note),
            ManifestRow(str(pdf_path), "yes", f"{spec['tree']}; {spec['tip_metadata']}", str(pdf_path.stat().st_size), "0", "0", note),
        ]

    detail_tree = prune_tree_to_ids(tree, highlight_ids)
    fig = plt.figure(figsize=(16, max(6, 2.2 + len(highlight_rows) * 0.65)), dpi=200)
    gs = GridSpec(1, 2, width_ratios=[4.0, 2.1], figure=fig)
    ax_tree = fig.add_subplot(gs[0, 0])
    ax_info = fig.add_subplot(gs[0, 1])

    for terminal in detail_tree.get_terminals():
        name = str(terminal.name or "")
        row = next(item for item in highlight_rows if item["sequence_id"] == name)
        terminal.color = DIVISION_COLORS.get(division_value(row, spec.get("division", "")), "#555555")

    Phylo.draw(detail_tree, axes=ax_tree, do_show=False, label_func=lambda clade: clade.name if clade.is_terminal() else None, show_confidence=False)
    for text in ax_tree.texts:
        seq_id = text.get_text().strip()
        row = next(item for item in highlight_rows if item["sequence_id"] == seq_id)
        fill = CLASS_COLORS.get(class_value(row), "#f3f3f3")
        text.set_color(DIVISION_COLORS.get(division_value(row, spec.get("division", "")), "#333333"))
        text.set_fontweight("bold")
        text.set_bbox(dict(facecolor=fill, edgecolor="#444444", boxstyle="round,pad=0.2"))

    subtitle = "Species-only detail view; FastTree SH-like local support values; midpoint-rooted for display only"
    ax_tree.set_title(f"{spec['title']}\n{subtitle}", pad=16)
    note = "Labels are sequence IDs; text color encodes division and boxes encode putative class."
    add_summary_panel(ax_info, "Detail view", subtitle, len(highlight_rows), highlight_rows, highlight_rows, note)
    legend_handles = [
        Line2D([0], [0], color=color, lw=2, label=f"Division {division}")
        for division, color in DIVISION_COLORS.items()
        if division and any(division_value(row, spec.get('division', '')) == division for row in highlight_rows)
    ]
    legend_handles.extend(
        Patch(facecolor=color, edgecolor="#666666", label=class_name)
        for class_name, color in CLASS_COLORS.items()
        if any(class_value(row) == class_name for row in highlight_rows)
    )
    ax_info.legend(handles=legend_handles, loc="lower left", frameon=True, title="Division / putative class")

    fig.savefig(svg_path)
    fig.savefig(pdf_path)
    plt.close(fig)
    return [
        ManifestRow(str(svg_path), "yes", f"{spec['tree']}; {spec['tip_metadata']}", str(svg_path.stat().st_size), str(len(highlight_rows)), str(len(highlight_rows)), note),
        ManifestRow(str(pdf_path), "yes", f"{spec['tree']}; {spec['tip_metadata']}", str(pdf_path.stat().st_size), str(len(highlight_rows)), str(len(highlight_rows)), note),
    ]


def render_endobioticum_presentation() -> List[ManifestRow]:
    plt, GridSpec, Line2D, Patch, Phylo = figure_modules()
    spec = ENDOBIOTICUM_SPEC
    tree = load_tree(spec["tree"])
    tip_rows = load_tsv_rows(spec["tip_metadata"])
    total_tips = len(tree.get_terminals())

    for terminal in tree.get_terminals():
        name = str(terminal.name or "")
        row = next(item for item in tip_rows if item["sequence_id"] == name)
        terminal.color = DIVISION_COLORS.get(division_value(row), "#555555")

    fig = plt.figure(figsize=(18, 11), dpi=200)
    gs = GridSpec(1, 2, width_ratios=[4.2, 1.8], figure=fig)
    ax_tree = fig.add_subplot(gs[0, 0])
    ax_stats = fig.add_subplot(gs[0, 1])

    Phylo.draw(tree, axes=ax_tree, do_show=False, label_func=lambda clade: clade.name if clade.is_terminal() else None, show_confidence=False)
    for text in ax_tree.texts:
        seq_id = text.get_text().strip()
        row = next(item for item in tip_rows if item["sequence_id"] == seq_id)
        fill = CLASS_COLORS.get(class_value(row), "#f3f3f3")
        text.set_color(DIVISION_COLORS.get(division_value(row), "#333333"))
        text.set_fontweight("bold")
        text.set_bbox(dict(facecolor=fill, edgecolor="#444444", boxstyle="round,pad=0.2"))

    subtitle = "Division encoded by text color; putative class encoded by label fill; midpoint-rooted for display only"
    ax_tree.set_title(f"{spec['title']}\nFastTree SH-like local support values; {subtitle}", pad=16)
    add_summary_panel(
        ax_stats,
        spec["title"],
        subtitle,
        total_tips,
        tip_rows,
        tip_rows,
        "This view contains only `Synchytrium endobioticum` candidates from the authoritative v6 atlas.",
    )
    legend_handles = [
        Line2D([0], [0], color=color, lw=2, label=f"Division {division}")
        for division, color in DIVISION_COLORS.items()
        if division and any(division_value(row) == division for row in tip_rows)
    ]
    legend_handles.extend(
        Patch(facecolor=color, edgecolor="#666666", label=class_name)
        for class_name, color in CLASS_COLORS.items()
        if any(class_value(row) == class_name for row in tip_rows)
    )
    ax_stats.legend(handles=legend_handles, loc="lower left", frameon=True, title="Legend")

    svg_path = ENHANCED_DIR / "endobioticum_only_tree_presentation.svg"
    pdf_path = ENHANCED_DIR / "endobioticum_only_tree_presentation.pdf"
    fig.savefig(svg_path)
    fig.savefig(pdf_path)
    plt.close(fig)
    note = "Enhanced endobioticum-only presentation tree with division-colored labels and class-coded boxes."
    return [
        ManifestRow(str(svg_path), "yes", f"{spec['tree']}; {spec['tip_metadata']}", str(svg_path.stat().st_size), str(total_tips), str(total_tips), note),
        ManifestRow(str(pdf_path), "yes", f"{spec['tree']}; {spec['tip_metadata']}", str(pdf_path.stat().st_size), str(total_tips), str(total_tips), note),
    ]


def build_summary(rows: Sequence[ManifestRow]) -> str:
    lines = [
        "# Tree Enhancement Summary",
        "",
        f"Target species: `{TARGET_SPECIES}`",
        f"Source deliverables root: `{DELIVERABLE_ROOT}`",
        "",
        "## Completion Status",
        "",
        "- Vector outputs generated: `yes`",
        "- Enhanced species highlighting generated: `yes`",
        "- Statistics side panels added: `yes`",
        "- Species-detail views generated: `yes`",
        "- Endobioticum-only presentation tree enhanced: `yes`",
        "",
        "## Output Notes",
        "",
        "- All enhanced views were regenerated from the delivered Newick trees and tip metadata, not from raster PNG post-processing.",
        "- FastTree support is labeled as SH-like local support values.",
        "- Division 3 correctly remains an absence-highlight case for `Synchytrium endobioticum`.",
        "",
        "## Generated Files",
        "",
    ]
    for row in rows:
        lines.append(f"- `{Path(row.output_file).name}`: {row.notes}")
    return "\n".join(lines) + "\n"


def main() -> int:
    ENHANCED_DIR.mkdir(parents=True, exist_ok=True)
    manifest_rows: List[ManifestRow] = []
    for spec in PRESENTATION_SPECS:
        manifest_rows.extend(render_overview(spec))
        manifest_rows.extend(render_detail_view(spec))
    manifest_rows.extend(render_endobioticum_presentation())

    write_tsv(
        MANIFEST_PATH,
        list(ManifestRow.__annotations__.keys()),
        [row.__dict__ for row in manifest_rows],
    )
    write_markdown(SUMMARY_PATH, build_summary(manifest_rows))
    print(ENHANCED_DIR)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
