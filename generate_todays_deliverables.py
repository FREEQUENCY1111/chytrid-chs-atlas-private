#!/usr/bin/env python
"""Generate today's CHS atlas deliverables from the authoritative v6 atlas only."""

from __future__ import annotations

import csv
import json
import math
import os
import shutil
import tempfile
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

from chs_atlas import (
    AtlasDatabase,
    FastaRecord,
    fetch_species_candidate_rows,
    run_fasttree_alignment,
    run_mafft_alignment,
    write_fasta_records,
)

AUTHORITATIVE_ATLAS_DIR = Path("/tmp/chs_atlas_build_hmm_v6_final")
AUTHORITATIVE_DB = AUTHORITATIVE_ATLAS_DIR / "atlas.sqlite"
AUTHORITATIVE_PHYLOGENY_DIR = AUTHORITATIVE_ATLAS_DIR / "atlas_phylogeny_run_20260309T150144Z_5c0319db"
AUTHORITATIVE_COORDINATES = Path(__file__).resolve().parent / "chs_protein_coordinates.tsv"
SPECIES_NAME = "Synchytrium endobioticum"

PARTITION_TO_DIVISION = {
    "i_ii_iii_cs2": "1",
    "iv_cs2": "2",
    "v_vii_cs2": "2",
    "v_vii_like_cs2": "2",
    "vi_cs2": "3",
    "unclassified_cs2": "",
}

CLASS_TO_PARTITION = {
    "I/II/III": "i_ii_iii_cs2",
    "IV": "iv_cs2",
    "V/VII": "v_vii_cs2",
    "V/VII-like": "v_vii_like_cs2",
    "VI": "vi_cs2",
    "Unclassified": "unclassified_cs2",
}

DIVISION_COLORS = {
    "1": "#1f77b4",
    "2": "#ff7f0e",
    "3": "#2ca02c",
    "": "#757575",
}

CLASS_COLORS = {
    "I/II/III": "#c6dbef",
    "IV": "#fdd0a2",
    "V/VII": "#f4a3a8",
    "V/VII-like": "#f7c6d0",
    "VI": "#c7e9c0",
    "Unclassified": "#d9d9d9",
}


@dataclass
class OutputRecord:
    expected_output: str
    generated: str
    source_files: str
    file_size_bytes: str
    record_or_tip_count: str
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


def render_tree(
    tree_path: Path,
    tip_rows: List[Dict[str, str]],
    png_path: Path,
    pdf_path: Path,
    title: str,
    note: str,
    highlight_species: Optional[str] = None,
    highlight_ids: Optional[Sequence[str]] = None,
    label_mode: str = "auto",
    class_colors: Optional[Dict[str, str]] = None,
    division_colors: Optional[Dict[str, str]] = None,
    legend_title: Optional[str] = None,
) -> int:
    os.environ.setdefault("MPLCONFIGDIR", tempfile.mkdtemp(prefix="chs_mpl_"))
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    from Bio import Phylo

    species_by_id = {str(row["sequence_id"]): str(row.get("species", "")) for row in tip_rows}
    class_by_id = {str(row["sequence_id"]): str(row.get("putative_class", row.get("chs_class", ""))) for row in tip_rows}
    division_by_id = {str(row["sequence_id"]): str(row.get("division", "")) for row in tip_rows}

    requested_highlight_ids = set(highlight_ids or [])
    species_highlight_ids = {
        sequence_id
        for sequence_id, species in species_by_id.items()
        if highlight_species and species.lower() == highlight_species.lower()
    }
    active_highlights = requested_highlight_ids | species_highlight_ids

    tree = Phylo.read(str(tree_path), "newick")
    try:
        tree.root_at_midpoint()
    except Exception:
        pass

    tip_count = len(tree.get_terminals())
    if label_mode == "auto":
        if class_colors or division_colors:
            label_mode = "all"
        elif active_highlights:
            label_mode = "highlight_only"
        elif tip_count <= 40:
            label_mode = "all"
        else:
            label_mode = "none"

    for clade in tree.find_clades():
        if not clade.is_terminal():
            continue
        sequence_id = str(clade.name or "")
        if sequence_id in active_highlights:
            clade.color = "#C62828"
        elif division_colors:
            clade.color = division_colors.get(division_by_id.get(sequence_id, ""), "#757575")

    def label_func(clade: Any) -> Optional[str]:
        if not clade.is_terminal():
            return None
        sequence_id = str(clade.name or "")
        if label_mode == "none":
            return None
        if label_mode == "highlight_only":
            return sequence_id if sequence_id in active_highlights else None
        return sequence_id

    figure_height = max(10.0, min(60.0, 4.0 + tip_count * 0.14))
    figure_width = 20.0 if tip_count > 40 else 14.0
    fig = plt.figure(figsize=(figure_width, figure_height), dpi=200)
    ax = fig.add_subplot(1, 1, 1)
    Phylo.draw(tree, axes=ax, do_show=False, label_func=label_func, show_confidence=False)

    for text in ax.texts:
        sequence_id = text.get_text().strip()
        if not sequence_id:
            continue
        putative_class = class_by_id.get(sequence_id, "")
        division = division_by_id.get(sequence_id, "")
        if sequence_id in active_highlights:
            text.set_color("#C62828")
            text.set_fontweight("bold")
            text.set_bbox(dict(facecolor="#FFE0B2", edgecolor="#C62828", boxstyle="round,pad=0.15"))
            continue
        if division_colors:
            text.set_color(division_colors.get(division, "#424242"))
        if class_colors:
            text.set_bbox(
                dict(
                    facecolor=class_colors.get(putative_class, "#ECECEC"),
                    edgecolor="#616161",
                    boxstyle="round,pad=0.12",
                )
            )

    ax.set_title(
        f"{title}\nFastTree SH-like local support values; midpoint-rooted for display only",
        fontsize=16,
        pad=18,
    )
    ax.text(0.01, 1.01, note, transform=ax.transAxes, ha="left", va="bottom", fontsize=11, color="#5D4037")

    legend_handles: List[Any] = []
    if division_colors:
        for division, color in division_colors.items():
            label = f"Division {division}" if division else "Division unavailable"
            legend_handles.append(Line2D([0], [0], color=color, lw=2, label=label))
    if class_colors:
        for chs_class, color in class_colors.items():
            legend_handles.append(Patch(facecolor=color, edgecolor="#616161", label=chs_class))
    if legend_handles:
        ax.legend(
            handles=legend_handles,
            title=legend_title or "Legend",
            loc="upper left",
            bbox_to_anchor=(1.02, 1.0),
            borderaxespad=0.0,
            frameon=True,
        )

    plt.tight_layout()
    png_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(png_path, bbox_inches="tight")
    fig.savefig(pdf_path, bbox_inches="tight")
    plt.close(fig)
    return tip_count


def copy_partition_tree_with_validation(
    partition_stem: str,
    tree_source: Path,
    metadata_source: Path,
    deliverable_tree_nwk: Path,
) -> Tuple[List[Dict[str, str]], int, str]:
    if not tree_source.exists():
        raise FileNotFoundError(f"Missing tree source: {tree_source}")
    if not metadata_source.exists():
        raise FileNotFoundError(f"Missing tip metadata source: {metadata_source}")

    import matplotlib

    matplotlib.use("Agg")
    from Bio import Phylo

    tip_rows = load_tsv_rows(metadata_source)
    tree = Phylo.read(str(tree_source), "newick")
    tip_count = len(tree.get_terminals())
    deliverable_tree_nwk.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(tree_source, deliverable_tree_nwk)
    note = f"Validated source {partition_stem}: exists, readable, {tip_count} tips, {tree_source.stat().st_size} bytes."
    return tip_rows, tip_count, note


def build_combined_division2_tree(
    raw_fasta_sources: Sequence[Path],
    tip_metadata_sources: Sequence[Path],
    combined_tree_path: Path,
    combined_tip_path: Path,
) -> Tuple[List[Dict[str, str]], int, str]:
    combined_tree_path.parent.mkdir(parents=True, exist_ok=True)
    combined_tip_path.parent.mkdir(parents=True, exist_ok=True)
    raw_combined = combined_tree_path.with_suffix(".raw.fasta")
    aligned_combined = combined_tree_path.with_suffix(".aligned.fasta")

    fasta_lines: List[str] = []
    for source in raw_fasta_sources:
        if not source.exists():
            raise FileNotFoundError(f"Missing raw CS2 fasta: {source}")
        fasta_lines.append(source.read_text(encoding="utf-8"))
    raw_combined.write_text("\n".join(fasta_lines), encoding="utf-8")
    run_mafft_alignment(raw_combined, aligned_combined)
    run_fasttree_alignment(aligned_combined, combined_tree_path)

    tip_rows: List[Dict[str, str]] = []
    seen_rows = set()
    for source in tip_metadata_sources:
        for row in load_tsv_rows(source):
            key = tuple(sorted(row.items()))
            if key in seen_rows:
                continue
            seen_rows.add(key)
            tip_rows.append(row)
    write_tsv(combined_tip_path, tip_rows[0].keys() if tip_rows else [], tip_rows)

    import matplotlib

    matplotlib.use("Agg")
    from Bio import Phylo

    tree = Phylo.read(str(combined_tree_path), "newick")
    tip_count = len(tree.get_terminals())
    note = (
        "Built a Division 2 combined tree from authoritative partitions "
        "iv_cs2, v_vii_cs2, and v_vii_like_cs2 only."
    )
    return tip_rows, tip_count, note


def fetch_endobioticum_cs2_records(db: AtlasDatabase) -> Tuple[List[FastaRecord], List[Dict[str, str]]]:
    rows = db.fetch_rows(
        """
        SELECT p.sequence_id, p.sequence, p.domain_architecture, p.chs_class, p.class_call_confidence,
               s.species_name, d.start_coord, d.end_coord
        FROM proteins p
        JOIN species s ON s.species_id = p.species_id
        JOIN domain_hits d ON d.run_id = p.run_id AND d.sequence_id = p.sequence_id
        WHERE p.is_chs_candidate = 1
          AND lower(s.species_name) = lower(?)
          AND d.domain_name = 'CS2'
          AND d.state = 'PRESENT'
        ORDER BY p.sequence_id
        """,
        (SPECIES_NAME,),
    )
    records: List[FastaRecord] = []
    tip_rows: List[Dict[str, str]] = []
    for row in rows:
        start = int(row["start_coord"])
        end = int(row["end_coord"])
        sequence = str(row["sequence"])
        cs2_sequence = sequence[start - 1 : end]
        sequence_id = str(row["sequence_id"])
        records.append(FastaRecord(id=sequence_id, description=f"{sequence_id} [{SPECIES_NAME}]", seq=cs2_sequence))
        chs_class = str(row["chs_class"])
        tip_rows.append(
            {
                "sequence_id": sequence_id,
                "species": SPECIES_NAME,
                "putative_class": chs_class,
                "division": PARTITION_TO_DIVISION.get(CLASS_TO_PARTITION.get(chs_class, ""), ""),
                "partition": CLASS_TO_PARTITION.get(chs_class, ""),
                "domain_architecture": str(row["domain_architecture"]),
                "class_call_confidence": str(row["class_call_confidence"]),
            }
        )
    return records, tip_rows


def build_endobioticum_tree(tree_path: Path, tip_metadata_path: Path, db: AtlasDatabase) -> Tuple[List[Dict[str, str]], int]:
    records, tip_rows = fetch_endobioticum_cs2_records(db)
    raw_fasta = tree_path.with_suffix(".raw.fasta")
    aligned_fasta = tree_path.with_suffix(".aligned.fasta")
    write_fasta_records(records, raw_fasta)
    run_mafft_alignment(raw_fasta, aligned_fasta)
    run_fasttree_alignment(aligned_fasta, tree_path)
    write_tsv(tip_metadata_path, tip_rows[0].keys() if tip_rows else [], tip_rows)

    import matplotlib

    matplotlib.use("Agg")
    from Bio import Phylo

    tree = Phylo.read(str(tree_path), "newick")
    return tip_rows, len(tree.get_terminals())


def load_coordinate_rows() -> List[Dict[str, str]]:
    rows = load_tsv_rows(AUTHORITATIVE_COORDINATES)
    filtered = [row for row in rows if row.get("organism_name") == SPECIES_NAME]
    deduped: List[Dict[str, str]] = []
    seen = set()
    for row in filtered:
        key = tuple(sorted(row.items()))
        if key in seen:
            continue
        seen.add(key)
        deduped.append(row)
    return deduped


def coordinate_groups(rows: Sequence[Dict[str, str]]) -> Dict[str, List[Dict[str, str]]]:
    grouped: Dict[str, List[Dict[str, str]]] = defaultdict(list)
    for row in rows:
        grouped[str(row["protein_accession"])].append(row)
    return grouped


def provisional_flag(candidate: Dict[str, Any]) -> str:
    if candidate.get("chs_class") == "I/II/III":
        return "supported_v6_local_custom_CS1_model"
    return "supported_v6_local_profile_evidence"


def mapping_summary(rows: Sequence[Dict[str, str]]) -> Tuple[str, str, str]:
    if not rows:
        return "", "", ""
    accessions = sorted({row["nucleotide_accession"] for row in rows if row.get("nucleotide_accession")})
    coord_summaries = []
    span_summaries = []
    for row in rows:
        start = row.get("cds_start", "")
        end = row.get("cds_stop", "")
        strand = row.get("strand", "")
        if start and end:
            coord_summaries.append(f"{row['nucleotide_accession']}:{start}-{end}({strand})")
            span_summaries.append(str(abs(int(end) - int(start)) + 1))
    return ";".join(accessions), ";".join(coord_summaries), ";".join(span_summaries)


def build_candidate_table(
    db: AtlasDatabase,
    coordinate_lookup: Dict[str, List[Dict[str, str]]],
    path: Path,
) -> List[Dict[str, Any]]:
    candidates = fetch_species_candidate_rows(db, SPECIES_NAME, None, top=None)
    rows: List[Dict[str, Any]] = []
    for candidate in candidates:
        mappings = coordinate_lookup.get(str(candidate["sequence_id"]), [])
        nucleotide_accessions, cds_coords, nt_lengths = mapping_summary(mappings)
        rows.append(
            {
                "sequence_id": candidate["sequence_id"],
                "accession": candidate["accession"],
                "species": candidate["species"],
                "putative_class": candidate["chs_class"],
                "division": candidate["division"],
                "partition": CLASS_TO_PARTITION.get(str(candidate["chs_class"]), ""),
                "domain_architecture": candidate["domain_architecture"],
                "CS1N_status": candidate.get("CS1N_state", ""),
                "CS1_status": candidate.get("CS1_state", ""),
                "CS2_status": candidate.get("CS2_state", ""),
                "Cyt_b5_status": candidate.get("Cyt_b5_state", ""),
                "MMD_status": candidate.get("MMD_state", ""),
                "DEK_status": candidate.get("DEK_state", ""),
                "class_call_confidence": candidate.get("class_call_confidence", ""),
                "class_call_note": candidate.get("class_call_note", ""),
                "provisional_evidence_flag": provisional_flag(candidate),
                "nucleotide_mapping_count": len(mappings),
                "nucleotide_accession": nucleotide_accessions,
                "cds_coordinates": cds_coords,
                "nucleotide_span_nt_lengths": nt_lengths,
                "protein_length": candidate["seq_length"],
            }
        )
    columns = list(rows[0].keys()) if rows else []
    write_tsv(path, columns, rows)
    return rows


def build_nucleotide_targets_table(
    candidates: Sequence[Dict[str, Any]],
    coordinate_lookup: Dict[str, List[Dict[str, str]]],
    path: Path,
) -> List[Dict[str, Any]]:
    rows: List[Dict[str, Any]] = []
    for candidate in candidates:
        mappings = coordinate_lookup.get(str(candidate["sequence_id"]), [])
        if not mappings:
            rows.append(
                {
                    "sequence_id": candidate["sequence_id"],
                    "accession": candidate["accession"],
                    "nucleotide_accession": "",
                    "cds_start": "",
                    "cds_end": "",
                    "strand": "",
                    "nt_length": "",
                    "complete_or_partial": "NO_MAPPING",
                    "primer_design_flag": "MISSING_mapping",
                    "sequence_available": "no",
                    "mapping_note": "No local coordinate mapping was available for this candidate.",
                }
            )
            continue
        for mapping in mappings:
            start = int(mapping["cds_start"])
            end = int(mapping["cds_stop"])
            nt_length = abs(end - start) + 1
            flag = "BLOCKED_no_local_nucleotide_sequence"
            if nt_length < 500:
                flag += "__short_span_lt500bp"
            rows.append(
                {
                    "sequence_id": candidate["sequence_id"],
                    "accession": candidate["accession"],
                    "nucleotide_accession": mapping["nucleotide_accession"],
                    "cds_start": mapping["cds_start"],
                    "cds_end": mapping["cds_stop"],
                    "strand": mapping["strand"],
                    "nt_length": nt_length,
                    "complete_or_partial": "UNVERIFIED_coordinates_only",
                    "primer_design_flag": flag,
                    "sequence_available": "no",
                    "mapping_note": "Coordinates are available locally, but the nucleotide sequence/CDS extraction source is absent.",
                }
            )
    columns = list(rows[0].keys()) if rows else []
    write_tsv(path, columns, rows)
    return rows


def file_size(path: Path) -> str:
    return str(path.stat().st_size) if path.exists() else ""


def manifest_row(path: Path, generated: bool, source_files: Sequence[Path], count: Optional[int], notes: str) -> OutputRecord:
    return OutputRecord(
        expected_output=str(path),
        generated="yes" if generated else "no",
        source_files="; ".join(str(item) for item in source_files if item),
        file_size_bytes=file_size(path) if generated else "",
        record_or_tip_count=str(count) if count is not None else "",
        notes=notes,
    )


def summary_markdown(
    candidate_rows: Sequence[Dict[str, Any]],
    nucleotide_rows: Sequence[Dict[str, Any]],
    tree_presence: Dict[str, int],
    outputs: Sequence[OutputRecord],
) -> str:
    class_counts = Counter(str(row["putative_class"]) for row in candidate_rows)
    mapped_candidates = {
        str(row["sequence_id"])
        for row in nucleotide_rows
        if row.get("nucleotide_accession") and row.get("sequence_available") == "no"
    }
    missing_candidates = {
        str(row["sequence_id"])
        for row in nucleotide_rows
        if row.get("complete_or_partial") == "NO_MAPPING"
    }
    ready_notes = [
        "`TPX48765.1` and `TPX46496.1` are the strongest specialized candidates by architecture, but both still need local nucleotide sequence retrieval before primer design.",
        "`TPX36409.1`, `TPX41830.1`, `TPX46105.1`, `TPX47919.1`, `TPX51448.1`, and `TPX53428.1` have single local coordinate mappings and are the cleanest coordinate-level follow-up set.",
        "`TPX47488.1`, `TPX47489.1`, and `TPX47919.1` are the mapped `I/II/III` candidates, but those class interpretations still rely on the v6 `LOCAL_CUSTOM` CS1 model.",
    ]
    checklist = [
        f"- [x] Division 1 tree rendered from `i_ii_iii_cs2`",
        f"- [x] Division 2 combined tree rendered from `iv_cs2`, `v_vii_cs2`, and `v_vii_like_cs2`",
        f"- [x] Division 3 tree rendered from `vi_cs2`",
        f"- [x] Synchytrium-highlighted versions rendered for all three division deliverables",
        f"- [x] `Synchytrium endobioticum` candidate table written",
        f"- [x] `Synchytrium endobioticum`-only tree rendered",
        f"- [x] nucleotide target table written",
        f"- [ ] nucleotide/CDS FASTA written (blocked: no local nucleotide sequence source)",
    ]
    lines = [
        "# Supervisor Summary",
        "",
        f"Authoritative atlas/output set used: `{AUTHORITATIVE_ATLAS_DIR}`",
        f"Authoritative phylogeny used: `{AUTHORITATIVE_PHYLOGENY_DIR}`",
        "",
        "## Tree Presence",
        "",
        f"- Division 1 / `i_ii_iii_cs2`: `{tree_presence['i_ii_iii_cs2']}` `Synchytrium endobioticum` tips",
        f"- Division 2 / `iv_cs2 + v_vii_cs2 + v_vii_like_cs2`: `{tree_presence['division2_combined']}` `Synchytrium endobioticum` tips total",
        f"- Division 3 / `vi_cs2`: `{tree_presence['vi_cs2']}` `Synchytrium endobioticum` tips",
        "",
        "## Candidate Summary",
        "",
        f"- `Synchytrium endobioticum` CHS candidates found: `{len(candidate_rows)}`",
        f"- Putative classes observed: `{', '.join(f'{name}={class_counts[name]}' for name in sorted(class_counts))}`",
        f"- Candidates with at least one local coordinate mapping: `{len(mapped_candidates)}`",
        f"- Candidates still missing any local coordinate mapping: `{len(missing_candidates)}`",
        "",
        "## Nucleotide/CDS Export Status",
        "",
        "- Coordinate-table export completed: `yes`",
        "- Nucleotide/CDS FASTA completed: `no`",
        "- Completeness status of nucleotide targets: `UNVERIFIED_coordinates_only` for mapped rows, because local nucleotide sequences and extracted CDS sequences were not available.",
        "- Primer-readiness status: all mapped rows remain blocked for primer design until local nucleotide sequence retrieval is completed; unmapped rows additionally require coordinate mapping.",
        "",
        "## Candidates Most Ready For Downstream Confirmation",
        "",
    ]
    lines.extend(f"- {item}" for item in ready_notes)
    lines.extend(
        [
            "",
            "## Remaining Work For MEGA Alignment And Primer Design",
            "",
            "- Retrieve the underlying nucleotide sequences for the mapped accessions in `chs_protein_coordinates.tsv`.",
            "- Extract or reconstruct the actual CDS sequences for each mapped target rather than relying on genomic start/stop spans alone.",
            "- Resolve the five unmapped candidates before attempting a complete species-wide nucleotide alignment.",
            "- After nucleotide retrieval, rerun the primer-readiness checks on actual extracted sequences rather than coordinate spans.",
            "",
            "## Generated vs Missing Checklist",
            "",
        ]
    )
    lines.extend(checklist)
    lines.extend(["", "## Output Notes", ""])
    for output in outputs:
        lines.append(f"- `{Path(output.expected_output).name}`: `{output.generated}`. {output.notes}")
    return "\n".join(lines) + "\n"


def main() -> int:
    repo_root = Path(__file__).resolve().parent
    deliverable_root = repo_root / "todays_deliverables"
    trees_dir = deliverable_root / "trees"
    tables_dir = deliverable_root / "tables"
    fasta_dir = deliverable_root / "fasta"
    manifests_dir = deliverable_root / "manifests"
    summaries_dir = deliverable_root / "summaries"
    for directory in [trees_dir, tables_dir, fasta_dir, manifests_dir, summaries_dir]:
        directory.mkdir(parents=True, exist_ok=True)

    db = AtlasDatabase(AUTHORITATIVE_DB)

    output_rows: List[OutputRecord] = []

    division_tree_specs = [
        {
            "stem": "i_ii_iii_cs2",
            "title": "Division 1 CS2 Tree (`i_ii_iii_cs2`)",
            "tree_source": AUTHORITATIVE_PHYLOGENY_DIR / "trees" / "i_ii_iii_cs2.fasttree.nwk",
            "tip_source": AUTHORITATIVE_PHYLOGENY_DIR / "tip_metadata" / "i_ii_iii_cs2.tip_metadata.tsv",
        },
        {
            "stem": "iv_cs2__v_vii_cs2__v_vii_like_cs2",
            "title": "Division 2 CS2 Tree (`iv_cs2` + `v_vii_cs2` + `v_vii_like_cs2`)",
            "raw_sources": [
                AUTHORITATIVE_PHYLOGENY_DIR / "raw_cs2_regions" / "iv_cs2.fasta",
                AUTHORITATIVE_PHYLOGENY_DIR / "raw_cs2_regions" / "v_vii_cs2.fasta",
                AUTHORITATIVE_PHYLOGENY_DIR / "raw_cs2_regions" / "v_vii_like_cs2.fasta",
            ],
            "tip_sources": [
                AUTHORITATIVE_PHYLOGENY_DIR / "tip_metadata" / "iv_cs2.tip_metadata.tsv",
                AUTHORITATIVE_PHYLOGENY_DIR / "tip_metadata" / "v_vii_cs2.tip_metadata.tsv",
                AUTHORITATIVE_PHYLOGENY_DIR / "tip_metadata" / "v_vii_like_cs2.tip_metadata.tsv",
            ],
        },
        {
            "stem": "vi_cs2",
            "title": "Division 3 CS2 Tree (`vi_cs2`)",
            "tree_source": AUTHORITATIVE_PHYLOGENY_DIR / "trees" / "vi_cs2.fasttree.nwk",
            "tip_source": AUTHORITATIVE_PHYLOGENY_DIR / "tip_metadata" / "vi_cs2.tip_metadata.tsv",
        },
    ]

    tree_presence: Dict[str, int] = {}
    for spec in division_tree_specs:
        stem = spec["stem"]
        tree_nwk = trees_dir / f"{stem}_tree.nwk"
        png_path = trees_dir / f"{stem}_tree.png"
        pdf_path = trees_dir / f"{stem}_tree.pdf"
        highlight_png = trees_dir / f"{stem}_highlight_endobioticum.png"
        highlight_pdf = trees_dir / f"{stem}_highlight_endobioticum.pdf"

        if stem == "iv_cs2__v_vii_cs2__v_vii_like_cs2":
            tip_path = tables_dir / f"{stem}_tip_metadata.tsv"
            tip_rows, tip_count, source_note = build_combined_division2_tree(
                spec["raw_sources"], spec["tip_sources"], tree_nwk, tip_path
            )
            source_files = list(spec["raw_sources"]) + list(spec["tip_sources"])
            species_tip_count = sum(1 for row in tip_rows if row["species"].lower() == SPECIES_NAME.lower())
            tree_presence["division2_combined"] = species_tip_count
        else:
            tip_path = tables_dir / f"{stem}_tip_metadata.tsv"
            tip_rows, tip_count, source_note = copy_partition_tree_with_validation(
                stem, spec["tree_source"], spec["tip_source"], tree_nwk
            )
            write_tsv(tip_path, tip_rows[0].keys() if tip_rows else [], tip_rows)
            source_files = [spec["tree_source"], spec["tip_source"]]
            species_tip_count = sum(1 for row in tip_rows if row["species"].lower() == SPECIES_NAME.lower())
            tree_presence[stem] = species_tip_count

        base_note = f"{source_note} Rendered from the authoritative v6 atlas-derived phylogeny."
        render_tree(tree_nwk, tip_rows, png_path, pdf_path, spec["title"], base_note, highlight_species=None)
        if species_tip_count:
            highlight_note = f"{SPECIES_NAME} tips highlighted: {species_tip_count}."
        else:
            highlight_note = f"{SPECIES_NAME} is absent from this partition; tree rendered without highlight."
        render_tree(
            tree_nwk,
            tip_rows,
            highlight_png,
            highlight_pdf,
            spec["title"],
            highlight_note,
            highlight_species=SPECIES_NAME,
        )

        output_rows.extend(
            [
                manifest_row(tree_nwk, True, source_files, tip_count, source_note),
                manifest_row(tip_path, True, source_files, len(tip_rows), "Tip metadata copied or combined for this deliverable."),
                manifest_row(png_path, True, [tree_nwk, tip_path], tip_count, base_note),
                manifest_row(pdf_path, True, [tree_nwk, tip_path], tip_count, base_note),
                manifest_row(highlight_png, True, [tree_nwk, tip_path], tip_count, highlight_note),
                manifest_row(highlight_pdf, True, [tree_nwk, tip_path], tip_count, highlight_note),
            ]
        )

    candidate_table_path = tables_dir / "endobioticum_candidates.tsv"
    coordinate_rows = load_coordinate_rows()
    coordinate_lookup = coordinate_groups(coordinate_rows)
    candidate_rows = build_candidate_table(db, coordinate_lookup, candidate_table_path)
    output_rows.append(
        manifest_row(
            candidate_table_path,
            True,
            [AUTHORITATIVE_DB, AUTHORITATIVE_COORDINATES],
            len(candidate_rows),
            "One row per `Synchytrium endobioticum` CHS candidate; one-to-many coordinate mappings summarized per candidate.",
        )
    )

    nucleotide_table_path = tables_dir / "endobioticum_nucleotide_targets.tsv"
    nucleotide_rows = build_nucleotide_targets_table(candidate_rows, coordinate_lookup, nucleotide_table_path)
    output_rows.append(
        manifest_row(
            nucleotide_table_path,
            True,
            [AUTHORITATIVE_COORDINATES, AUTHORITATIVE_DB],
            len(nucleotide_rows),
            "Exact duplicate coordinate rows were collapsed, distinct multi-mappings were retained, and sequence-unavailable blocks were kept explicit.",
        )
    )

    nucleotide_fasta_path = fasta_dir / "endobioticum_nucleotide_targets.fasta"
    output_rows.append(
        manifest_row(
            nucleotide_fasta_path,
            False,
            [AUTHORITATIVE_COORDINATES],
            None,
            "Not generated. Local coordinate mappings exist, but the underlying nucleotide/CDS sequences are not present locally.",
        )
    )

    endob_tree_nwk = trees_dir / "endobioticum_only_tree.nwk"
    endob_tip_path = tables_dir / "endobioticum_only_tip_metadata.tsv"
    endob_png = trees_dir / "endobioticum_only_tree.png"
    endob_pdf = trees_dir / "endobioticum_only_tree.pdf"
    endob_tip_rows, endob_tip_count = build_endobioticum_tree(endob_tree_nwk, endob_tip_path, db)
    render_tree(
        endob_tree_nwk,
        endob_tip_rows,
        endob_png,
        endob_pdf,
        "Synchytrium endobioticum CHS-only CS2 Tree",
        "Tip text color encodes division; label boxes encode putative class. Midpoint-rooted for display only.",
        class_colors=CLASS_COLORS,
        division_colors=DIVISION_COLORS,
        legend_title="Division / Putative class",
    )
    output_rows.extend(
        [
            manifest_row(
                endob_tree_nwk,
                True,
                [AUTHORITATIVE_DB],
                endob_tip_count,
                "Built from `Synchytrium endobioticum` candidates only, using authoritative v6 atlas CS2 regions.",
            ),
            manifest_row(endob_tip_path, True, [AUTHORITATIVE_DB], len(endob_tip_rows), "Endobioticum-only tree metadata."),
            manifest_row(endob_png, True, [endob_tree_nwk, endob_tip_path], endob_tip_count, "Rendered with division and putative class color encoding."),
            manifest_row(endob_pdf, True, [endob_tree_nwk, endob_tip_path], endob_tip_count, "Rendered with division and putative class color encoding."),
        ]
    )

    summary_path = summaries_dir / "SUPERVISOR_SUMMARY.md"
    summary_text = summary_markdown(candidate_rows, nucleotide_rows, tree_presence, output_rows)
    write_markdown(summary_path, summary_text)
    output_rows.append(
        manifest_row(
            summary_path,
            True,
            [candidate_table_path, nucleotide_table_path],
            None,
            "Supervisor-facing summary of tree presence, candidate counts, nucleotide export status, and next steps.",
        )
    )

    manifest_path = manifests_dir / "file_manifest.tsv"
    manifest_columns = list(OutputRecord.__annotations__.keys())
    write_tsv(manifest_path, manifest_columns, [row.__dict__ for row in output_rows])

    db.close()
    print(deliverable_root)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
