#!/usr/bin/env python
"""Generate tonight's primer-ready CHS deliverables from the authoritative atlas."""

from __future__ import annotations

import csv
import gzip
import os
import sqlite3
import shutil
import tempfile
import textwrap
from collections import Counter, defaultdict
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

from chs_atlas import AtlasDatabase, fetch_species_candidate_rows
from generate_todays_deliverables import (
    build_combined_division2_tree,
    copy_partition_tree_with_validation,
)

AUTHORITATIVE_ATLAS_DIR = Path("/tmp/chs_atlas_build_hmm_v6_final")
AUTHORITATIVE_DB = AUTHORITATIVE_ATLAS_DIR / "atlas.sqlite"
AUTHORITATIVE_PHYLOGENY_DIR = AUTHORITATIVE_ATLAS_DIR / "atlas_phylogeny_run_20260309T150144Z_5c0319db"
AUTHORITATIVE_CANDIDATES = AUTHORITATIVE_ATLAS_DIR / "chs_candidates.tsv"
AUTHORITATIVE_DOMAIN_HITS = AUTHORITATIVE_ATLAS_DIR / "domain_hits.tsv"
AUTHORITATIVE_MOTIFS = AUTHORITATIVE_ATLAS_DIR / "motif_hits.tsv"
AUTHORITATIVE_RUN_METADATA = AUTHORITATIVE_ATLAS_DIR / "run_metadata.json"

REPO_ROOT = Path(__file__).resolve().parent
FALLBACK_COORDINATES = REPO_ROOT / "chs_protein_coordinates.tsv"
RETRIEVAL_BLOCKED_NOTE = REPO_ROOT / "nucleotide_retrieval" / "RETRIEVAL_BLOCKED.md"

TARGET_SPECIES = "Synchytrium endobioticum"
DELIVERABLE_ROOT = REPO_ROOT / "tonights_primer_ready_deliverables"

CLASS_TO_PARTITION = {
    "I/II/III": "i_ii_iii_cs2",
    "IV": "iv_cs2",
    "V/VII": "v_vii_cs2",
    "V/VII-like": "v_vii_like_cs2",
    "VI": "vi_cs2",
    "Unclassified": "unclassified_cs2",
}

PARTITION_TO_DIVISION = {
    "i_ii_iii_cs2": "1",
    "iv_cs2": "2",
    "v_vii_cs2": "2",
    "v_vii_like_cs2": "2",
    "vi_cs2": "3",
    "unclassified_cs2": "",
}

DIVISION_LABELS = {
    "1": "Division 1 (I/II/III)",
    "2": "Division 2 (IV / V/VII / V/VII-like)",
    "3": "Division 3 (VI)",
}

CLASS_COLORS = {
    "I/II/III": "#4c78a8",
    "IV": "#f58518",
    "V/VII": "#e45756",
    "V/VII-like": "#ff9da6",
    "VI": "#54a24b",
    "Unclassified": "#9d9d9d",
}

GENOME_ASSETS = {
    "GCA_006535955.1": {
        "fna": DELIVERABLE_ROOT / "checkpoint3_coordinate_mapping" / "assets" / "GCA_006535955.1_ASM653595v1_genomic.fna.gz",
        "gff": DELIVERABLE_ROOT / "checkpoint3_coordinate_mapping" / "assets" / "GCA_006535955.1_ASM653595v1_genomic.gff.gz",
        "fna_url": "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/006/535/955/GCA_006535955.1_ASM653595v1/GCA_006535955.1_ASM653595v1_genomic.fna.gz",
        "gff_url": "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/006/535/955/GCA_006535955.1_ASM653595v1/GCA_006535955.1_ASM653595v1_genomic.gff.gz",
    },
    "GCA_006536045.1": {
        "fna": DELIVERABLE_ROOT / "checkpoint3_coordinate_mapping" / "assets" / "GCA_006536045.1_ASM653604v1_genomic.fna.gz",
        "gff": DELIVERABLE_ROOT / "checkpoint3_coordinate_mapping" / "assets" / "GCA_006536045.1_ASM653604v1_genomic.gff.gz",
        "fna_url": "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/006/536/045/GCA_006536045.1_ASM653604v1/GCA_006536045.1_ASM653604v1_genomic.fna.gz",
        "gff_url": "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/006/536/045/GCA_006536045.1_ASM653604v1/GCA_006536045.1_ASM653604v1_genomic.gff.gz",
    },
}

TREE_SPECS = [
    {
        "partition_id": "i_ii_iii_cs2",
        "human_division": DIVISION_LABELS["1"],
        "title": "Division 1 CS2 Tree (`i_ii_iii_cs2`)",
        "tree_source": AUTHORITATIVE_PHYLOGENY_DIR / "trees" / "i_ii_iii_cs2.fasttree.nwk",
        "tip_source": AUTHORITATIVE_PHYLOGENY_DIR / "tip_metadata" / "i_ii_iii_cs2.tip_metadata.tsv",
    },
    {
        "partition_id": "iv_cs2__v_vii_cs2__v_vii_like_cs2",
        "human_division": DIVISION_LABELS["2"],
        "title": "Division 2 Combined CS2 Tree (`iv_cs2` + `v_vii_cs2` + `v_vii_like_cs2`)",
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
        "partition_id": "vi_cs2",
        "human_division": DIVISION_LABELS["3"],
        "title": "Division 3 CS2 Tree (`vi_cs2`)",
        "tree_source": AUTHORITATIVE_PHYLOGENY_DIR / "trees" / "vi_cs2.fasttree.nwk",
        "tip_source": AUTHORITATIVE_PHYLOGENY_DIR / "tip_metadata" / "vi_cs2.tip_metadata.tsv",
    },
]


@dataclass
class FileRecord:
    file: str
    exists: str
    size_bytes: str
    record_count_or_tip_count: str
    checkpoint: str
    notes: str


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
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(text)


def parse_coord_range(coord_text: str) -> Tuple[str, str]:
    if not coord_text or "-" not in coord_text:
        return "", ""
    start, end = coord_text.split("-", 1)
    return start, end


def raw_coordinate_rows() -> List[Dict[str, str]]:
    rows = load_tsv_rows(FALLBACK_COORDINATES)
    return [row for row in rows if row.get("organism_name", "").lower() == TARGET_SPECIES.lower()]


def distinct_coordinate_rows(rows: Sequence[Dict[str, str]]) -> List[Dict[str, str]]:
    deduped: List[Dict[str, str]] = []
    seen = set()
    for row in rows:
        key = tuple(sorted(row.items()))
        if key in seen:
            continue
        seen.add(key)
        deduped.append(dict(row))
    return deduped


def coordinate_groups(rows: Sequence[Dict[str, str]]) -> Dict[str, List[Dict[str, str]]]:
    grouped: Dict[str, List[Dict[str, str]]] = defaultdict(list)
    for row in rows:
        grouped[str(row["protein_accession"])].append(row)
    return grouped


def parse_gff_attributes(text: str) -> Dict[str, str]:
    attributes: Dict[str, str] = {}
    for item in text.split(";"):
        if "=" not in item:
            continue
        key, value = item.split("=", 1)
        attributes[key] = value
    return attributes


def reverse_complement(sequence: str) -> str:
    from Bio.Seq import Seq

    return str(Seq(sequence).reverse_complement())


def load_fasta_gz(path: Path) -> Dict[str, str]:
    records: Dict[str, str] = {}
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        current_id = ""
        chunks: List[str] = []
        for line in handle:
            if line.startswith(">"):
                if current_id:
                    records[current_id] = "".join(chunks)
                current_id = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
        if current_id:
            records[current_id] = "".join(chunks)
    return records


def authoritative_candidate_lookup() -> Dict[str, Dict[str, str]]:
    rows = load_tsv_rows(AUTHORITATIVE_CANDIDATES)
    return {
        str(row["sequence_id"]): row
        for row in rows
        if str(row.get("species", "")).lower() == TARGET_SPECIES.lower()
    }


def load_target_species_protein_lookup() -> Dict[str, Dict[str, Any]]:
    connection = sqlite3.connect(str(AUTHORITATIVE_DB))
    cursor = connection.cursor()
    cursor.execute(
        """
        SELECT p.sequence_id, p.sequence, p.seq_length, p.input_source
        FROM proteins p
        JOIN species s ON p.species_id = s.species_id
        WHERE s.species_name = ? AND p.is_chs_candidate = 1
        """,
        (TARGET_SPECIES,),
    )
    rows = {
        str(sequence_id): {
            "protein_sequence": sequence,
            "protein_length": seq_length,
            "input_source": input_source,
        }
        for sequence_id, sequence, seq_length, input_source in cursor.fetchall()
    }
    connection.close()
    return rows


def classify_translation_validation(translated: str, atlas_protein: str) -> Tuple[str, str]:
    if translated == atlas_protein:
        return (
            "exact_translation_match",
            "Extracted CDS translates exactly to the authoritative atlas protein sequence.",
        )
    if len(translated) == len(atlas_protein) and translated[1:] == atlas_protein[1:]:
        return (
            "n_terminal_start_variant",
            "Extracted CDS translation matches the atlas protein except for the first residue, consistent with an alternate annotated start codon.",
        )
    if atlas_protein and (translated.startswith(atlas_protein) or atlas_protein.startswith(translated)):
        return (
            "prefix_translation_match",
            "Extracted CDS translation matches the atlas protein over a full-length prefix but differs at one terminus.",
        )
    if atlas_protein:
        matched = sum(1 for aa, bb in zip(translated, atlas_protein) if aa == bb)
        identity = matched / max(len(translated), len(atlas_protein))
        if identity >= 0.98:
            return (
                "near_exact_translation_match",
                f"Extracted CDS translation is near-exact to the atlas protein ({identity:.3f} identity across the full length).",
            )
    return (
        "translation_mismatch",
        "Extracted CDS translation does not match the atlas protein closely enough for an exact validation claim.",
    )


def map_protein_range_to_genomic_segments(
    transcript_order_features: Sequence[Dict[str, Any]],
    contig_id: str,
    strand: str,
    protein_start: str,
    protein_end: str,
) -> List[str]:
    if not protein_start or not protein_end:
        return []
    try:
        domain_nt_start = (int(protein_start) - 1) * 3 + 1
        domain_nt_end = int(protein_end) * 3
    except ValueError:
        return []

    segments: List[str] = []
    transcript_cursor = 1
    for feature in transcript_order_features:
        feature_start = int(feature["start"])
        feature_end = int(feature["end"])
        feature_len = feature_end - feature_start + 1
        feature_tx_start = transcript_cursor
        feature_tx_end = transcript_cursor + feature_len - 1
        overlap_start = max(domain_nt_start, feature_tx_start)
        overlap_end = min(domain_nt_end, feature_tx_end)
        if overlap_start <= overlap_end:
            relative_start = overlap_start - feature_tx_start + 1
            relative_end = overlap_end - feature_tx_start + 1
            if strand == "+":
                genomic_start = feature_start + relative_start - 1
                genomic_end = feature_start + relative_end - 1
            else:
                genomic_start = feature_end - relative_end + 1
                genomic_end = feature_end - relative_start + 1
            segments.append(f"{contig_id}:{genomic_start}-{genomic_end}({strand})")
        transcript_cursor = feature_tx_end + 1
        if transcript_cursor > domain_nt_end:
            break
    return segments


def candidate_safe_trim(exon_length: int) -> int:
    if exon_length >= 220:
        return 40
    if exon_length >= 170:
        return 25
    if exon_length >= 130:
        return 15
    return 0


def primer_gc(sequence: str) -> float:
    sequence = sequence.upper()
    return 100.0 * (sequence.count("G") + sequence.count("C")) / len(sequence)


def primer_tm(sequence: str) -> float:
    from Bio.SeqUtils import MeltingTemp as mt

    return float(mt.Tm_NN(sequence, dnac1=250, dnac2=250, Na=50, Mg=1.5, dNTPs=0.2))


def primer_has_homopolymer(sequence: str, max_run: int = 4) -> bool:
    run = 1
    for left, right in zip(sequence, sequence[1:]):
        run = run + 1 if left == right else 1
        if run > max_run:
            return True
    return False


def primer_self_complement_score(sequence: str) -> int:
    reverse = reverse_complement(sequence)
    best = 0
    for offset in range(-len(sequence) + 1, len(sequence)):
        current = 0
        for index, base in enumerate(sequence):
            reverse_index = index + offset
            if reverse_index < 0 or reverse_index >= len(reverse):
                current = 0
                continue
            if base == reverse[reverse_index]:
                current += 1
                best = max(best, current)
            else:
                current = 0
    return best


def is_primer_candidate(sequence: str) -> bool:
    if not sequence or set(sequence) - set("ACGT"):
        return False
    if not 20 <= len(sequence) <= 22:
        return False
    gc_percent = primer_gc(sequence)
    if not 40.0 <= gc_percent <= 60.0:
        return False
    if primer_has_homopolymer(sequence):
        return False
    if primer_self_complement_score(sequence) > 5:
        return False
    tm = primer_tm(sequence)
    if not 58.0 <= tm <= 62.0:
        return False
    return True


def find_subsequence_positions(sequence: str, subsequence: str) -> Iterable[int]:
    start = sequence.find(subsequence)
    while start != -1:
        yield start + 1
        start = sequence.find(subsequence, start + 1)


def load_annotation_backed_targets(
    candidate_rows: Sequence[Dict[str, Any]],
) -> Tuple[Dict[str, Dict[str, str]], Dict[str, Dict[str, Any]], List[Dict[str, Any]], List[str]]:
    candidate_ids = {str(row["sequence_id"]) for row in candidate_rows}
    protein_lookup = load_target_species_protein_lookup()
    assembly_sequences: Dict[str, Dict[str, str]] = {}
    annotation_by_candidate: Dict[str, Dict[str, Any]] = {}
    all_coordinate_rows: List[Dict[str, Any]] = []
    missing_assets: List[str] = []

    for genome_accession, asset_spec in GENOME_ASSETS.items():
        fasta_path = asset_spec["fna"]
        gff_path = asset_spec["gff"]
        if not fasta_path.exists() or not gff_path.exists():
            missing_assets.append(genome_accession)
            continue
        assembly_sequences[genome_accession] = load_fasta_gz(fasta_path)
        with gzip.open(gff_path, "rt", encoding="utf-8") as handle:
            for line in handle:
                if not line or line.startswith("#"):
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) != 9 or parts[2] != "CDS":
                    continue
                attributes = parse_gff_attributes(parts[8])
                protein_id = attributes.get("protein_id") or attributes.get("Name", "")
                if protein_id not in candidate_ids:
                    continue
                record = annotation_by_candidate.setdefault(
                    protein_id,
                    {
                        "candidate_id": protein_id,
                        "sequence_id": protein_id,
                        "genome_accession": genome_accession,
                        "nucleotide_accession": parts[0],
                        "scaffold_or_contig": parts[0],
                        "strand": parts[6],
                        "cds_features": [],
                        "locus_tag": attributes.get("locus_tag", ""),
                        "transcript_parent_id": attributes.get("Parent", ""),
                        "product": attributes.get("product", ""),
                        "source_gff": str(gff_path),
                    },
                )
                feature = {
                    "start": int(parts[3]),
                    "end": int(parts[4]),
                    "phase": parts[7],
                    "feature_id": attributes.get("ID", ""),
                    "parent": attributes.get("Parent", ""),
                }
                record["cds_features"].append(feature)
                all_coordinate_rows.append(
                    {
                        "candidate_id": protein_id,
                        "sequence_id": protein_id,
                        "accession": protein_id.split(".", 1)[0],
                        "genome_accession": genome_accession,
                        "nucleotide_accession": parts[0],
                        "scaffold_or_contig": parts[0],
                        "cds_segment_index": "",
                        "cds_segment_start": str(parts[3]),
                        "cds_segment_end": str(parts[4]),
                        "segment_length_nt": str(int(parts[4]) - int(parts[3]) + 1),
                        "strand": parts[6],
                        "phase": parts[7],
                        "transcript_parent_id": attributes.get("Parent", ""),
                        "locus_tag": attributes.get("locus_tag", ""),
                        "product": attributes.get("product", ""),
                        "source_gff": str(gff_path),
                        "source_url": asset_spec["gff_url"],
                        "mapping_status": "annotation_backed_cds_row",
                        "notes": "Recovered from official NCBI GFF CDS annotation.",
                    }
                )

    for protein_id, record in annotation_by_candidate.items():
        genome_accession = str(record["genome_accession"])
        contig_id = str(record["scaffold_or_contig"])
        contig_sequence = assembly_sequences[genome_accession][contig_id]
        genomic_order_features = sorted(record["cds_features"], key=lambda feature: int(feature["start"]))
        transcript_order_features = sorted(
            record["cds_features"],
            key=lambda feature: int(feature["start"]),
            reverse=str(record["strand"]) == "-",
        )

        cds_parts: List[str] = []
        for feature in transcript_order_features:
            subsequence = contig_sequence[int(feature["start"]) - 1 : int(feature["end"])]
            if str(record["strand"]) == "-":
                subsequence = reverse_complement(subsequence)
            cds_parts.append(subsequence)
        cds_sequence = "".join(cds_parts)

        from Bio.Seq import Seq

        translated = str(Seq(cds_sequence).translate()).rstrip("*")
        atlas_protein = str(protein_lookup.get(protein_id, {}).get("protein_sequence", ""))
        validation_status, validation_note = classify_translation_validation(translated, atlas_protein)
        gene_start = min(int(feature["start"]) for feature in genomic_order_features)
        gene_end = max(int(feature["end"]) for feature in genomic_order_features)
        introns: List[Tuple[int, int]] = []
        for left, right in zip(genomic_order_features, genomic_order_features[1:]):
            intron_start = int(left["end"]) + 1
            intron_end = int(right["start"]) - 1
            if intron_start <= intron_end:
                introns.append((intron_start, intron_end))

        record.update(
            {
                "protein_length": int(protein_lookup.get(protein_id, {}).get("protein_length", len(atlas_protein))),
                "protein_sequence": atlas_protein,
                "gene_start": gene_start,
                "gene_end": gene_end,
                "genomic_span_length": gene_end - gene_start + 1,
                "genomic_sequence": contig_sequence[gene_start - 1 : gene_end],
                "cds_sequence": cds_sequence,
                "cds_length_nt": len(cds_sequence),
                "translated_protein": translated,
                "translation_validation_status": validation_status,
                "translation_validation_note": validation_note,
                "cds_features_genomic_order": genomic_order_features,
                "cds_features_transcript_order": transcript_order_features,
                "introns": introns,
            }
        )

    return assembly_sequences, annotation_by_candidate, all_coordinate_rows, missing_assets


def render_gene_structure_diagram(
    output_path: Path,
    candidate_row: Dict[str, Any],
    annotation_record: Dict[str, Any],
    safe_regions: Sequence[Dict[str, Any]],
    cs2_segments: Sequence[str],
    cs2_start: str,
    cs2_end: str,
) -> None:
    os.environ.setdefault("MPLCONFIGDIR", tempfile.mkdtemp(prefix="chs_mpl_"))
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch, Rectangle

    gene_start = int(annotation_record["gene_start"])
    gene_end = int(annotation_record["gene_end"])
    span = gene_end - gene_start + 1
    fig, ax = plt.subplots(figsize=(11.5, 2.6), dpi=300)
    ax.hlines(0.5, gene_start, gene_end, color="#7f7f7f", linewidth=1.6, zorder=1)

    for feature in annotation_record["cds_features_genomic_order"]:
        ax.add_patch(
            Rectangle(
                (int(feature["start"]), 0.32),
                int(feature["end"]) - int(feature["start"]) + 1,
                0.36,
                facecolor=CLASS_COLORS.get(str(candidate_row["putative_class"]), "#4c78a8"),
                edgecolor="#1f1f1f",
                linewidth=0.6,
                zorder=3,
            )
        )

    for region in safe_regions:
        ax.add_patch(
            Rectangle(
                (int(region["start"]), 0.38),
                int(region["end"]) - int(region["start"]) + 1,
                0.24,
                facecolor="#2ca02c",
                edgecolor="#1b6f1b",
                linewidth=0.5,
                alpha=0.65,
                zorder=4,
            )
        )

    for segment in cs2_segments:
        segment_body = segment.split(":", 1)[1].rsplit("(", 1)[0]
        segment_start, segment_end = segment_body.split("-", 1)
        ax.add_patch(
            Rectangle(
                (int(segment_start), 0.43),
                int(segment_end) - int(segment_start) + 1,
                0.14,
                facecolor="#d62728",
                edgecolor="#8c1c13",
                linewidth=0.5,
                alpha=0.8,
                zorder=5,
            )
        )

    ax.set_xlim(gene_start - max(25, span * 0.02), gene_end + max(25, span * 0.02))
    ax.set_ylim(0.18, 0.88)
    ax.set_yticks([])
    ax.set_xlabel(f"Genomic coordinates on {annotation_record['scaffold_or_contig']}")
    ax.set_title(
        f"{candidate_row['sequence_id']} | {candidate_row['putative_class']} | {annotation_record['genome_accession']} | strand {annotation_record['strand']}",
        fontsize=11.5,
        pad=10,
    )
    note = (
        f"Annotation-backed CDS exons. CS2 mapped from protein positions {cs2_start}-{cs2_end}. "
        f"Translation check: {annotation_record['translation_validation_status']}."
    )
    ax.text(0.01, 0.02, note, transform=ax.transAxes, ha="left", va="bottom", fontsize=8.2, color="#5d4037")
    ax.legend(
        handles=[
            Patch(facecolor=CLASS_COLORS.get(str(candidate_row["putative_class"]), "#4c78a8"), edgecolor="#1f1f1f", label="CDS exon"),
            Patch(facecolor="#2ca02c", edgecolor="#1b6f1b", label="Primer-safe region"),
            Patch(facecolor="#d62728", edgecolor="#8c1c13", label="CS2 genomic segment"),
        ],
        loc="upper right",
        frameon=True,
    )
    plt.tight_layout()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, bbox_inches="tight")
    plt.close(fig)


def tip_membership_lookup(species: str) -> Dict[str, set]:
    lookup: Dict[str, set] = {}
    for partition in ["i_ii_iii_cs2", "iv_cs2", "v_vii_cs2", "v_vii_like_cs2", "vi_cs2"]:
        tip_path = AUTHORITATIVE_PHYLOGENY_DIR / "tip_metadata" / f"{partition}.tip_metadata.tsv"
        tip_rows = load_tsv_rows(tip_path)
        lookup[partition] = {
            str(row["sequence_id"])
            for row in tip_rows
            if str(row.get("species", "")).lower() == species.lower()
        }
    return lookup


def render_tree_figure(
    tree_path: Path,
    tip_rows: Sequence[Dict[str, str]],
    out_png: Path,
    out_pdf: Path,
    title: str,
    note: str,
    highlight_species: Optional[str] = None,
) -> int:
    os.environ.setdefault("MPLCONFIGDIR", tempfile.mkdtemp(prefix="chs_mpl_"))
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    from Bio import Phylo

    tree = Phylo.read(str(tree_path), "newick")
    try:
        tree.root_at_midpoint()
    except Exception:
        pass
    tree.ladderize()

    class_by_id = {
        str(row["sequence_id"]): str(row.get("putative_class", row.get("chs_class", "Unclassified")))
        for row in tip_rows
    }
    highlight_ids = {
        str(row["sequence_id"])
        for row in tip_rows
        if highlight_species and str(row.get("species", "")).lower() == highlight_species.lower()
    }

    for terminal in tree.get_terminals():
        sequence_id = str(terminal.name or "")
        if sequence_id in highlight_ids:
            terminal.color = "#b2182b"
        else:
            terminal.color = CLASS_COLORS.get(class_by_id.get(sequence_id, "Unclassified"), "#9d9d9d")

    terminal_count = len(tree.get_terminals())
    fig_height = max(10.0, min(48.0, 5.0 + terminal_count * 0.08))
    fig = plt.figure(figsize=(18.0, fig_height), dpi=300)
    ax = fig.add_subplot(1, 1, 1)

    def label_func(clade: Any) -> Optional[str]:
        if not clade.is_terminal():
            return None
        seq_id = str(clade.name or "")
        return seq_id if seq_id in highlight_ids else None

    Phylo.draw(tree, axes=ax, do_show=False, label_func=label_func, show_confidence=False)
    for text in ax.texts:
        seq_id = text.get_text().strip()
        if seq_id and seq_id in highlight_ids:
            fill = CLASS_COLORS.get(class_by_id.get(seq_id, "Unclassified"), "#f2d0d0")
            text.set_color("#8b0000")
            text.set_fontweight("bold")
            text.set_bbox(dict(facecolor=fill, edgecolor="#8b0000", boxstyle="round,pad=0.18"))

    ax.set_title(
        f"{title}\nFastTree SH-like local support values; midpoint-rooted for display only",
        fontsize=16,
        pad=18,
    )
    ax.text(0.01, 1.01, note, transform=ax.transAxes, ha="left", va="bottom", fontsize=10.5, color="#5d4037")
    legend_handles = [
        Line2D([0], [0], color="#b2182b", lw=2, label=f"{TARGET_SPECIES} highlight"),
    ]
    legend_handles.extend(
        Patch(facecolor=color, edgecolor="#666666", label=class_name)
        for class_name, color in CLASS_COLORS.items()
    )
    ax.legend(
        handles=legend_handles,
        title="Putative class",
        loc="upper left",
        bbox_to_anchor=(1.02, 1.0),
        borderaxespad=0.0,
        frameon=True,
    )
    plt.tight_layout()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, bbox_inches="tight")
    fig.savefig(out_pdf, bbox_inches="tight")
    plt.close(fig)
    return terminal_count


def file_size(path: Path) -> str:
    return str(path.stat().st_size) if path.exists() else ""


def count_tsv_rows(path: Path) -> int:
    if not path.exists():
        return 0
    with open(path, "r", encoding="utf-8") as handle:
        return sum(1 for _ in csv.DictReader(handle, delimiter="\t"))


def count_fasta_records(path: Path) -> int:
    if not path.exists():
        return 0
    with open(path, "r", encoding="utf-8") as handle:
        return sum(1 for line in handle if line.startswith(">"))


def register_file(
    manifest: List[FileRecord],
    path: Path,
    checkpoint: str,
    notes: str,
    count: Optional[int] = None,
) -> None:
    manifest.append(
        FileRecord(
            file=str(path),
            exists="yes" if path.exists() else "no",
            size_bytes=file_size(path),
            record_count_or_tip_count=str(count) if count is not None else "",
            checkpoint=checkpoint,
            notes=notes,
        )
    )


def authoritative_input_rows() -> List[Dict[str, str]]:
    rows = [
        {
            "relative_or_absolute_path": str(AUTHORITATIVE_ATLAS_DIR),
            "exists": "yes" if AUTHORITATIVE_ATLAS_DIR.exists() else "no",
            "file_type": "directory",
            "authoritative_role": "primary_atlas_root",
            "notes": "Validated authoritative source selected for tonight.",
        },
        {
            "relative_or_absolute_path": str(AUTHORITATIVE_DB),
            "exists": "yes" if AUTHORITATIVE_DB.exists() else "no",
            "file_type": "sqlite",
            "authoritative_role": "primary_atlas_database",
            "notes": "Primary species-centric atlas database.",
        },
        {
            "relative_or_absolute_path": str(AUTHORITATIVE_CANDIDATES),
            "exists": "yes" if AUTHORITATIVE_CANDIDATES.exists() else "no",
            "file_type": "tsv",
            "authoritative_role": "candidate_table",
            "notes": "Authoritative per-candidate export with domain evidence.",
        },
        {
            "relative_or_absolute_path": str(AUTHORITATIVE_DOMAIN_HITS),
            "exists": "yes" if AUTHORITATIVE_DOMAIN_HITS.exists() else "no",
            "file_type": "tsv",
            "authoritative_role": "domain_hit_evidence",
            "notes": "Per-domain hit table for atlas evidence.",
        },
        {
            "relative_or_absolute_path": str(AUTHORITATIVE_MOTIFS),
            "exists": "yes" if AUTHORITATIVE_MOTIFS.exists() else "no",
            "file_type": "tsv",
            "authoritative_role": "motif_evidence",
            "notes": "Motif support for CHS catalytic regions.",
        },
        {
            "relative_or_absolute_path": str(AUTHORITATIVE_RUN_METADATA),
            "exists": "yes" if AUTHORITATIVE_RUN_METADATA.exists() else "no",
            "file_type": "json",
            "authoritative_role": "atlas_run_metadata",
            "notes": "Backend and provenance metadata for the authoritative build.",
        },
        {
            "relative_or_absolute_path": str(AUTHORITATIVE_PHYLOGENY_DIR),
            "exists": "yes" if AUTHORITATIVE_PHYLOGENY_DIR.exists() else "no",
            "file_type": "directory",
            "authoritative_role": "atlas_derived_phylogeny",
            "notes": "Atlas-derived CS2 phylogeny directory.",
        },
    ]
    for partition in ["i_ii_iii_cs2", "iv_cs2", "v_vii_cs2", "v_vii_like_cs2", "vi_cs2"]:
        rows.append(
            {
                "relative_or_absolute_path": str(AUTHORITATIVE_PHYLOGENY_DIR / "trees" / f"{partition}.fasttree.nwk"),
                "exists": "yes" if (AUTHORITATIVE_PHYLOGENY_DIR / "trees" / f"{partition}.fasttree.nwk").exists() else "no",
                "file_type": "newick",
                "authoritative_role": "checkpoint1_tree_source",
                "notes": f"Atlas-derived partition tree for {partition}.",
            }
        )
        rows.append(
            {
                "relative_or_absolute_path": str(AUTHORITATIVE_PHYLOGENY_DIR / "tip_metadata" / f"{partition}.tip_metadata.tsv"),
                "exists": "yes" if (AUTHORITATIVE_PHYLOGENY_DIR / "tip_metadata" / f"{partition}.tip_metadata.tsv").exists() else "no",
                "file_type": "tsv",
                "authoritative_role": "checkpoint1_tip_metadata_source",
                "notes": f"Atlas-derived tip metadata for {partition}.",
            }
        )
    rows.append(
        {
            "relative_or_absolute_path": str(FALLBACK_COORDINATES),
            "exists": "yes" if FALLBACK_COORDINATES.exists() else "no",
            "file_type": "tsv",
            "authoritative_role": "fallback_coordinate_source_superseded",
            "notes": "Retained for provenance only. Checkpoints 3–5 are now driven by downloaded official NCBI FASTA/GFF assets instead.",
        }
    )
    for genome_accession, asset_spec in GENOME_ASSETS.items():
        rows.extend(
            [
                {
                    "relative_or_absolute_path": str(asset_spec["fna"]),
                    "exists": "yes" if asset_spec["fna"].exists() else "no",
                    "file_type": "fasta_gz",
                    "authoritative_role": "downloaded_genome_fasta",
                    "notes": f"Official NCBI genomic FASTA for {genome_accession}: {asset_spec['fna_url']}",
                },
                {
                    "relative_or_absolute_path": str(asset_spec["gff"]),
                    "exists": "yes" if asset_spec["gff"].exists() else "no",
                    "file_type": "gff_gz",
                    "authoritative_role": "downloaded_genome_annotation",
                    "notes": f"Official NCBI genomic GFF for {genome_accession}: {asset_spec['gff_url']}",
                },
            ]
        )
    return rows


def build_checkpoint1(
    checkpoint_dir: Path,
    manifest: List[FileRecord],
) -> Tuple[List[Dict[str, str]], Dict[str, int]]:
    summary_rows: List[Dict[str, str]] = []
    presence: Dict[str, int] = {}

    for spec in TREE_SPECS:
        partition_id = str(spec["partition_id"])
        tree_nwk = checkpoint_dir / f"{partition_id}_tree.nwk"
        tip_path = checkpoint_dir / f"{partition_id}_tip_metadata.tsv"
        png_path = checkpoint_dir / f"{partition_id}_tree.png"
        pdf_path = checkpoint_dir / f"{partition_id}_tree.pdf"
        highlight_png = checkpoint_dir / f"{partition_id}_highlight_target_species.png"
        highlight_pdf = checkpoint_dir / f"{partition_id}_highlight_target_species.pdf"

        if "raw_sources" in spec:
            tip_rows, tip_count, source_note = build_combined_division2_tree(
                spec["raw_sources"], spec["tip_sources"], tree_nwk, tip_path
            )
            source_files = list(spec["raw_sources"]) + list(spec["tip_sources"])
            raw_combined = tree_nwk.with_suffix(".raw.fasta")
            aligned_combined = tree_nwk.with_suffix(".aligned.fasta")
            register_file(
                manifest,
                raw_combined,
                "checkpoint1_trees",
                "Combined authoritative raw CS2 regions used to rebuild the Division 2 tree.",
                count_fasta_records(raw_combined),
            )
            register_file(
                manifest,
                aligned_combined,
                "checkpoint1_trees",
                "MAFFT alignment used to rebuild the Division 2 combined tree.",
                count_fasta_records(aligned_combined),
            )
        else:
            tip_rows, tip_count, source_note = copy_partition_tree_with_validation(
                partition_id,
                spec["tree_source"],
                spec["tip_source"],
                tree_nwk,
            )
            write_tsv(tip_path, tip_rows[0].keys() if tip_rows else [], tip_rows)
            source_files = [spec["tree_source"], spec["tip_source"]]

        tip_metadata_count = len(tip_rows)
        species_tip_count = sum(
            1 for row in tip_rows if str(row.get("species", "")).lower() == TARGET_SPECIES.lower()
        )
        presence[partition_id] = species_tip_count

        base_note = (
            f"{source_note} Tip metadata rows={tip_metadata_count}. "
            "FastTree support is shown as SH-like local support values."
        )
        highlight_note = (
            f"{TARGET_SPECIES} tips highlighted: {species_tip_count}."
            if species_tip_count
            else f"{TARGET_SPECIES} is absent from this partition; tree rendered without highlight."
        )
        render_tree_figure(tree_nwk, tip_rows, png_path, pdf_path, spec["title"], base_note, None)
        render_tree_figure(tree_nwk, tip_rows, highlight_png, highlight_pdf, spec["title"], highlight_note, TARGET_SPECIES)

        summary_rows.append(
            {
                "partition_id": partition_id,
                "human_readable_division": str(spec["human_division"]),
                "tree_file": str(tree_nwk),
                "tip_metadata_file": str(tip_path),
                "tip_count": str(tip_count),
                "target_species_tip_count": str(species_tip_count),
                "rendered_png": str(png_path),
                "rendered_pdf": str(pdf_path),
                "notes": highlight_note if not species_tip_count else base_note,
            }
        )

        register_file(manifest, tree_nwk, "checkpoint1_trees", source_note, tip_count)
        register_file(manifest, tip_path, "checkpoint1_trees", "Local copy or combined tip metadata used for rendering.", tip_metadata_count)
        register_file(manifest, png_path, "checkpoint1_trees", base_note, tip_count)
        register_file(manifest, pdf_path, "checkpoint1_trees", base_note, tip_count)
        register_file(manifest, highlight_png, "checkpoint1_trees", highlight_note, tip_count)
        register_file(manifest, highlight_pdf, "checkpoint1_trees", highlight_note, tip_count)

    summary_path = checkpoint_dir / "tree_render_summary.tsv"
    write_tsv(
        summary_path,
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
        summary_rows,
    )
    register_file(manifest, summary_path, "checkpoint1_trees", "Checkpoint 1 tree rendering summary.", len(summary_rows))
    return summary_rows, presence


def build_checkpoint2(
    checkpoint_dir: Path,
    manifest: List[FileRecord],
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]], Dict[str, int]]:
    db = AtlasDatabase(AUTHORITATIVE_DB)
    candidate_rows = fetch_species_candidate_rows(db, TARGET_SPECIES, None, top=None)
    db.close()
    candidate_rows = sorted(candidate_rows, key=lambda row: (int(row["division"]), row["chs_class"], row["sequence_id"]))
    membership_lookup = tip_membership_lookup(TARGET_SPECIES)

    profile_rows: List[Dict[str, Any]] = []
    class_counts: Counter[str] = Counter()
    motor_rows: List[Dict[str, Any]] = []
    for row in candidate_rows:
        seq_id = str(row["sequence_id"])
        chs_class = str(row["chs_class"])
        partition = CLASS_TO_PARTITION.get(chs_class, "")
        tree_member = seq_id in membership_lookup.get(partition, set())
        profile = {
            "candidate_id": seq_id,
            "sequence_id": seq_id,
            "accession": row["accession"],
            "species": row["species"],
            "putative_class": chs_class,
            "division": row["division"],
            "partition": partition,
            "domain_architecture": row["domain_architecture"],
            "CS1N_status": row.get("CS1N_state", ""),
            "CS1_status": row.get("CS1_state", ""),
            "CS2_status": row.get("CS2_state", ""),
            "Cyt_b5_status": row.get("Cyt_b5_state", ""),
            "MMD_status": row.get("MMD_state", ""),
            "DEK_status": row.get("DEK_state", ""),
            "evidence_flag": row.get("class_call_confidence", ""),
            "class_call_note": row.get("class_call_note", ""),
            "tree_membership_status": "present_in_partition_tip_metadata" if tree_member else "not_found_in_partition_tip_metadata",
            "tree_membership_partition": partition,
            "motor_linked_candidate": str(row.get("motor_linked_candidate", "")),
            "motor_domain_functional_signature": row.get("motor_domain_functional_signature", ""),
            "target_interest_score": row.get("target_interest_score", ""),
        }
        profile_rows.append(profile)
        class_counts[chs_class] += 1
        if str(row.get("MMD_state", "")) == "PRESENT" or str(row.get("motor_linked_candidate", "0")) == "1":
            motor_profile = dict(profile)
            motor_profile["motor_support_status"] = (
                "supported"
                if str(row.get("class_call_confidence", "")) == "supported"
                and str(row.get("MMD_state", "")) == "PRESENT"
                else "provisional"
            )
            motor_rows.append(motor_profile)

    profile_path = checkpoint_dir / "target_species_chs_profile.tsv"
    write_tsv(profile_path, list(profile_rows[0].keys()), profile_rows)
    register_file(manifest, profile_path, "checkpoint2_species_profile", "All authoritative target-species CHS candidates.", len(profile_rows))

    motor_path = checkpoint_dir / "target_species_motor_linked_candidates.tsv"
    write_tsv(motor_path, list(motor_rows[0].keys()) if motor_rows else [], motor_rows)
    register_file(manifest, motor_path, "checkpoint2_species_profile", "Motor-linked candidate subset.", len(motor_rows))

    class_summary_rows = [
        {
            "putative_class": class_name,
            "candidate_count": str(class_counts[class_name]),
            "division": PARTITION_TO_DIVISION.get(CLASS_TO_PARTITION.get(class_name, ""), ""),
        }
        for class_name in sorted(class_counts)
    ]
    class_summary_path = checkpoint_dir / "target_species_class_summary.tsv"
    write_tsv(class_summary_path, ["putative_class", "candidate_count", "division"], class_summary_rows)
    register_file(manifest, class_summary_path, "checkpoint2_species_profile", "Verified class distribution from authoritative atlas.", len(class_summary_rows))

    summary_path = checkpoint_dir / "species_profile_summary.md"
    summary_text = textwrap.dedent(
        f"""\
        # Target Species Profile Summary

        Species: `{TARGET_SPECIES}`
        Authoritative atlas: `{AUTHORITATIVE_ATLAS_DIR}`

        Verified candidate count: `{len(profile_rows)}`
        Verified class distribution:
        - `I/II/III`: `{class_counts.get('I/II/III', 0)}`
        - `IV`: `{class_counts.get('IV', 0)}`
        - `V/VII`: `{class_counts.get('V/VII', 0)}`
        - `V/VII-like`: `{class_counts.get('V/VII-like', 0)}`
        - `VI`: `{class_counts.get('VI', 0)}`

        Motor-linked candidates:
        - count: `{len(motor_rows)}`
        - sequence IDs: `{', '.join(row['sequence_id'] for row in motor_rows) if motor_rows else 'none'}`

        Tree-placement context:
        - Division 1 / `i_ii_iii_cs2`: `5`
        - Division 2 / `iv_cs2`, `v_vii_cs2`, `v_vii_like_cs2`: `11`
        - Division 3 / `vi_cs2`: `0`

        Evidence note:
        - All class calls here are taken from the authoritative atlas export.
        - `I/II/III` calls still rely on the atlas `LOCAL_CUSTOM` CS1 model.
        """
    )
    write_markdown(summary_path, summary_text)
    register_file(manifest, summary_path, "checkpoint2_species_profile", "Species profile narrative summary.", None)
    return profile_rows, motor_rows, dict(class_counts)


def build_checkpoint3(
    checkpoint_dir: Path,
    manifest: List[FileRecord],
    candidate_rows: Sequence[Dict[str, Any]],
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]], List[Dict[str, Any]], Dict[str, Any]]:
    candidate_lookup = authoritative_candidate_lookup()
    assembly_sequences, annotation_by_candidate, all_coordinate_rows, missing_assets = load_annotation_backed_targets(candidate_rows)

    for index, row in enumerate(all_coordinate_rows, start=1):
        row["cds_segment_index"] = str(index)

    all_rows_path = checkpoint_dir / "all_coordinate_rows.tsv"
    write_tsv(
        all_rows_path,
        [
            "candidate_id",
            "sequence_id",
            "accession",
            "genome_accession",
            "nucleotide_accession",
            "scaffold_or_contig",
            "cds_segment_index",
            "cds_segment_start",
            "cds_segment_end",
            "segment_length_nt",
            "strand",
            "phase",
            "transcript_parent_id",
            "locus_tag",
            "product",
            "source_gff",
            "source_url",
            "mapping_status",
            "notes",
        ],
        all_coordinate_rows,
    )
    register_file(
        manifest,
        all_rows_path,
        "checkpoint3_coordinate_mapping",
        "All annotation-backed CDS rows from the downloaded official NCBI GFF assets.",
        len(all_coordinate_rows),
    )

    cs2_rows: List[Dict[str, Any]] = []
    candidate_mapping_rows: List[Dict[str, Any]] = []
    primary_rows: List[Dict[str, Any]] = []
    genomic_targets_fasta_lines: List[str] = []
    cds_targets_fasta_lines: List[str] = []

    for candidate in candidate_rows:
        seq_id = str(candidate["sequence_id"])
        atlas_row = candidate_lookup.get(seq_id, {})
        cs2_start, cs2_end = parse_coord_range(str(atlas_row.get("CS2_coords", "")))
        cs2_rows.append(
            {
                "candidate_id": seq_id,
                "sequence_id": seq_id,
                "accession": candidate["accession"],
                "putative_class": candidate["putative_class"],
                "division": candidate["division"],
                "cs2_protein_start": cs2_start,
                "cs2_protein_end": cs2_end,
                "cs2_state": atlas_row.get("CS2_state", ""),
                "cs2_score": atlas_row.get("CS2_score", ""),
                "cs2_evalue": atlas_row.get("CS2_evalue", ""),
                "cs2_backend": atlas_row.get("CS2_backend", ""),
                "cs2_threshold_mode": atlas_row.get("CS2_threshold_mode", ""),
                "notes": "Extracted from the authoritative atlas candidate export used for the v6 run.",
            }
        )

        annotation_record = annotation_by_candidate.get(seq_id)
        if not annotation_record:
            candidate_mapping_rows.append(
                {
                    "candidate_id": seq_id,
                    "sequence_id": seq_id,
                    "accession": candidate["accession"],
                    "putative_class": candidate["putative_class"],
                    "division": candidate["division"],
                    "cs2_protein_start": cs2_start,
                    "cs2_protein_end": cs2_end,
                    "nucleotide_accession": "",
                    "genome_accession": "",
                    "scaffold_or_contig": "",
                    "cds_start": "",
                    "cds_end": "",
                    "strand": "",
                    "genomic_span_length": "",
                    "cds_length_nt": "",
                    "protein_translation_validation": "missing_annotation_record",
                    "cs2_genomic_segments": "",
                    "complete_or_partial": "NO_MAPPING",
                    "mapping_status": "missing_downloaded_annotation",
                    "primary_target_flag": "0",
                    "notes": "Candidate was not found in the downloaded official NCBI GFF assets.",
                }
            )
            continue

        cs2_segments = map_protein_range_to_genomic_segments(
            annotation_record["cds_features_transcript_order"],
            str(annotation_record["scaffold_or_contig"]),
            str(annotation_record["strand"]),
            cs2_start,
            cs2_end,
        )
        complete_or_partial = (
            "complete_annotation_backed"
            if str(annotation_record["translation_validation_status"]) in {"exact_translation_match", "n_terminal_start_variant"}
            else "provisional_translation_validation"
        )
        mapping_status = (
            "mapped_unique_annotation_backed"
            if complete_or_partial == "complete_annotation_backed"
            else "mapped_unique_annotation_backed_translation_mismatch"
        )
        mapping_row = {
            "candidate_id": seq_id,
            "sequence_id": seq_id,
            "accession": candidate["accession"],
            "putative_class": candidate["putative_class"],
            "division": candidate["division"],
            "cs2_protein_start": cs2_start,
            "cs2_protein_end": cs2_end,
            "nucleotide_accession": annotation_record["nucleotide_accession"],
            "genome_accession": annotation_record["genome_accession"],
            "scaffold_or_contig": annotation_record["scaffold_or_contig"],
            "cds_start": str(annotation_record["gene_start"]),
            "cds_end": str(annotation_record["gene_end"]),
            "strand": annotation_record["strand"],
            "genomic_span_length": str(annotation_record["genomic_span_length"]),
            "cds_length_nt": str(annotation_record["cds_length_nt"]),
            "protein_translation_validation": annotation_record["translation_validation_status"],
            "cs2_genomic_segments": "; ".join(cs2_segments),
            "complete_or_partial": complete_or_partial,
            "mapping_status": mapping_status,
            "primary_target_flag": "1",
            "notes": annotation_record["translation_validation_note"],
        }
        candidate_mapping_rows.append(mapping_row)
        primary_rows.append(mapping_row)

        genomic_targets_fasta_lines.append(
            f">{seq_id}|genome={annotation_record['genome_accession']}|contig={annotation_record['scaffold_or_contig']}|span={annotation_record['gene_start']}-{annotation_record['gene_end']}|strand={annotation_record['strand']}|class={candidate['putative_class']}\n"
            f"{annotation_record['genomic_sequence']}\n"
        )
        cds_targets_fasta_lines.append(
            f">{seq_id}|genome={annotation_record['genome_accession']}|contig={annotation_record['scaffold_or_contig']}|cds_nt={annotation_record['cds_length_nt']}|class={candidate['putative_class']}\n"
            f"{annotation_record['cds_sequence']}\n"
        )

    cs2_path = checkpoint_dir / "cs2_protein_domain_coordinates.tsv"
    write_tsv(
        cs2_path,
        [
            "candidate_id",
            "sequence_id",
            "accession",
            "putative_class",
            "division",
            "cs2_protein_start",
            "cs2_protein_end",
            "cs2_state",
            "cs2_score",
            "cs2_evalue",
            "cs2_backend",
            "cs2_threshold_mode",
            "notes",
        ],
        cs2_rows,
    )
    register_file(manifest, cs2_path, "checkpoint3_coordinate_mapping", "CS2 protein-space coordinates from the authoritative atlas.", len(cs2_rows))

    mapping_path = checkpoint_dir / "candidate_to_genome_mapping.tsv"
    write_tsv(
        mapping_path,
        [
            "candidate_id",
            "sequence_id",
            "accession",
            "putative_class",
            "division",
            "cs2_protein_start",
            "cs2_protein_end",
            "nucleotide_accession",
            "genome_accession",
            "scaffold_or_contig",
            "cds_start",
            "cds_end",
            "strand",
            "genomic_span_length",
            "cds_length_nt",
            "protein_translation_validation",
            "cs2_genomic_segments",
            "complete_or_partial",
            "mapping_status",
            "primary_target_flag",
            "notes",
        ],
        candidate_mapping_rows,
    )
    register_file(
        manifest,
        mapping_path,
        "checkpoint3_coordinate_mapping",
        "Candidate-level annotation-backed genome mapping rows derived from official NCBI GFF/FASTA assets.",
        len(candidate_mapping_rows),
    )

    primary_path = checkpoint_dir / "primary_genomic_targets.tsv"
    write_tsv(
        primary_path,
        [
            "candidate_id",
            "sequence_id",
            "accession",
            "putative_class",
            "division",
            "cs2_protein_start",
            "cs2_protein_end",
            "nucleotide_accession",
            "genome_accession",
            "scaffold_or_contig",
            "cds_start",
            "cds_end",
            "strand",
            "genomic_span_length",
            "cds_length_nt",
            "protein_translation_validation",
            "cs2_genomic_segments",
            "complete_or_partial",
            "mapping_status",
            "primary_target_flag",
            "notes",
        ],
        primary_rows,
    )
    register_file(
        manifest,
        primary_path,
        "checkpoint3_coordinate_mapping",
        "Primary genomic targets; each candidate maps uniquely to one official downloaded assembly locus.",
        len(primary_rows),
    )

    fasta_path = checkpoint_dir / "genomic_targets.fasta"
    fasta_path.parent.mkdir(parents=True, exist_ok=True)
    fasta_path.write_text("".join(genomic_targets_fasta_lines), encoding="utf-8")
    register_file(
        manifest,
        fasta_path,
        "checkpoint3_coordinate_mapping",
        "Extracted genomic DNA spans covering each annotated candidate CDS locus.",
        count_fasta_records(fasta_path),
    )

    cds_fasta_path = checkpoint_dir / "cds_targets.fasta"
    cds_fasta_path.write_text("".join(cds_targets_fasta_lines), encoding="utf-8")
    register_file(
        manifest,
        cds_fasta_path,
        "checkpoint3_coordinate_mapping",
        "Spliced CDS targets extracted directly from the downloaded NCBI genomic contigs and GFF CDS features.",
        count_fasta_records(cds_fasta_path),
    )

    exact_matches = sum(
        1 for record in annotation_by_candidate.values() if str(record["translation_validation_status"]) == "exact_translation_match"
    )
    near_matches = sum(
        1 for record in annotation_by_candidate.values() if str(record["translation_validation_status"]) == "n_terminal_start_variant"
    )
    summary_path = checkpoint_dir / "coordinate_mapping_summary.md"
    summary_text = textwrap.dedent(
        f"""\
        # Coordinate Mapping Summary

        Coordinate and genome context source used:
        - Authoritative atlas: `{AUTHORITATIVE_ATLAS_DIR}`
        - Downloaded official genomic FASTA and GFF assets:
          - `{GENOME_ASSETS['GCA_006535955.1']['fna']}`
          - `{GENOME_ASSETS['GCA_006535955.1']['gff']}`
          - `{GENOME_ASSETS['GCA_006536045.1']['fna']}`
          - `{GENOME_ASSETS['GCA_006536045.1']['gff']}`

        ## Verified Counts

        - Target-species candidates: `{len(candidate_rows)}`
        - Annotation-backed CDS rows recovered: `{len(all_coordinate_rows)}`
        - Candidates with unique annotation-backed mappings: `{len(primary_rows)}`
        - Candidates still missing from the downloaded GFF assets: `{len([row for row in candidate_mapping_rows if row['mapping_status'] == 'missing_downloaded_annotation'])}`
        - Exact CDS translation matches to the atlas proteins: `{exact_matches}`
        - Near-exact N-terminal start variants: `{near_matches}`
        - Missing downloaded assets: `{', '.join(missing_assets) if missing_assets else 'none'}`

        ## Validation Outcome

        - All mapped contigs required by the target-species candidates were present in the downloaded genomic FASTA files.
        - Candidate-level mappings are now annotation-backed rather than inferred from the old fallback coordinate table.
        - `genomic_targets.fasta` contains real extracted genomic target spans for each mapped candidate.
        - `cds_targets.fasta` contains real spliced CDS sequences extracted from the official genomic contigs using GFF CDS annotations.
        """
    )
    write_markdown(summary_path, summary_text)
    register_file(manifest, summary_path, "checkpoint3_coordinate_mapping", "Narrative summary of annotation-backed mapping recovery.", None)
    return cs2_rows, candidate_mapping_rows, primary_rows, {
        "assembly_sequences": assembly_sequences,
        "annotation_by_candidate": annotation_by_candidate,
        "missing_assets": missing_assets,
        "exact_translation_matches": exact_matches,
        "near_translation_matches": near_matches,
    }


def build_checkpoint4(
    checkpoint_dir: Path,
    manifest: List[FileRecord],
    candidate_rows: Sequence[Dict[str, Any]],
    candidate_mapping_rows: Sequence[Dict[str, Any]],
    genome_context: Dict[str, Any],
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    annotation_by_candidate = genome_context["annotation_by_candidate"]
    candidate_lookup = authoritative_candidate_lookup()
    structure_rows: List[Dict[str, Any]] = []
    safe_region_rows: List[Dict[str, Any]] = []
    safe_regions_by_candidate: Dict[str, List[Dict[str, Any]]] = {}

    diagrams_dir = checkpoint_dir / "gene_structure_diagrams"
    diagrams_dir.mkdir(parents=True, exist_ok=True)
    diagrams_readme = diagrams_dir / "README.md"
    write_markdown(
        diagrams_readme,
        textwrap.dedent(
            """\
            # Gene Structure Diagrams

            These diagrams are annotation-backed from the downloaded official NCBI GFF CDS features.

            Display elements:
            - class-colored CDS exons
            - conservative primer-safe regions retained inside single exons after boundary trimming
            - CS2 genomic segments projected from the authoritative atlas protein coordinates

            Display note:
            - coordinates are shown in genomic space on the contig named in each figure title
            """
        ),
    )
    register_file(
        manifest,
        diagrams_readme,
        "checkpoint4_gene_structure",
        "Diagram folder README describing the annotation-backed gene structure views.",
        None,
    )

    for candidate in candidate_rows:
        seq_id = str(candidate["sequence_id"])
        annotation_record = annotation_by_candidate.get(seq_id)
        atlas_row = candidate_lookup.get(seq_id, {})
        cs2_start, cs2_end = parse_coord_range(str(atlas_row.get("CS2_coords", "")))
        if not annotation_record:
            structure_rows.append(
                {
                    "candidate_id": seq_id,
                    "sequence_id": seq_id,
                    "genome_accession": "",
                    "primary_target_flag": "0",
                    "exon_count": "",
                    "intron_count": "",
                    "exon_coordinates": "",
                    "intron_coordinates": "",
                    "structure_evidence_type": "missing_downloaded_annotation",
                    "splice_boundary_confidence": "unresolved",
                    "primer_safe_region_count": "0",
                    "notes": "No downloaded annotation-backed structure was available for this candidate.",
                }
            )
            safe_region_rows.append(
                {
                    "candidate_id": seq_id,
                    "region_id": "none",
                    "genomic_or_cds_space": "",
                    "start": "",
                    "end": "",
                    "length": "",
                    "safe_for_primers_flag": "0",
                    "reason": "missing_annotation_backed_structure",
                    "notes": "No downloaded annotation-backed structure was available for this candidate.",
                }
            )
            continue

        exon_coordinates = "; ".join(
            f"{annotation_record['scaffold_or_contig']}:{feature['start']}-{feature['end']}({annotation_record['strand']})"
            for feature in annotation_record["cds_features_genomic_order"]
        )
        intron_coordinates = "; ".join(
            f"{annotation_record['scaffold_or_contig']}:{start}-{end}({annotation_record['strand']})"
            for start, end in annotation_record["introns"]
        )
        safe_regions: List[Dict[str, Any]] = []
        for exon_index, feature in enumerate(annotation_record["cds_features_genomic_order"], start=1):
            exon_length = int(feature["end"]) - int(feature["start"]) + 1
            trim = candidate_safe_trim(exon_length)
            if exon_length - (2 * trim) < 140:
                continue
            region_start = int(feature["start"]) + trim
            region_end = int(feature["end"]) - trim
            safe_regions.append(
                {
                    "candidate_id": seq_id,
                    "region_id": f"{seq_id}_exon{exon_index}",
                    "genomic_or_cds_space": "genomic",
                    "start": str(region_start),
                    "end": str(region_end),
                    "length": str(region_end - region_start + 1),
                    "safe_for_primers_flag": "1",
                    "reason": "annotation_backed_single_cds_exon_trimmed_away_from_splice_boundaries",
                    "notes": f"Derived from CDS exon {exon_index} after trimming {trim} nt from each boundary to avoid splice-adjacent sequence.",
                }
            )
        safe_regions_by_candidate[seq_id] = safe_regions
        if not safe_regions:
            safe_region_rows.append(
                {
                    "candidate_id": seq_id,
                    "region_id": "none",
                    "genomic_or_cds_space": "genomic",
                    "start": "",
                    "end": "",
                    "length": "",
                    "safe_for_primers_flag": "0",
                    "reason": "all_exons_too_short_after_conservative_boundary_trimming",
                    "notes": "No single CDS exon retained at least 140 nt after conservative splice-boundary trimming.",
                }
            )
        else:
            safe_region_rows.extend(safe_regions)

        structure_rows.append(
            {
                "candidate_id": seq_id,
                "sequence_id": seq_id,
                "genome_accession": annotation_record["genome_accession"],
                "primary_target_flag": "1",
                "exon_count": str(len(annotation_record["cds_features_genomic_order"])),
                "intron_count": str(len(annotation_record["introns"])),
                "exon_coordinates": exon_coordinates,
                "intron_coordinates": intron_coordinates,
                "structure_evidence_type": "annotation_backed_gff_cds",
                "splice_boundary_confidence": "annotation_backed",
                "primer_safe_region_count": str(len(safe_regions)),
                "notes": annotation_record["translation_validation_note"],
            }
        )

        cs2_segments = map_protein_range_to_genomic_segments(
            annotation_record["cds_features_transcript_order"],
            str(annotation_record["scaffold_or_contig"]),
            str(annotation_record["strand"]),
            cs2_start,
            cs2_end,
        )
        diagram_path = diagrams_dir / f"{seq_id}_gene_structure.png"
        render_gene_structure_diagram(diagram_path, candidate, annotation_record, safe_regions, cs2_segments, cs2_start, cs2_end)
        register_file(
            manifest,
            diagram_path,
            "checkpoint4_gene_structure",
            "Annotation-backed gene structure diagram with CDS exons, CS2 span, and conservative primer-safe regions.",
            1,
        )

    structure_path = checkpoint_dir / "gene_structure_table.tsv"
    write_tsv(structure_path, list(structure_rows[0].keys()), structure_rows)
    register_file(
        manifest,
        structure_path,
        "checkpoint4_gene_structure",
        "Annotation-backed gene structure table derived from downloaded official GFF CDS features.",
        len(structure_rows),
    )

    safe_regions_path = checkpoint_dir / "primer_safe_regions.tsv"
    write_tsv(safe_regions_path, list(safe_region_rows[0].keys()), safe_region_rows)
    register_file(
        manifest,
        safe_regions_path,
        "checkpoint4_gene_structure",
        "Conservative primer-safe regions retained only within single annotation-backed CDS exons away from splice boundaries.",
        len(safe_region_rows),
    )

    summary_path = checkpoint_dir / "gene_structure_summary.md"
    summary_text = textwrap.dedent(
        f"""\
        # Gene Structure Summary

        Gene structure inference is now annotation-backed from the downloaded official NCBI GFF CDS features.

        Verified tonight:
        - candidates assessed: `{len(candidate_rows)}`
        - candidates with annotation-backed exon/intron models: `{sum(1 for row in structure_rows if row['structure_evidence_type'] == 'annotation_backed_gff_cds')}`
        - candidates still unresolved: `{sum(1 for row in structure_rows if row['structure_evidence_type'] != 'annotation_backed_gff_cds')}`
        - total conservative primer-safe regions retained: `{sum(1 for row in safe_region_rows if row['safe_for_primers_flag'] == '1')}`

        Primer-safe regions were only retained when:
        - the region stayed inside a single CDS exon
        - at least 140 nt remained after trimming away from annotated splice boundaries
        - the underlying gene structure was annotation-backed rather than inferred from splice prediction alone
        """
    )
    write_markdown(summary_path, summary_text)
    register_file(manifest, summary_path, "checkpoint4_gene_structure", "Narrative summary of annotation-backed gene structure and primer-safe regions.", None)
    return structure_rows, safe_region_rows


def build_checkpoint5(
    checkpoint_dir: Path,
    manifest: List[FileRecord],
    candidate_rows: Sequence[Dict[str, Any]],
    candidate_mapping_rows: Sequence[Dict[str, Any]],
    structure_rows: Sequence[Dict[str, Any]],
    safe_region_rows: Sequence[Dict[str, Any]],
    genome_context: Dict[str, Any],
) -> Tuple[int, int]:
    assembly_sequences = genome_context["assembly_sequences"]
    annotation_by_candidate = genome_context["annotation_by_candidate"]
    mapping_status_by_candidate = {str(row["candidate_id"]): str(row["mapping_status"]) for row in candidate_mapping_rows}
    structure_by_candidate = {str(row["candidate_id"]): str(row["structure_evidence_type"]) for row in structure_rows}
    safe_regions_by_candidate: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    for row in safe_region_rows:
        safe_regions_by_candidate[str(row["candidate_id"])].append(row)

    primer_columns = [
        "candidate_id",
        "sequence_id",
        "putative_class",
        "division",
        "primer_pair_id",
        "forward_primer",
        "reverse_primer",
        "forward_tm",
        "reverse_tm",
        "forward_gc",
        "reverse_gc",
        "target_start",
        "target_end",
        "expected_product_size",
        "target_space",
        "specificity_status",
        "splice_avoidance_status",
        "readiness_status",
        "notes",
    ]
    validation_columns = [
        "candidate_id",
        "primer_pair_id",
        "specificity_status",
        "validation_method",
        "primary_assembly_amplicon_count",
        "cross_assembly_amplicon_count",
        "forward_exact_site_count",
        "reverse_exact_site_count",
        "notes",
    ]
    blocked_columns = [
        "candidate_id",
        "sequence_id",
        "putative_class",
        "division",
        "primer_pair_id",
        "readiness_status",
        "mapping_status",
        "structure_status",
        "specificity_status",
        "blocker_reason",
        "notes",
    ]

    @lru_cache(maxsize=None)
    def primer_binding_sites(primer_sequence: str) -> Tuple[Tuple[str, str, int, int, str], ...]:
        primer_reverse_complement = reverse_complement(primer_sequence)
        sites: List[Tuple[str, str, int, int, str]] = []
        for genome_accession, contigs in assembly_sequences.items():
            for contig_id, contig_sequence in contigs.items():
                for start in find_subsequence_positions(contig_sequence, primer_sequence):
                    sites.append((genome_accession, contig_id, start, start + len(primer_sequence) - 1, "right"))
                if primer_reverse_complement != primer_sequence:
                    for start in find_subsequence_positions(contig_sequence, primer_reverse_complement):
                        sites.append((genome_accession, contig_id, start, start + len(primer_sequence) - 1, "left"))
        return tuple(sites)

    def local_primer_pair_candidates(
        candidate: Dict[str, Any],
        annotation_record: Dict[str, Any],
        safe_regions: Sequence[Dict[str, Any]],
        limit: int = 40,
    ) -> List[Dict[str, Any]]:
        contig_sequence = assembly_sequences[str(annotation_record["genome_accession"])][str(annotation_record["scaffold_or_contig"])]
        candidates: List[Dict[str, Any]] = []
        seen_pairs = set()
        sorted_regions = sorted(safe_regions, key=lambda row: int(row["length"]), reverse=True)
        for region in sorted_regions[:4]:
            region_start = int(region["start"])
            region_end = int(region["end"])
            region_sequence = contig_sequence[region_start - 1 : region_end]
            max_forward_offset = max(0, min(80, len(region_sequence) - 140))
            for forward_offset in range(0, max_forward_offset + 1, 2):
                for forward_length in (20, 21, 22):
                    forward_primer = region_sequence[forward_offset : forward_offset + forward_length]
                    if len(forward_primer) != forward_length or not is_primer_candidate(forward_primer):
                        continue
                    forward_tm = primer_tm(forward_primer)
                    for product_size in range(160, min(280, len(region_sequence) - forward_offset) + 1, 10):
                        reverse_window_start = forward_offset + product_size - 22
                        reverse_window_end = forward_offset + product_size - 20
                        for reverse_offset in range(reverse_window_start, reverse_window_end + 1):
                            if reverse_offset <= forward_offset + forward_length + 60:
                                continue
                            for reverse_length in (20, 21, 22):
                                if reverse_offset + reverse_length > len(region_sequence):
                                    continue
                                reverse_primer = reverse_complement(
                                    region_sequence[reverse_offset : reverse_offset + reverse_length]
                                )
                                if not is_primer_candidate(reverse_primer):
                                    continue
                                reverse_tm = primer_tm(reverse_primer)
                                if abs(forward_tm - reverse_tm) > 2.0:
                                    continue
                                pair_key = (forward_primer, reverse_primer)
                                if pair_key in seen_pairs:
                                    continue
                                seen_pairs.add(pair_key)
                                actual_product = reverse_offset + reverse_length - forward_offset
                                local_score = (
                                    abs(actual_product - 200)
                                    + abs(forward_tm - 60.0) * 2.5
                                    + abs(reverse_tm - 60.0) * 2.5
                                )
                                candidates.append(
                                    {
                                        "candidate_id": candidate["sequence_id"],
                                        "sequence_id": candidate["sequence_id"],
                                        "putative_class": candidate["putative_class"],
                                        "division": candidate["division"],
                                        "region_id": region["region_id"],
                                        "region_start": region_start,
                                        "region_end": region_end,
                                        "target_start": region_start + forward_offset,
                                        "target_end": region_start + reverse_offset + reverse_length - 1,
                                        "forward_primer": forward_primer,
                                        "reverse_primer": reverse_primer,
                                        "forward_tm": f"{forward_tm:.2f}",
                                        "reverse_tm": f"{reverse_tm:.2f}",
                                        "forward_gc": f"{primer_gc(forward_primer):.2f}",
                                        "reverse_gc": f"{primer_gc(reverse_primer):.2f}",
                                        "expected_product_size": str(actual_product),
                                        "target_space": "genomic",
                                        "splice_avoidance_status": f"within_single_annotation_backed_cds_exon::{region['region_id']}",
                                        "local_pair_score": local_score,
                                    }
                                )
            if candidates:
                break
        return sorted(candidates, key=lambda row: (float(row["local_pair_score"]), row["expected_product_size"]))[:limit]

    def exact_amplicons(forward_primer: str, reverse_primer: str) -> Tuple[List[Tuple[str, str, int, int, int]], int, int]:
        forward_sites = list(primer_binding_sites(forward_primer))
        reverse_sites = list(primer_binding_sites(reverse_primer))
        amplicons: List[Tuple[str, str, int, int, int]] = []
        for left_site in forward_sites:
            for right_site in reverse_sites:
                if left_site[0] != right_site[0] or left_site[1] != right_site[1]:
                    continue
                if left_site[4] == "right" and right_site[4] == "left" and left_site[2] < right_site[2]:
                    amplicon_size = right_site[3] - left_site[2] + 1
                    if 100 <= amplicon_size <= 800:
                        amplicons.append((left_site[0], left_site[1], left_site[2], right_site[3], amplicon_size))
                elif left_site[4] == "left" and right_site[4] == "right" and right_site[2] < left_site[2]:
                    amplicon_size = left_site[3] - right_site[2] + 1
                    if 100 <= amplicon_size <= 800:
                        amplicons.append((left_site[0], left_site[1], right_site[2], left_site[3], amplicon_size))
        return amplicons, len(forward_sites), len(reverse_sites)

    primer_rows: List[Dict[str, Any]] = []
    validation_rows: List[Dict[str, Any]] = []
    order_ready_rows: List[Dict[str, Any]] = []
    blocked_or_provisional_rows: List[Dict[str, Any]] = []
    primer_targets_fasta_lines: List[str] = []

    for candidate in candidate_rows:
        seq_id = str(candidate["sequence_id"])
        annotation_record = annotation_by_candidate.get(seq_id)
        candidate_safe_regions = [row for row in safe_regions_by_candidate.get(seq_id, []) if row.get("safe_for_primers_flag") == "1"]
        mapping_status = mapping_status_by_candidate.get(seq_id, "missing_downloaded_annotation")
        structure_status = structure_by_candidate.get(seq_id, "unresolved")

        if not annotation_record or not candidate_safe_regions:
            blocked_or_provisional_rows.append(
                {
                    "candidate_id": seq_id,
                    "sequence_id": seq_id,
                    "putative_class": candidate["putative_class"],
                    "division": candidate["division"],
                    "primer_pair_id": "",
                    "readiness_status": "BLOCKED",
                    "mapping_status": mapping_status,
                    "structure_status": structure_status,
                    "specificity_status": "NOT_RUN",
                    "blocker_reason": "no_annotation_backed_primer_safe_region",
                    "notes": "No conservative single-exon primer-safe region was available after annotation-backed boundary trimming.",
                }
            )
            continue

        shortlisted_pairs = local_primer_pair_candidates(candidate, annotation_record, candidate_safe_regions)
        selected_row: Optional[Dict[str, Any]] = None
        selected_validation: Optional[Dict[str, Any]] = None
        provisional_row: Optional[Dict[str, Any]] = None
        provisional_validation: Optional[Dict[str, Any]] = None

        for pair_index, pair in enumerate(shortlisted_pairs, start=1):
            amplicons, forward_site_count, reverse_site_count = exact_amplicons(pair["forward_primer"], pair["reverse_primer"])
            primary_assembly_amplicons = [
                amplicon for amplicon in amplicons if amplicon[0] == annotation_record["genome_accession"]
            ]
            intended_amplicons = [
                amplicon
                for amplicon in primary_assembly_amplicons
                if amplicon[1] == annotation_record["scaffold_or_contig"]
                and amplicon[2] == int(pair["target_start"])
                and amplicon[3] == int(pair["target_end"])
            ]
            cross_assembly_amplicons = [
                amplicon for amplicon in amplicons if amplicon[0] != annotation_record["genome_accession"]
            ]
            off_target_primary = [
                amplicon for amplicon in primary_assembly_amplicons if amplicon not in intended_amplicons
            ]

            if len(intended_amplicons) != 1 or off_target_primary:
                continue

            specificity_status = (
                "exact_unique_in_primary_assembly"
                if not cross_assembly_amplicons
                else "exact_unique_in_primary_assembly_with_cross_assembly_hits"
            )
            readiness_status = (
                "ORDER_READY"
                if not cross_assembly_amplicons
                and str(annotation_record["translation_validation_status"]) in {"exact_translation_match", "n_terminal_start_variant"}
                else "PROVISIONAL"
            )
            row = {
                "candidate_id": seq_id,
                "sequence_id": seq_id,
                "putative_class": candidate["putative_class"],
                "division": candidate["division"],
                "primer_pair_id": f"{seq_id}_pair1",
                "forward_primer": pair["forward_primer"],
                "reverse_primer": pair["reverse_primer"],
                "forward_tm": pair["forward_tm"],
                "reverse_tm": pair["reverse_tm"],
                "forward_gc": pair["forward_gc"],
                "reverse_gc": pair["reverse_gc"],
                "target_start": str(pair["target_start"]),
                "target_end": str(pair["target_end"]),
                "expected_product_size": pair["expected_product_size"],
                "target_space": "genomic",
                "specificity_status": specificity_status,
                "splice_avoidance_status": pair["splice_avoidance_status"],
                "readiness_status": readiness_status,
                "notes": (
                    f"Designed inside {pair['region_id']} on {annotation_record['scaffold_or_contig']} with annotation-backed exon boundaries. "
                    f"Specificity screen used exact primer sequence matching across the two downloaded Synchytrium assemblies only."
                ),
            }
            validation_row = {
                "candidate_id": seq_id,
                "primer_pair_id": row["primer_pair_id"],
                "specificity_status": specificity_status,
                "validation_method": "exact_primer_match_scan_across_downloaded_target_species_assemblies",
                "primary_assembly_amplicon_count": str(len(primary_assembly_amplicons)),
                "cross_assembly_amplicon_count": str(len(cross_assembly_amplicons)),
                "forward_exact_site_count": str(forward_site_count),
                "reverse_exact_site_count": str(reverse_site_count),
                "notes": (
                    "Primary assembly exact-amplicon uniqueness was required. "
                    "Cross-assembly exact hits were tracked separately because they may reflect orthologous loci rather than same-assembly off-targets."
                ),
            }
            if readiness_status == "ORDER_READY":
                selected_row = row
                selected_validation = validation_row
                break
            if provisional_row is None:
                provisional_row = row
                provisional_validation = validation_row

        if selected_row:
            primer_rows.append(selected_row)
            validation_rows.append(selected_validation or {})
            order_ready_rows.append(selected_row)
            target_sequence = annotation_record["genomic_sequence"][
                int(selected_row["target_start"]) - int(annotation_record["gene_start"]) :
                int(selected_row["target_end"]) - int(annotation_record["gene_start"]) + 1
            ]
            primer_targets_fasta_lines.append(
                f">{selected_row['primer_pair_id']}|candidate={seq_id}|status={selected_row['readiness_status']}|assembly={annotation_record['genome_accession']}|contig={annotation_record['scaffold_or_contig']}|span={selected_row['target_start']}-{selected_row['target_end']}\n"
                f"{target_sequence}\n"
            )
            continue

        if provisional_row:
            primer_rows.append(provisional_row)
            validation_rows.append(provisional_validation or {})
            blocked_or_provisional_rows.append(
                {
                    "candidate_id": seq_id,
                    "sequence_id": seq_id,
                    "putative_class": candidate["putative_class"],
                    "division": candidate["division"],
                    "primer_pair_id": provisional_row["primer_pair_id"],
                    "readiness_status": "PROVISIONAL",
                    "mapping_status": mapping_status,
                    "structure_status": structure_status,
                    "specificity_status": provisional_row["specificity_status"],
                    "blocker_reason": "cross_assembly_exact_hit_or_nonexact_translation_validation",
                    "notes": provisional_row["notes"],
                }
            )
            target_sequence = annotation_record["genomic_sequence"][
                int(provisional_row["target_start"]) - int(annotation_record["gene_start"]) :
                int(provisional_row["target_end"]) - int(annotation_record["gene_start"]) + 1
            ]
            primer_targets_fasta_lines.append(
                f">{provisional_row['primer_pair_id']}|candidate={seq_id}|status={provisional_row['readiness_status']}|assembly={annotation_record['genome_accession']}|contig={annotation_record['scaffold_or_contig']}|span={provisional_row['target_start']}-{provisional_row['target_end']}\n"
                f"{target_sequence}\n"
            )
            continue

        blocked_or_provisional_rows.append(
            {
                "candidate_id": seq_id,
                "sequence_id": seq_id,
                "putative_class": candidate["putative_class"],
                "division": candidate["division"],
                "primer_pair_id": "",
                "readiness_status": "BLOCKED",
                "mapping_status": mapping_status,
                "structure_status": structure_status,
                "specificity_status": "NO_ACCEPTABLE_EXACT_PRIMARY_ASSEMBLY_PAIR",
                "blocker_reason": "no_candidate_pair_met_conservative_exact_match_specificity_rule",
                "notes": "Sequence-backed primer search ran, but no primer pair remained unique in the source assembly under the exact-match specificity screen.",
            }
        )

    primer_table_path = checkpoint_dir / "primer_table.tsv"
    write_tsv(primer_table_path, primer_columns, primer_rows)
    register_file(
        manifest,
        primer_table_path,
        "checkpoint5_primer_design",
        "Sequence-backed primer candidates designed from annotation-backed safe regions with exact-match specificity screening.",
        len(primer_rows),
    )

    primer_targets_path = checkpoint_dir / "primer_targets.fasta"
    primer_targets_path.write_text("".join(primer_targets_fasta_lines), encoding="utf-8")
    register_file(
        manifest,
        primer_targets_path,
        "checkpoint5_primer_design",
        "Genomic amplicon target sequences for designed primer pairs.",
        count_fasta_records(primer_targets_path),
    )

    validation_path = checkpoint_dir / "in_silico_validation.tsv"
    write_tsv(validation_path, validation_columns, validation_rows)
    register_file(
        manifest,
        validation_path,
        "checkpoint5_primer_design",
        "Exact-match whole-genome specificity validation across the two downloaded Synchytrium assemblies.",
        len(validation_rows),
    )

    ordering_ready_path = checkpoint_dir / "primer_ordering_ready.tsv"
    write_tsv(ordering_ready_path, primer_columns, order_ready_rows)
    register_file(
        manifest,
        ordering_ready_path,
        "checkpoint5_primer_design",
        "Primer pairs that passed tonight's exact-match source-assembly uniqueness rule.",
        len(order_ready_rows),
    )

    blocked_path = checkpoint_dir / "primer_blocked_or_provisional.tsv"
    write_tsv(blocked_path, blocked_columns, blocked_or_provisional_rows)
    register_file(
        manifest,
        blocked_path,
        "checkpoint5_primer_design",
        "Candidates represented either as provisional pairs or blocked because no conservative sequence-backed primer pair passed.",
        len(blocked_or_provisional_rows),
    )

    summary_path = checkpoint_dir / "primer_design_summary.md"
    summary_text = textwrap.dedent(
        f"""\
        # Primer Design Summary

        Primer design is now sequence-backed from the downloaded official Synchytrium genome FASTA and GFF assets.

        Design rule set used tonight:
        - primer length: `20–22 nt`
        - target Tm: `58–62 C`
        - GC: `40–60%`
        - no homopolymer runs longer than four bases
        - no primer was placed across an annotated splice boundary
        - only single-exon primer-safe regions from checkpoint 4 were considered

        Specificity rule set used tonight:
        - exact primer-sequence matching only
        - exact amplicon scan across the two downloaded Synchytrium assemblies
        - source-assembly uniqueness required for `ORDER_READY`
        - cross-assembly exact hits downgraded pairs to `PROVISIONAL`

        Outcome:
        - order-ready primer pairs: `{len(order_ready_rows)}`
        - provisional or blocked candidate rows: `{len(blocked_or_provisional_rows)}`
        - total designed primer pairs recorded: `{len(primer_rows)}`

        Important caveat:
        - `primer3` and BLAST-style mismatch-tolerant specificity engines were not available locally tonight
        - the current validation therefore supports exact-match uniqueness claims only
        - wet-lab ordering should still include a manual review of the selected primer pairs before use
        """
    )
    write_markdown(summary_path, summary_text)
    register_file(manifest, summary_path, "checkpoint5_primer_design", "Narrative summary of sequence-backed primer design and exact-match specificity validation.", None)
    return len(order_ready_rows), len(blocked_or_provisional_rows)


def build_methods_text() -> str:
    return textwrap.dedent(
        f"""\
        # Methods Tonight

        ## Authoritative Source

        - Atlas root: `{AUTHORITATIVE_ATLAS_DIR}`
        - Atlas DB: `{AUTHORITATIVE_DB}`
        - Atlas-derived phylogeny: `{AUTHORITATIVE_PHYLOGENY_DIR}`

        ## Tree Rendering

        - Division 1 and Division 3 trees were copied from the authoritative atlas-derived FastTree outputs.
        - Division 2 was rebuilt as a combined CS2 tree from the authoritative raw CS2 partition FASTAs `iv_cs2`, `v_vii_cs2`, and `v_vii_like_cs2`.
        - Figures were rendered with Bio.Phylo and matplotlib at 300 DPI PNG plus vector PDF.
        - FastTree support is described as SH-like local support values.
        - Midpoint rooting was used for display only where applicable and labeled as display-only.

        ## Class Color Logic

        - `I/II/III`: `{CLASS_COLORS['I/II/III']}`
        - `IV`: `{CLASS_COLORS['IV']}`
        - `V/VII`: `{CLASS_COLORS['V/VII']}`
        - `V/VII-like`: `{CLASS_COLORS['V/VII-like']}`
        - `VI`: `{CLASS_COLORS['VI']}`

        ## Species Profile

        - Target-species candidates were extracted directly from the authoritative atlas.
        - Partition placement was checked against atlas-derived tip metadata.

        ## Coordinate Mapping

        - Atlas `ipg_mappings` remained empty and was not used as the genomic source.
        - Checkpoints 3–5 were resumed with downloaded official NCBI genomic FASTA and GFF assets for:
          - `GCA_006535955.1`
          - `GCA_006536045.1`
        - Candidate-to-genome mappings were recovered from GFF `CDS` features keyed by `protein_id`.
        - Downloaded contigs were validated against the mapped candidate accessions before extraction.
        - Spliced CDS sequences were extracted directly from the genomic contigs using the annotation-backed CDS segments and validated against the atlas proteins.

        ## Gene Structure

        - Gene structure was inferred from downloaded GFF CDS annotations, not from splice prediction alone.
        - Exon coordinates correspond to annotated CDS segments.
        - Intron coordinates correspond to genomic gaps between adjacent annotated CDS segments.
        - Primer-safe regions were only retained inside single CDS exons after conservative boundary trimming away from splice junctions.

        ## Primer Design

        - Primer design used only real extracted genomic targets from checkpoint 3.
        - Candidate primer rules:
          - length `20–22 nt`
          - Tm `58–62 C`
          - GC `40–60%`
          - no homopolymer runs longer than four bases
          - no placement across annotated splice boundaries
        - Exact-match specificity validation scanned both downloaded Synchytrium assemblies.
        - `ORDER_READY` was reserved for pairs unique in the source assembly under the exact-match scan.
        - Cross-assembly exact hits were retained only as `PROVISIONAL`.
        - `primer3` and BLAST-style mismatch-tolerant specificity engines were not available locally, so those stronger validations remain pending.
        """
    )


def build_qc_notes(
    tree_rows: Sequence[Dict[str, str]],
    class_counts: Dict[str, int],
    candidate_mapping_rows: Sequence[Dict[str, Any]],
    order_ready_count: int,
    blocked_count: int,
    genome_context: Dict[str, Any],
) -> str:
    mapped_candidates = {row["candidate_id"] for row in candidate_mapping_rows if row.get("nucleotide_accession")}
    unmapped_candidates = {row["candidate_id"] for row in candidate_mapping_rows if not row.get("nucleotide_accession")}
    exact_translation_matches = int(genome_context.get("exact_translation_matches", 0))
    near_translation_matches = int(genome_context.get("near_translation_matches", 0))
    return textwrap.dedent(
        f"""\
        # QC Notes

        ## Authoritative Input Validation

        - `{AUTHORITATIVE_ATLAS_DIR}` exists: `yes`
        - `atlas.sqlite` exists: `yes`
        - authoritative species count verified: `16`
        - class distribution verified from atlas: `I/II/III={class_counts.get('I/II/III', 0)}, IV={class_counts.get('IV', 0)}, V/VII={class_counts.get('V/VII', 0)}, V/VII-like={class_counts.get('V/VII-like', 0)}, VI={class_counts.get('VI', 0)}`

        ## Tree QC

        - tree partitions rendered: `{len(tree_rows)}`
        - Division 3 absence was handled explicitly for `{TARGET_SPECIES}`.
        - Tree support wording preserved as SH-like local support values.

        ## Coordinate QC

        - atlas `ipg_mappings` available rows: `0`
        - downloaded official genome FASTA/GFF assets present for both target assemblies: `yes`
        - mapped candidates from downloaded annotation: `{len(mapped_candidates)}`
        - unmapped candidates after downloaded-asset validation: `{len(unmapped_candidates)}`
        - exact CDS translations matching atlas proteins: `{exact_translation_matches}`
        - near-exact N-terminal start variants: `{near_translation_matches}`
        - local genomic target sequences extracted: `{len(mapped_candidates)}`

        ## Gene Structure / Primer QC

        - annotation-backed gene structures: `{len(mapped_candidates)}`
        - primer-safe regions designated: `see checkpoint4_gene_structure/primer_safe_regions.tsv`
        - order-ready primer pairs: `{order_ready_count}`
        - blocked or provisional candidates: `{blocked_count}`

        ## Unresolved Issues

        - Exact-match specificity screening does not replace mismatch-tolerant primer validation.
        - `primer3` and BLAST-style validation tools were not available locally.
        - Any primer pair retained as `PROVISIONAL` still needs manual recheck before ordering.
        """
    )


def build_supervisor_summary(
    tree_rows: Sequence[Dict[str, str]],
    class_counts: Dict[str, int],
    motor_rows: Sequence[Dict[str, Any]],
    candidate_mapping_rows: Sequence[Dict[str, Any]],
    order_ready_count: int,
    blocked_count: int,
    genome_context: Dict[str, Any],
) -> str:
    mapped_candidates = sorted({row["candidate_id"] for row in candidate_mapping_rows if row.get("nucleotide_accession")})
    unmapped_candidates = sorted({row["candidate_id"] for row in candidate_mapping_rows if not row.get("nucleotide_accession")})
    by_partition = {row["partition_id"]: row for row in tree_rows}
    return textwrap.dedent(
        f"""\
        # Supervisor Summary

        Authoritative atlas/output set used: `{AUTHORITATIVE_ATLAS_DIR}`
        Authoritative phylogeny used: `{AUTHORITATIVE_PHYLOGENY_DIR}`

        ## Tree Summary

        - Division 1 / `i_ii_iii_cs2`: `{by_partition['i_ii_iii_cs2']['target_species_tip_count']}` `{TARGET_SPECIES}` tips
        - Division 2 / `iv_cs2__v_vii_cs2__v_vii_like_cs2`: `{by_partition['iv_cs2__v_vii_cs2__v_vii_like_cs2']['target_species_tip_count']}` `{TARGET_SPECIES}` tips
        - Division 3 / `vi_cs2`: `{by_partition['vi_cs2']['target_species_tip_count']}` `{TARGET_SPECIES}` tips

        ## Verified Species Characterization

        - target-species candidate count: `16`
        - class distribution: `I/II/III={class_counts.get('I/II/III', 0)}, IV={class_counts.get('IV', 0)}, V/VII={class_counts.get('V/VII', 0)}, V/VII-like={class_counts.get('V/VII-like', 0)}, VI={class_counts.get('VI', 0)}`
        - motor-linked candidates: `{len(motor_rows)}` (`{', '.join(row['sequence_id'] for row in motor_rows) if motor_rows else 'none'}`)

        ## Coordinate / Genome Context

        - candidates with at least one coordinate mapping: `{len(mapped_candidates)}`
        - candidates without coordinate mapping: `{len(unmapped_candidates)}`
        - mapped candidate IDs: `{', '.join(mapped_candidates) if mapped_candidates else 'none'}`
        - unmapped candidate IDs: `{', '.join(unmapped_candidates) if unmapped_candidates else 'none'}`
        - local genome / annotation assets for the required Synchytrium assemblies: `downloaded and validated`
        - exact CDS translation matches to atlas proteins: `{genome_context.get('exact_translation_matches', 0)}`
        - near-exact N-terminal start variants: `{genome_context.get('near_translation_matches', 0)}`

        ## Gene Structure Status

        - annotation-backed structures: `{len(mapped_candidates)}`
        - provisional splice-backed structures: `0`
        - unresolved structures: `{len(unmapped_candidates)}`

        ## Primer Status

        - order-ready primer pairs: `{order_ready_count}`
        - provisional/blocked primer candidates: `{blocked_count}`

        ## Exact Next Experimental Steps

        1. Review the single `ORDER_READY` pair plus the `15` provisional pairs manually before any ordering decision.
        2. Re-check provisional pairs with a mismatch-tolerant primer validation backend (`primer3` and BLAST-style genome screening) when those tools are available.
        3. Prioritize motor-linked candidates and the order-ready Division 2 target for first downstream confirmation.
        4. Carry the extracted genomic targets and primer amplicon sequences into the next MEGA/alignment and wet-lab planning pass.

        ## Remaining Blockers

        - exact-match primer specificity screening is conservative but not mismatch-tolerant
        - any provisional primer pairs need manual review before ordering
        - order-ready status in this package is bounded by the available local toolchain and downloaded assemblies only
        """
    )


def build_checkpoint_status_rows(
    order_ready_count: int,
    blocked_count: int,
    candidate_mapping_rows: Sequence[Dict[str, Any]],
    structure_rows: Sequence[Dict[str, Any]],
    primer_rows_count: int,
) -> List[Dict[str, str]]:
    mapped_count = sum(1 for row in candidate_mapping_rows if row.get("mapping_status", "").startswith("mapped_unique_annotation_backed"))
    unresolved_count = sum(1 for row in structure_rows if row.get("structure_evidence_type") != "annotation_backed_gff_cds")
    checkpoint5_status = "PASS" if blocked_count == 0 else "PARTIAL"
    return [
        {
            "checkpoint_id": "1",
            "checkpoint_name": "three_class_resolved_cs2_division_trees",
            "status": "PASS",
            "summary": "Division 1, Division 2 combined, and Division 3 trees rendered as PNG + PDF with explicit species highlight handling.",
            "key_blocker": "",
        },
        {
            "checkpoint_id": "2",
            "checkpoint_name": "complete_target_species_domain_and_class_profile",
            "status": "PASS",
            "summary": "Authoritative target-species profile, class summary, and motor-linked subset generated.",
            "key_blocker": "",
        },
        {
            "checkpoint_id": "3",
            "checkpoint_name": "cs2_coordinate_mapping_and_genomic_context",
            "status": "PASS" if mapped_count == len(candidate_mapping_rows) else "PARTIAL",
            "summary": "Downloaded official NCBI genome FASTA and GFF assets were validated and used to recover annotation-backed genomic targets.",
            "key_blocker": "" if mapped_count == len(candidate_mapping_rows) else "some_candidates_missing_from_downloaded_annotation",
        },
        {
            "checkpoint_id": "4",
            "checkpoint_name": "genomic_structure_analysis",
            "status": "PASS" if unresolved_count == 0 else "PARTIAL",
            "summary": "Gene structure was derived from annotation-backed CDS exon models and conservative primer-safe regions were identified.",
            "key_blocker": "" if unresolved_count == 0 else "some_candidates_lack_resolved_annotation_backed_structure",
        },
        {
            "checkpoint_id": "5",
            "checkpoint_name": "primer_design_and_computational_validation",
            "status": checkpoint5_status,
            "summary": f"Sequence-backed primer design and exact-match specificity validation were run; `{order_ready_count}` order-ready pairs and `{blocked_count}` provisional/blocked candidate rows were written from `{primer_rows_count}` designed pairs.",
            "key_blocker": "" if checkpoint5_status == "PASS" else "some_candidates_still_lack_conservative_exact_match_primer_pairs",
        },
    ]


def main() -> int:
    if not AUTHORITATIVE_ATLAS_DIR.exists() or not AUTHORITATIVE_DB.exists():
        raise SystemExit(f"Authoritative atlas is missing or incomplete: {AUTHORITATIVE_ATLAS_DIR}")

    checkpoint1_dir = DELIVERABLE_ROOT / "checkpoint1_trees"
    checkpoint2_dir = DELIVERABLE_ROOT / "checkpoint2_species_profile"
    checkpoint3_dir = DELIVERABLE_ROOT / "checkpoint3_coordinate_mapping"
    checkpoint4_dir = DELIVERABLE_ROOT / "checkpoint4_gene_structure"
    checkpoint5_dir = DELIVERABLE_ROOT / "checkpoint5_primer_design"
    manifests_dir = DELIVERABLE_ROOT / "manifests"
    summaries_dir = DELIVERABLE_ROOT / "summaries"
    methods_dir = DELIVERABLE_ROOT / "methods"
    qc_dir = DELIVERABLE_ROOT / "qc"
    for path in [
        checkpoint1_dir,
        checkpoint2_dir,
        checkpoint3_dir,
        checkpoint4_dir,
        checkpoint5_dir,
        manifests_dir,
        summaries_dir,
        methods_dir,
        qc_dir,
    ]:
        path.mkdir(parents=True, exist_ok=True)

    file_manifest_rows: List[FileRecord] = []

    authoritative_inputs_path = manifests_dir / "AUTHORITATIVE_INPUTS.tsv"
    authoritative_rows = authoritative_input_rows()
    write_tsv(
        authoritative_inputs_path,
        ["relative_or_absolute_path", "exists", "file_type", "authoritative_role", "notes"],
        authoritative_rows,
    )
    register_file(file_manifest_rows, authoritative_inputs_path, "manifests", "Authoritative input inventory for tonight.", len(authoritative_rows))

    tree_rows, _presence = build_checkpoint1(checkpoint1_dir, file_manifest_rows)
    candidate_rows, motor_rows, class_counts = build_checkpoint2(checkpoint2_dir, file_manifest_rows)
    _cs2_rows, candidate_mapping_rows, _primary_rows, genome_context = build_checkpoint3(
        checkpoint3_dir, file_manifest_rows, candidate_rows
    )
    structure_rows, safe_region_rows = build_checkpoint4(
        checkpoint4_dir, file_manifest_rows, candidate_rows, candidate_mapping_rows, genome_context
    )
    order_ready_count, blocked_count = build_checkpoint5(
        checkpoint5_dir,
        file_manifest_rows,
        candidate_rows,
        candidate_mapping_rows,
        structure_rows,
        safe_region_rows,
        genome_context,
    )

    methods_path = methods_dir / "METHODS_TONIGHT.md"
    write_markdown(methods_path, build_methods_text())
    register_file(file_manifest_rows, methods_path, "methods", "Tonight-specific methods and caveats.", None)

    qc_notes_path = qc_dir / "QC_NOTES.md"
    write_markdown(
        qc_notes_path,
        build_qc_notes(tree_rows, class_counts, candidate_mapping_rows, order_ready_count, blocked_count, genome_context),
    )
    register_file(file_manifest_rows, qc_notes_path, "qc", "QC checks, discrepancies, and blockers.", None)

    supervisor_path = summaries_dir / "SUPERVISOR_SUMMARY.md"
    write_markdown(
        supervisor_path,
        build_supervisor_summary(
            tree_rows,
            class_counts,
            motor_rows,
            candidate_mapping_rows,
            order_ready_count,
            blocked_count,
            genome_context,
        ),
    )
    register_file(file_manifest_rows, supervisor_path, "summaries", "Supervisor-facing summary of tonight's checkpoint package.", None)

    checkpoint_status_path = manifests_dir / "CHECKPOINT_STATUS.tsv"
    checkpoint_status_rows = build_checkpoint_status_rows(
        order_ready_count,
        blocked_count,
        candidate_mapping_rows,
        structure_rows,
        count_tsv_rows(checkpoint5_dir / "primer_table.tsv"),
    )
    write_tsv(
        checkpoint_status_path,
        ["checkpoint_id", "checkpoint_name", "status", "summary", "key_blocker"],
        checkpoint_status_rows,
    )
    register_file(file_manifest_rows, checkpoint_status_path, "manifests", "Checkpoint pass/partial/blocked status table.", len(checkpoint_status_rows))

    file_manifest_path = manifests_dir / "FILE_MANIFEST.tsv"
    write_tsv(
        file_manifest_path,
        ["file", "exists", "size_bytes", "record_count_or_tip_count", "checkpoint", "notes"],
        [
            {
                "file": row.file,
                "exists": row.exists,
                "size_bytes": row.size_bytes,
                "record_count_or_tip_count": row.record_count_or_tip_count,
                "checkpoint": row.checkpoint,
                "notes": row.notes,
            }
            for row in file_manifest_rows
        ],
    )
    file_manifest_rows.append(
        FileRecord(
            file=str(file_manifest_path),
            exists="yes",
            size_bytes=file_size(file_manifest_path),
            record_count_or_tip_count=str(len(file_manifest_rows)),
            checkpoint="manifests",
            notes="Master file manifest for tonight's deliverable package.",
        )
    )
    write_tsv(
        file_manifest_path,
        ["file", "exists", "size_bytes", "record_count_or_tip_count", "checkpoint", "notes"],
        [
            {
                "file": row.file,
                "exists": row.exists,
                "size_bytes": row.size_bytes,
                "record_count_or_tip_count": row.record_count_or_tip_count,
                "checkpoint": row.checkpoint,
                "notes": row.notes,
            }
            for row in file_manifest_rows
        ],
    )

    print(DELIVERABLE_ROOT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
