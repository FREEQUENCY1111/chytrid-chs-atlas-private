#!/usr/bin/env python3
"""
Build a local custom PF01644/CS1 HMM from archived positive reference seeds.
"""

from __future__ import annotations

import argparse
import json
import subprocess
from pathlib import Path
from typing import Any, Dict, List, Tuple

from chs_atlas import (
    AtlasBuilder,
    command_version,
    discover_command_path,
    discover_mafft_path,
    mafft_runtime_env,
)


def load_reference_sequences(reference_fasta: Path) -> Dict[str, Dict[str, str]]:
    sequences: Dict[str, Dict[str, str]] = {}
    header = None
    chunks: List[str] = []
    with open(reference_fasta, "r", encoding="utf-8", errors="ignore") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    accession = header.split()[0].split("__")[-1]
                    sequences[accession] = {
                        "header": header,
                        "sequence": "".join(chunks).upper(),
                    }
                header = line[1:].strip()
                chunks = []
            else:
                chunks.append(line)
    if header is not None:
        accession = header.split()[0].split("__")[-1]
        sequences[accession] = {
            "header": header,
            "sequence": "".join(chunks).upper(),
        }
    return sequences


def best_pf01644_hits(rpsblast_results: Path, reference_sequences: Dict[str, Dict[str, str]]) -> Dict[str, Dict[str, Any]]:
    best: Dict[str, Dict[str, Any]] = {}
    with open(rpsblast_results, "r", encoding="utf-8", errors="ignore") as handle:
        for raw_line in handle:
            if "\tpfam01644," not in raw_line:
                continue
            parts = raw_line.rstrip("\n").split("\t")
            if len(parts) < 13:
                continue
            accession = parts[0]
            if accession not in reference_sequences:
                continue
            record = {
                "accession": accession,
                "source_header": reference_sequences[accession]["header"],
                "pident": float(parts[2]),
                "aln_len": int(parts[3]),
                "start": int(parts[6]),
                "end": int(parts[7]),
                "evalue": float(parts[10]),
                "bits": float(parts[11]),
            }
            rank = (record["evalue"], -record["bits"], record["start"], record["end"])
            existing = best.get(accession)
            if existing is None or rank < existing["rank"]:
                best[accession] = {"rank": rank, **record}
    return best


def write_seed_files(
    hits: Dict[str, Dict[str, Any]],
    reference_sequences: Dict[str, Dict[str, str]],
    seed_fasta: Path,
    seed_metadata: Path,
) -> None:
    with open(seed_fasta, "w", encoding="utf-8") as fasta_handle, open(seed_metadata, "w", encoding="utf-8") as meta_handle:
        meta_handle.write(
            "accession\tsource_header\tstart\tend\tbits\tevalue\tpident\taln_len\textracted_len\n"
        )
        for accession in sorted(hits):
            hit = hits[accession]
            sequence = reference_sequences[accession]["sequence"][hit["start"] - 1 : hit["end"]]
            meta_handle.write(
                f"{accession}\t{hit['source_header']}\t{hit['start']}\t{hit['end']}\t{hit['bits']}\t"
                f"{hit['evalue']}\t{hit['pident']}\t{hit['aln_len']}\t{len(sequence)}\n"
            )
            fasta_handle.write(
                f">{accession}|{hit['start']}-{hit['end']}|bits={hit['bits']}|evalue={hit['evalue']}\n"
            )
            for idx in range(0, len(sequence), 60):
                fasta_handle.write(sequence[idx : idx + 60] + "\n")


def parse_domtbl(domtbl_path: Path) -> Dict[str, Dict[str, Any]]:
    hit_map: Dict[str, Dict[str, Any]] = {}
    with open(domtbl_path, "r", encoding="utf-8", errors="ignore") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split()
            if len(fields) < 22:
                continue
            target_name = fields[0]
            full_evalue = float(fields[6])
            full_score = float(fields[7])
            start = int(fields[19])
            end = int(fields[20])
            previous = hit_map.get(target_name)
            if previous is None or full_evalue < previous["evalue"] or full_score > previous["score"]:
                hit_map[target_name] = {
                    "evalue": full_evalue,
                    "score": full_score,
                    "start": start,
                    "end": end,
                }
    return hit_map


def build_model(args: argparse.Namespace) -> int:
    reference_sequences = load_reference_sequences(args.reference_fasta)
    hits = best_pf01644_hits(args.rpsblast_results, reference_sequences)
    if not hits:
        raise SystemExit("No archived PF01644 hits were found for the reference set.")

    args.out_hmm.parent.mkdir(parents=True, exist_ok=True)
    for path in [args.seed_fasta, args.seed_metadata, args.aligned_fasta, args.validation_summary, args.build_manifest]:
        path.parent.mkdir(parents=True, exist_ok=True)

    write_seed_files(hits, reference_sequences, args.seed_fasta, args.seed_metadata)

    mafft_path = discover_mafft_path()
    hmmbuild_path = discover_command_path("hmmbuild")
    hmmsearch_path = discover_command_path("hmmsearch")
    if not mafft_path or not hmmbuild_path or not hmmsearch_path:
        raise SystemExit("MAFFT, hmmbuild, and hmmsearch are all required to build and validate the custom CS1 model.")

    alignment = subprocess.run(
        [mafft_path, "--auto", str(args.seed_fasta)],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        env=mafft_runtime_env(mafft_path),
        check=True,
    )
    with open(args.aligned_fasta, "w", encoding="utf-8") as handle:
        handle.write(alignment.stdout)

    subprocess.run(
        [hmmbuild_path, str(args.out_hmm), str(args.aligned_fasta)],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        check=True,
    )

    validation_rows: List[Dict[str, Any]] = []
    validation_details: Dict[str, Any] = {}
    for label, fasta_path in {
        "div1_ref": args.reference_fasta,
        "div2_ref": args.div2_reference_fasta,
        "div3_ref": args.div3_reference_fasta,
    }.items():
        domtbl_path = args.validation_summary.parent / f"{label}.domtbl"
        subprocess.run(
            [hmmsearch_path, "--domtblout", str(domtbl_path), "--noali", "-E", str(args.evalue), str(args.out_hmm), str(fasta_path)],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            check=True,
        )
        hit_map = parse_domtbl(domtbl_path)
        validation_rows.append(
            {
                "panel": label,
                "total_sequences": sum(1 for line in open(fasta_path, "r", encoding="utf-8", errors="ignore") if line.startswith(">")),
                "unique_targets_hit": len(hit_map),
                "min_evalue": min((hit["evalue"] for hit in hit_map.values()), default=None),
                "max_score": max((hit["score"] for hit in hit_map.values()), default=None),
            }
        )
        validation_details[label] = hit_map

    AtlasBuilder._write_tsv(args.validation_summary, validation_rows)
    with open(args.build_manifest, "w", encoding="utf-8") as handle:
        json.dump(
            {
                "model_source": "LOCAL_CUSTOM",
                "domain_name": "CS1",
                "pfam_accession_expected": "PF01644",
                "output_hmm": str(args.out_hmm),
                "seed_fasta": str(args.seed_fasta),
                "seed_metadata": str(args.seed_metadata),
                "aligned_fasta": str(args.aligned_fasta),
                "validation_summary": str(args.validation_summary),
                "reference_fasta": str(args.reference_fasta),
                "rpsblast_results": str(args.rpsblast_results),
                "seed_count": len(hits),
                "threshold_mode": f"evalue<={args.evalue:g}",
                "tool_versions": {
                    "mafft": {"path": mafft_path, "version": command_version([mafft_path, "--version"], env=mafft_runtime_env(mafft_path), ok_returncodes=(0, 1))},
                    "hmmbuild": {"path": hmmbuild_path, "version": command_version([hmmbuild_path, "-h"])},
                    "hmmsearch": {"path": hmmsearch_path, "version": command_version([hmmsearch_path, "-h"])},
                },
                "validation_details": validation_details,
            },
            handle,
            indent=2,
            sort_keys=True,
        )
    print(args.out_hmm)
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Build a local custom PF01644/CS1 HMM from archived positive references")
    root = Path(__file__).resolve().parent
    parser.add_argument(
        "--reference-fasta",
        type=Path,
        default=root / "chs_classifier" / "reference" / "div1_ref_sequences.fasta",
        help="Division 1 reference FASTA used as the positive seed source",
    )
    parser.add_argument(
        "--div2-reference-fasta",
        type=Path,
        default=root / "chs_classifier" / "reference" / "div2_ref_sequences.fasta",
        help="Division 2 reference FASTA for conservative validation",
    )
    parser.add_argument(
        "--div3-reference-fasta",
        type=Path,
        default=root / "chs_classifier" / "reference" / "div3_ref_sequences.fasta",
        help="Division 3 reference FASTA for conservative validation",
    )
    parser.add_argument(
        "--rpsblast-results",
        type=Path,
        default=root / "output" / "rpsblast_results.txt",
        help="Archived RPS-BLAST results containing pfam01644 hit coordinates",
    )
    parser.add_argument("--out-hmm", type=Path, default=root / "pfam_hmms" / "pfam01644.hmm")
    parser.add_argument("--seed-fasta", type=Path, default=root / "pfam_hmms" / "pfam01644_seed_domains.fasta")
    parser.add_argument("--seed-metadata", type=Path, default=root / "pfam_hmms" / "pfam01644_seed_metadata.tsv")
    parser.add_argument("--aligned-fasta", type=Path, default=root / "pfam_hmms" / "pfam01644_seed_aligned.fasta")
    parser.add_argument("--validation-summary", type=Path, default=root / "pfam_hmms" / "pfam01644_validation_summary.tsv")
    parser.add_argument("--build-manifest", type=Path, default=root / "pfam_hmms" / "pfam01644_build_manifest.json")
    parser.add_argument("--evalue", type=float, default=1e-5, help="Validation hmmsearch E-value threshold")
    return parser


def main() -> int:
    parser = build_parser()
    args = parser.parse_args()
    return build_model(args)


if __name__ == "__main__":
    raise SystemExit(main())
