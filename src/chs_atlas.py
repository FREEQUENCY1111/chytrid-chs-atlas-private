#!/usr/bin/env python3
"""
CHS Atlas CLI

Conservative local atlas builder and query tool for chytrid CHS candidates.
"""

from __future__ import annotations

import argparse
import csv
import difflib
import json
import os
import re
import shutil
import sqlite3
import subprocess
import sys
import tempfile
import uuid
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

ATLAS_VERSION = "0.5.0"
DOMAIN_PRESENT = "PRESENT"
DOMAIN_ABSENT = "ABSENT"
DOMAIN_NOT_ASSAYED = "NOT_ASSAYED"

MODEL_SOURCE_OFFICIAL_PFAM = "OFFICIAL_PFAM"
MODEL_SOURCE_LOCAL_CUSTOM = "LOCAL_CUSTOM"
MODEL_SOURCE_LOCAL_CHYTRID = "LOCAL_CHYTRID_PROFILE"
MODEL_SOURCE_MISSING = "MISSING"
MODEL_SOURCE_NOT_ASSAYED = "NOT_ASSAYED"

MOTIF_PATTERNS = {
    "QXXEY": re.compile(r"Q..EY"),
    "EDRXL": re.compile(r"EDR.L"),
    "QXRRW": re.compile(r"Q.RRW"),
}

MOTOR_SIGNATURE_PATTERNS = {
    "p_loop": re.compile(r"G....GK[ST]"),
    "switch_i": re.compile(r"[NST]..SSR"),
    "switch_ii": re.compile(r"D..G.E"),
}

DOMAIN_SPECS = {
    "CS1N": {
        "pfam_id": "PF08407",
        "canonical": "pfam08407.hmm",
        "aliases": ["PF08407.hmm", "cs1n_chytrid.hmm", "cs1n_pfam.hmm", "cs1n_basic.hmm"],
    },
    "CS1": {
        "pfam_id": "PF01644",
        "canonical": "pfam01644.hmm",
        "aliases": ["PF01644.hmm", "cs1_chytrid.hmm"],
    },
    "CS2": {
        "pfam_id": "PF03142",
        "canonical": "pfam03142.hmm",
        "aliases": ["PF03142.hmm", "cs2_chytrid.hmm"],
    },
    "Cyt-b5": {
        "pfam_id": "PF00173",
        "canonical": "pfam00173.hmm",
        "aliases": ["PF00173.hmm", "PF00173_custom.hmm", "PF00173_cytb5.hmm", "cytb5_chytrid.hmm"],
    },
    "MMD": {
        "pfam_id": "PF00063",
        "canonical": "pfam00063.hmm",
        "aliases": ["PF00063.hmm", "mmd_chytrid.hmm"],
    },
    "DEK": {
        "pfam_id": "PF08766",
        "canonical": "pfam08766.hmm",
        "aliases": ["PF08766.hmm", "PF08766_dek.hmm", "dek_chytrid.hmm"],
    },
}

SPECIALISED_FILTERS = {
    "motor_linked": "p.motor_linked_candidate = 1",
    "myosin": "p.mmd_positive = 1",
    "cytb5_positive": "p.cytb5_positive = 1",
    "dek_positive": "p.dek_positive = 1",
    "cs2_core_positive": "p.cs2_core_positive = 1",
    "likely_class_iv": "p.likely_class_iv = 1",
    "likely_class_v_vii": "p.likely_class_v_vii = 1",
    "unresolved_but_specialized": "p.unresolved_but_specialized = 1",
}

SPECIAL_ANY_FILTER = """
(
    p.motor_linked_candidate = 1
    OR p.mmd_positive = 1
    OR p.cytb5_positive = 1
    OR p.dek_positive = 1
    OR p.unresolved_but_specialized = 1
)
"""

CLASS_TO_DIVISION = {
    "I/II/III": "1",
    "IV": "2",
    "V/VII": "2",
    "V/VII-like": "2",
    "VI": "3",
}

PARTITION_TO_CLASS = {
    "i_ii_iii_cs2": "I/II/III",
    "iv_cs2": "IV",
    "v_vii_cs2": "V/VII",
    "v_vii_like_cs2": "V/VII-like",
    "vi_cs2": "VI",
    "unclassified_cs2": "Unclassified",
}

DIVISION_TO_PARTITIONS = {
    "1": ["i_ii_iii_cs2"],
    "2": ["iv_cs2", "v_vii_cs2", "v_vii_like_cs2"],
    "3": ["vi_cs2"],
}

PARTITION_ORDER = [
    "i_ii_iii_cs2",
    "iv_cs2",
    "v_vii_cs2",
    "v_vii_like_cs2",
    "vi_cs2",
    "unclassified_cs2",
]

FIELD_ALIASES = {
    "species": ("species", "species"),
    "chs_class": ("chs_class", "chs_class"),
    "division": ("division", "division"),
    "domain_architecture": ("domain_architecture", "domain_architecture"),
    "class_call_confidence": ("class_call_confidence", "class_call_confidence"),
    "class_call_note": ("class_call_note", "class_call_note"),
    "target_interest_score": ("target_interest_score", "target_interest_score"),
    "evidence_summary": ("evidence_summary", "evidence_summary"),
    "sequence_id": ("sequence_id", "sequence_id"),
    "accession": ("accession", "accession"),
    "input_source": ("input_source", "input_source"),
    "seq_length": ("seq_length", "seq_length"),
    "motor_linked_candidate": ("motor_linked_candidate", "motor_linked_candidate"),
    "motor_domain_functional_signature": ("motor_domain_functional_signature", "motor_domain_functional_signature"),
    "mmd_status": ("mmd_status", "mmd_status"),
    "mmd_state": ("mmd_status", "mmd_status"),
    "dek_status": ("dek_status", "dek_status"),
    "dek_state": ("dek_status", "dek_status"),
    "cytb5_status": ("cytb5_status", "cytb5_status"),
    "cytb5_state": ("cytb5_status", "cytb5_status"),
    "cs2_status": ("cs2_status", "cs2_status"),
    "cs2_state": ("cs2_status", "cs2_status"),
    "cs1_status": ("cs1_status", "cs1_status"),
    "cs1_state": ("cs1_status", "cs1_status"),
    "cs1n_status": ("cs1n_status", "cs1n_status"),
    "cs1n_state": ("cs1n_status", "cs1n_status"),
}

DEFAULT_QUERY_FIELDS = [
    "species",
    "chs_class",
    "division",
    "domain_architecture",
    "class_call_confidence",
    "target_interest_score",
    "motor_linked_candidate",
    "mmd_status",
    "dek_status",
    "cytb5_status",
    "cs2_status",
    "sequence_id",
    "accession",
]

SPECIAL_DEFAULT_FIELDS = [
    "species",
    "chs_class",
    "division",
    "domain_architecture",
    "motor_linked_candidate",
    "motor_domain_functional_signature",
    "mmd_status",
    "dek_status",
    "cytb5_status",
    "class_call_confidence",
    "target_interest_score",
    "sequence_id",
]

FILTER_COLUMN_ALIASES = {
    "mmd_detected": "mmd_positive",
    "mmd_positive": "mmd_positive",
    "dek_detected": "dek_positive",
    "dek_positive": "dek_positive",
    "cytb5_detected": "cytb5_positive",
    "cytb5_positive": "cytb5_positive",
    "motor_linked": "motor_linked_candidate",
    "motor_linked_candidate": "motor_linked_candidate",
    "likely_class_iv": "likely_class_iv",
    "likely_class_v_vii": "likely_class_v_vii",
    "unresolved_but_specialized": "unresolved_but_specialized",
}

HYDROPHOBIC = set("AILMFWVYCG")


@dataclass
class DomainEvidence:
    domain_name: str
    pfam_id: str
    state: str
    score: Optional[float] = None
    evalue: Optional[float] = None
    start: Optional[int] = None
    end: Optional[int] = None
    backend: str = "disabled"
    threshold_mode: str = "not_assayed"
    asset_path: Optional[str] = None
    model_filename: Optional[str] = None
    model_source: str = MODEL_SOURCE_NOT_ASSAYED
    model_accession: Optional[str] = None
    model_is_official_pfam: bool = False
    note: Optional[str] = None


@dataclass
class MotifEvidence:
    motif_name: str
    present: bool
    coordinate: Optional[int]


@dataclass
class ClassCallMetadata:
    confidence: str
    basis: str
    note: str


@dataclass
class TargetInterest:
    score: int
    basis: str
    truncation_warning: bool


@dataclass
class RunMetadata:
    run_id: str
    created_at: str
    pipeline_version: str
    input_source: str
    build_mode: str
    hmm_mode: str
    threshold_mode: str
    pfam_version: Optional[str]
    git_commit: Optional[str]
    tool_versions: Dict[str, Any]
    asset_manifest: Dict[str, Any]


@dataclass
class FastaRecord:
    id: str
    description: str
    seq: str


def repo_root() -> Path:
    return Path(__file__).resolve().parent


def parse_species(description: str, taxon_override: Optional[str] = None) -> str:
    if taxon_override:
        return taxon_override
    match = re.search(r"\[(.*?)\]", description)
    if match:
        return match.group(1)
    return "Unknown"


def flatten_domain_prefix(domain: str) -> str:
    return domain.replace("-", "_")


def safe_label(text: str) -> str:
    sanitized = re.sub(r"[^A-Za-z0-9]+", "_", text.strip())
    sanitized = sanitized.strip("_")
    return sanitized or "unlabeled"


def canonical_domain_order(evidence: Dict[str, DomainEvidence]) -> List[str]:
    present = [item for item in evidence.values() if item.state == DOMAIN_PRESENT]
    if any(item.start is not None for item in present):
        present.sort(key=lambda item: (item.start is None, item.start or 10**9, item.end or 10**9, item.domain_name))
        return [item.domain_name for item in present]
    fallback = ["CS1N", "CS1", "CS2", "Cyt-b5", "DEK", "MMD"]
    return [name for name in fallback if evidence[name].state == DOMAIN_PRESENT]


def build_domain_architecture(evidence: Dict[str, DomainEvidence]) -> str:
    ordered = canonical_domain_order(evidence)
    if not ordered:
        return "UNRESOLVED"
    return " + ".join(ordered)


def scan_motifs(sequence: str) -> Dict[str, MotifEvidence]:
    sequence = sequence.upper()
    hits: Dict[str, MotifEvidence] = {}
    for motif_name, pattern in MOTIF_PATTERNS.items():
        match = pattern.search(sequence)
        hits[motif_name] = MotifEvidence(
            motif_name=motif_name,
            present=match is not None,
            coordinate=(match.start() + 1) if match else None,
        )
    return hits


def estimate_tm_count(sequence: str, min_window: int = 19, min_hydrophobic: int = 15) -> Tuple[int, str]:
    sequence = sequence.upper()
    raw_segments: List[Tuple[int, int]] = []
    in_segment = False
    seg_start = 0
    for idx in range(0, max(0, len(sequence) - min_window + 1)):
        window = sequence[idx : idx + min_window]
        hydrophobic_count = sum(1 for aa in window if aa in HYDROPHOBIC)
        if hydrophobic_count >= min_hydrophobic:
            if not in_segment:
                in_segment = True
                seg_start = idx + 1
        elif in_segment:
            raw_segments.append((seg_start, idx + min_window - 1))
            in_segment = False
    if in_segment:
        raw_segments.append((seg_start, len(sequence)))

    merged: List[Tuple[int, int]] = []
    for start, end in raw_segments:
        if not merged or start > merged[-1][1] + 5:
            merged.append((start, end))
        else:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
    return len(merged), "hydrophobic_window_v1"


def git_commit_hash(root: Path) -> Optional[str]:
    try:
        result = subprocess.run(
            ["git", "-C", str(root), "rev-parse", "HEAD"],
            capture_output=True,
            text=True,
            check=True,
        )
        return result.stdout.strip() or None
    except Exception:
        return None


def command_version(command: Sequence[str], env: Optional[Dict[str, str]] = None, ok_returncodes: Sequence[int] = (0,)) -> Optional[str]:
    try:
        result = subprocess.run(command, capture_output=True, text=True, timeout=15, env=env)
        if result.returncode not in ok_returncodes:
            return None
        text = (result.stdout or result.stderr).strip().splitlines()
        return text[0] if text else None
    except Exception:
        return None


def discover_command_path(command_name: str, extra_candidates: Optional[Sequence[Path]] = None) -> Optional[str]:
    env_var = os.environ.get(f"{command_name.upper()}_BIN")
    candidates: List[Path] = []
    if env_var:
        candidates.append(Path(env_var).expanduser())

    if command_name.startswith("hmm"):
        hmmer_bin_dir = os.environ.get("HMMER_BIN_DIR")
        if hmmer_bin_dir:
            candidates.append(Path(hmmer_bin_dir).expanduser() / command_name)
        candidates.append(repo_root() / "hmmer_bin" / command_name)
        conda_pkg_root = Path("/opt/anaconda3/pkgs")
        if conda_pkg_root.exists():
            candidates.extend(sorted(conda_pkg_root.glob(f"hmmer-*/bin/{command_name}")))

    which_path = shutil.which(command_name)
    if which_path:
        candidates.append(Path(which_path))

    if extra_candidates:
        candidates.extend(extra_candidates)

    seen: set[str] = set()
    for candidate in candidates:
        candidate_str = str(candidate)
        if candidate_str in seen:
            continue
        seen.add(candidate_str)
        if not candidate.exists() or not os.access(candidate, os.X_OK):
            continue
        if command_version([str(candidate), "-h"]):
            return str(candidate)
    return None


def discover_mafft_path() -> Optional[str]:
    env_var = os.environ.get("MAFFT_BIN")
    candidates: List[Path] = []
    if env_var:
        candidates.append(Path(env_var).expanduser())
    candidates.append(repo_root() / "mafft_bin" / "mafft")
    candidates.append(Path("/opt/anaconda3/bin/mafft"))
    conda_pkg_root = Path("/opt/anaconda3/pkgs")
    if conda_pkg_root.exists():
        candidates.extend(sorted(conda_pkg_root.glob("mafft-*/bin/mafft"), reverse=True))
    which_path = shutil.which("mafft")
    if which_path:
        candidates.append(Path(which_path))

    seen: set[str] = set()
    for candidate in candidates:
        candidate_str = str(candidate)
        if candidate_str in seen:
            continue
        seen.add(candidate_str)
        if not candidate.exists() or not os.access(candidate, os.X_OK):
            continue
        if command_version([str(candidate), "--version"], env=mafft_runtime_env(candidate), ok_returncodes=(0, 1)):
            return str(candidate)
    return None


def mafft_runtime_env(mafft_path: str | Path) -> Dict[str, str]:
    env = dict(os.environ)
    resolved = Path(mafft_path).expanduser().resolve()
    package_libexec = resolved.parent.parent / "libexec" / "mafft"
    if package_libexec.exists():
        env["MAFFT_BINARIES"] = str(package_libexec)
    return env


def discover_fasttree_path() -> Optional[str]:
    env_var = os.environ.get("FASTTREE_BIN")
    candidates: List[Path] = []
    if env_var:
        candidates.append(Path(env_var).expanduser())
    candidates.extend(
        [
            repo_root() / "fasttree_bin" / "FastTree",
            repo_root() / "fasttree_bin" / "fasttree",
            Path("/opt/anaconda3/bin/FastTree"),
            Path("/opt/anaconda3/bin/fasttree"),
        ]
    )
    conda_pkg_root = Path("/opt/anaconda3/pkgs")
    if conda_pkg_root.exists():
        candidates.extend(sorted(conda_pkg_root.glob("fasttree-*/bin/FastTree"), reverse=True))
        candidates.extend(sorted(conda_pkg_root.glob("fasttree-*/bin/fasttree"), reverse=True))
    for name in ["FastTree", "fasttree"]:
        which_path = shutil.which(name)
        if which_path:
            candidates.append(Path(which_path))

    seen: set[str] = set()
    for candidate in candidates:
        candidate_str = str(candidate)
        if candidate_str in seen:
            continue
        seen.add(candidate_str)
        if not candidate.exists() or not os.access(candidate, os.X_OK):
            continue
        if command_version([str(candidate)], ok_returncodes=(0, 1)):
            return str(candidate)
    return None


def parse_hmm_header(hmm_path: Path) -> Dict[str, Any]:
    header = {
        "name": None,
        "accession": None,
        "ga_threshold": None,
    }
    try:
        with open(hmm_path, "r", encoding="utf-8", errors="ignore") as handle:
            for line in handle:
                if line.startswith("NAME"):
                    header["name"] = line.split(maxsplit=1)[1].strip()
                elif line.startswith("ACC"):
                    header["accession"] = line.split(maxsplit=1)[1].strip()
                if line.startswith("GA"):
                    parts = line.split()
                    values: List[float] = []
                    for token in parts[1:]:
                        cleaned = token.rstrip(";")
                        try:
                            values.append(float(cleaned))
                        except ValueError:
                            continue
                    if values:
                        header["ga_threshold"] = values[0]
                if line.startswith("HMM "):
                    break
    except OSError:
        return header
    return header


def model_source_from_asset(asset_path: Optional[Path], expected_accession: str) -> Tuple[str, Optional[str], bool, Optional[str]]:
    if asset_path is None:
        return MODEL_SOURCE_MISSING, None, False, None
    resolved = asset_path.resolve()
    header = parse_hmm_header(resolved)
    accession = header["accession"]
    if accession:
        normalized_accession = accession.split(".")[0]
        if normalized_accession == expected_accession:
            return MODEL_SOURCE_OFFICIAL_PFAM, accession, True, header["name"]
    lowered = resolved.name.lower()
    if "chytrid" in lowered:
        return MODEL_SOURCE_LOCAL_CHYTRID, accession, False, header["name"]
    return MODEL_SOURCE_LOCAL_CUSTOM, accession, False, header["name"]


def collect_tool_versions() -> Dict[str, Any]:
    hmmsearch_path = discover_command_path("hmmsearch")
    hmmscan_path = discover_command_path("hmmscan")
    hmmfetch_path = discover_command_path("hmmfetch")
    hmmbuild_path = discover_command_path("hmmbuild")
    mafft_path = discover_mafft_path()
    fasttree_path = discover_fasttree_path()
    datasets_path = discover_command_path("datasets")
    dataformat_path = discover_command_path("dataformat")
    versions: Dict[str, Any] = {
        "python": {
            "path": sys.executable,
            "version": sys.version.split()[0],
        },
        "hmmsearch": {
            "path": hmmsearch_path,
            "version": command_version([hmmsearch_path, "-h"]) if hmmsearch_path else None,
        },
        "hmmscan": {
            "path": hmmscan_path,
            "version": command_version([hmmscan_path, "-h"]) if hmmscan_path else None,
        },
        "hmmfetch": {
            "path": hmmfetch_path,
            "version": command_version([hmmfetch_path, "-h"]) if hmmfetch_path else None,
        },
        "hmmbuild": {
            "path": hmmbuild_path,
            "version": command_version([hmmbuild_path, "-h"]) if hmmbuild_path else None,
        },
        "mafft": {
            "path": mafft_path,
            "version": command_version([mafft_path, "--version"], env=mafft_runtime_env(mafft_path), ok_returncodes=(0, 1))
            if mafft_path
            else None,
        },
        "FastTree": {
            "path": fasttree_path,
            "version": command_version([fasttree_path], ok_returncodes=(0, 1)) if fasttree_path else None,
        },
        "datasets": {
            "path": datasets_path,
            "version": command_version([datasets_path, "version"]) if datasets_path else None,
        },
        "dataformat": {
            "path": dataformat_path,
            "version": command_version([dataformat_path, "version"]) if dataformat_path else None,
        },
    }
    try:
        import pyhmmer  # type: ignore

        versions["pyhmmer"] = {
            "path": "python_module",
            "version": getattr(pyhmmer, "__version__", "unknown"),
        }
    except Exception:
        versions["pyhmmer"] = {
            "path": None,
            "version": None,
        }
    return versions


def coerce_bool(text: str) -> bool:
    return text.strip().lower() in {"1", "true", "yes", "y"}


def serialize_value(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, bool):
        return "1" if value else "0"
    return str(value)


def base_accession(sequence_id: str) -> str:
    return sequence_id.split(".", 1)[0]


def class_to_division(chs_class: str) -> str:
    return CLASS_TO_DIVISION.get(chs_class, "")


def canonical_partition_name(label: str) -> str:
    normalized = safe_label(label).lower()
    if normalized in PARTITION_TO_CLASS:
        return normalized
    if normalized.endswith("_cs2") and normalized in PARTITION_TO_CLASS:
        return normalized
    if normalized in {"i_ii_iii", "iv", "v_vii", "v_vii_like", "vi", "unclassified"}:
        return f"{normalized}_cs2"
    raise SystemExit(f"Unknown partition label: {label}")


def parse_output_fields(requested_fields: Optional[str], default_fields: Sequence[str]) -> List[Tuple[str, str]]:
    field_names = [item.strip() for item in requested_fields.split(",")] if requested_fields else list(default_fields)
    resolved: List[Tuple[str, str]] = []
    for field_name in field_names:
        if not field_name:
            continue
        alias = field_name.strip().lower()
        if alias not in FIELD_ALIASES:
            raise SystemExit(f"Unknown field: {field_name}")
        resolved.append(FIELD_ALIASES[alias])
    if not resolved:
        raise SystemExit("No output fields were selected.")
    return resolved


def parse_fasta_records(fasta_path: Path) -> List[FastaRecord]:
    records: List[FastaRecord] = []
    header: Optional[str] = None
    sequence_chunks: List[str] = []
    with open(fasta_path, "r", encoding="utf-8", errors="ignore") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    sequence = "".join(sequence_chunks).replace(" ", "").upper()
                    if sequence:
                        record_id = header.split()[0]
                        records.append(FastaRecord(id=record_id, description=header, seq=sequence))
                header = line[1:].strip()
                sequence_chunks = []
            else:
                sequence_chunks.append(line)
    if header is not None:
        sequence = "".join(sequence_chunks).replace(" ", "").upper()
        if sequence:
            record_id = header.split()[0]
            records.append(FastaRecord(id=record_id, description=header, seq=sequence))
    return records


def write_fasta_records(records: Sequence[FastaRecord], fasta_path: Path) -> None:
    with open(fasta_path, "w", encoding="utf-8") as handle:
        for record in records:
            handle.write(f">{record.description}\n")
            sequence = record.seq.upper()
            for idx in range(0, len(sequence), 60):
                handle.write(sequence[idx : idx + 60] + "\n")


class PfamAssetManager:
    def __init__(self, hmm_dir: Optional[Path]):
        root = repo_root()
        self.search_dirs = []
        if hmm_dir:
            self.search_dirs.append(hmm_dir)
        self.search_dirs.extend(
            [
                root / "pfam_hmms",
                root,
                root / "chs_classifier" / "reference",
            ]
        )

    def discover(self) -> Dict[str, Dict[str, Any]]:
        manifest: Dict[str, Dict[str, Any]] = {}
        for domain_name, spec in DOMAIN_SPECS.items():
            candidates = [spec["canonical"], *spec["aliases"]]
            found_path: Optional[Path] = None
            found_alias: Optional[str] = None
            for directory in self.search_dirs:
                for candidate in candidates:
                    path = directory / candidate
                    if path.exists() and path.stat().st_size > 0:
                        found_path = path
                        found_alias = candidate
                        break
                if found_path:
                    break
            resolved_path = found_path.resolve() if found_path else None
            header = parse_hmm_header(resolved_path) if resolved_path else {"name": None, "accession": None, "ga_threshold": None}
            model_source, model_accession, model_is_official_pfam, model_name = model_source_from_asset(
                resolved_path,
                spec["pfam_id"],
            )
            manifest[domain_name] = {
                "domain_name": domain_name,
                "pfam_id": spec["pfam_id"],
                "canonical_filename": spec["canonical"],
                "asset_path": str(found_path) if found_path else None,
                "resolved_asset_path": str(resolved_path) if resolved_path else None,
                "resolved_filename": found_alias,
                "model_filename": resolved_path.name if resolved_path else None,
                "model_name": model_name,
                "model_accession": model_accession,
                "model_source": model_source,
                "model_is_official_pfam": model_is_official_pfam,
                "ga_threshold": header["ga_threshold"],
            }
        return manifest


def call_level_model_source(asset: Dict[str, Any], assay_performed: bool) -> str:
    if not asset["asset_path"]:
        return MODEL_SOURCE_MISSING
    if not assay_performed:
        return MODEL_SOURCE_NOT_ASSAYED
    return asset["model_source"]


class DomainSearcher:
    def __init__(self, asset_manifest: Dict[str, Dict[str, Any]], threshold_evalue: float = 1e-5):
        self.asset_manifest = asset_manifest
        self.threshold_evalue = threshold_evalue
        self.hmmsearch = discover_command_path("hmmsearch")
        self.hmmscan = discover_command_path("hmmscan")
        self.hmmfetch = discover_command_path("hmmfetch")
        self.hmm_mode = "disabled"
        self.pyhmmer_module = None
        if self.hmmsearch:
            self.hmm_mode = "cli_hmmer"
        else:
            try:
                import pyhmmer  # type: ignore

                self.pyhmmer_module = pyhmmer
                self.hmm_mode = "pyhmmer"
            except Exception:
                self.hmm_mode = "disabled"

    def search(self, records: List[FastaRecord]) -> Dict[str, Dict[str, DomainEvidence]]:
        if self.hmm_mode == "cli_hmmer":
            return self._search_with_cli_hmmer(records)
        if self.hmm_mode == "pyhmmer":
            return self._search_with_pyhmmer(records)
        return self._search_disabled(records)

    def _search_disabled(self, records: List[FastaRecord]) -> Dict[str, Dict[str, DomainEvidence]]:
        results: Dict[str, Dict[str, DomainEvidence]] = {}
        for record in records:
            per_domain: Dict[str, DomainEvidence] = {}
            for domain_name, spec in DOMAIN_SPECS.items():
                asset = self.asset_manifest[domain_name]
                note = "asset_missing"
                if asset["asset_path"]:
                    note = "search_tool_unavailable"
                per_domain[domain_name] = DomainEvidence(
                    domain_name=domain_name,
                    pfam_id=spec["pfam_id"],
                    state=DOMAIN_NOT_ASSAYED,
                    backend="disabled",
                    threshold_mode="not_assayed",
                    asset_path=asset["asset_path"],
                    model_filename=asset["model_filename"],
                    model_source=call_level_model_source(asset, assay_performed=False),
                    model_accession=asset["model_accession"],
                    model_is_official_pfam=bool(asset["model_is_official_pfam"]),
                    note=note,
                )
            results[record.id] = per_domain
        return results

    def _search_with_cli_hmmer(self, records: List[FastaRecord]) -> Dict[str, Dict[str, DomainEvidence]]:
        results = self._search_disabled(records)
        with tempfile.TemporaryDirectory(prefix="chs_atlas_hmmer_") as tempdir:
            fasta_path = Path(tempdir) / "proteins.faa"
            write_fasta_records(records, fasta_path)

            for domain_name, spec in DOMAIN_SPECS.items():
                asset = self.asset_manifest[domain_name]
                asset_path = asset["asset_path"]
                if not asset_path:
                    continue

                domtbl_path = Path(tempdir) / f"{flatten_domain_prefix(domain_name).lower()}.domtbl"
                cmd = [self.hmmsearch, "--domtblout", str(domtbl_path), "--noali"]
                threshold_mode = f"evalue<={self.threshold_evalue:g}"
                if asset["ga_threshold"] is not None:
                    cmd.append("--cut_ga")
                    threshold_mode = "cut_ga"
                else:
                    cmd.extend(["-E", str(self.threshold_evalue)])
                cmd.extend([str(asset_path), str(fasta_path)])

                try:
                    subprocess.run(cmd, capture_output=True, text=True, check=True)
                except subprocess.CalledProcessError as exc:
                    for record in records:
                        results[record.id][domain_name] = DomainEvidence(
                            domain_name=domain_name,
                            pfam_id=spec["pfam_id"],
                            state=DOMAIN_NOT_ASSAYED,
                            backend="cli_hmmer",
                            threshold_mode=threshold_mode,
                            asset_path=asset_path,
                            model_filename=asset["model_filename"],
                            model_source=call_level_model_source(asset, assay_performed=False),
                            model_accession=asset["model_accession"],
                            model_is_official_pfam=bool(asset["model_is_official_pfam"]),
                            note=f"hmmsearch_failed:{exc.returncode}",
                        )
                    continue

                hit_map = self._parse_domtbl(domtbl_path)
                for record in records:
                    hit = hit_map.get(record.id)
                    if hit:
                        results[record.id][domain_name] = DomainEvidence(
                            domain_name=domain_name,
                            pfam_id=spec["pfam_id"],
                            state=DOMAIN_PRESENT,
                            score=hit["score"],
                            evalue=hit["evalue"],
                            start=hit["start"],
                            end=hit["end"],
                            backend="cli_hmmer",
                            threshold_mode=threshold_mode,
                            asset_path=asset_path,
                            model_filename=asset["model_filename"],
                            model_source=call_level_model_source(asset, assay_performed=True),
                            model_accession=asset["model_accession"],
                            model_is_official_pfam=bool(asset["model_is_official_pfam"]),
                            note=(
                                f"resolved_filename={asset['resolved_filename']}; "
                                f"resolved_asset_path={asset['resolved_asset_path']}; "
                                f"hmmsearch={self.hmmsearch}"
                            ),
                        )
                    else:
                        results[record.id][domain_name] = DomainEvidence(
                            domain_name=domain_name,
                            pfam_id=spec["pfam_id"],
                            state=DOMAIN_ABSENT,
                            backend="cli_hmmer",
                            threshold_mode=threshold_mode,
                            asset_path=asset_path,
                            model_filename=asset["model_filename"],
                            model_source=call_level_model_source(asset, assay_performed=True),
                            model_accession=asset["model_accession"],
                            model_is_official_pfam=bool(asset["model_is_official_pfam"]),
                            note=(
                                f"resolved_filename={asset['resolved_filename']}; "
                                f"resolved_asset_path={asset['resolved_asset_path']}; "
                                f"hmmsearch={self.hmmsearch}"
                            ),
                        )
        return results

    def _search_with_pyhmmer(self, records: List[FastaRecord]) -> Dict[str, Dict[str, DomainEvidence]]:
        results = self._search_disabled(records)
        pyhmmer = self.pyhmmer_module
        if pyhmmer is None:
            return results
        alphabet = pyhmmer.easel.Alphabet.amino()
        digital_sequences = []
        for record in records:
            text_seq = pyhmmer.easel.TextSequence(name=record.id.encode(), sequence=str(record.seq).upper())
            digital_sequences.append(text_seq.digitize(alphabet))

        for domain_name, spec in DOMAIN_SPECS.items():
            asset = self.asset_manifest[domain_name]
            asset_path = asset["asset_path"]
            if not asset_path:
                continue
            threshold_mode = f"evalue<={self.threshold_evalue:g}"
            try:
                with pyhmmer.plan7.HMMFile(str(asset_path)) as hmm_file:
                    hmm = next(hmm_file)
                    search_kwargs: Dict[str, Any] = {"cpus": 1}
                    if asset["ga_threshold"] is not None:
                        search_kwargs["bit_cutoffs"] = "gathering"
                        threshold_mode = "cut_ga"
                    else:
                        search_kwargs["E"] = self.threshold_evalue
                    hits = pyhmmer.hmmer.hmmsearch(hmm, digital_sequences, **search_kwargs)
                    hit_map: Dict[str, Dict[str, Any]] = {}
                    for hit in hits:
                        if not hit.included:
                            continue
                        best_domain = None
                        for domain in hit.domains.included:
                            if best_domain is None or domain.score > best_domain.score:
                                best_domain = domain
                        start = end = None
                        if best_domain is not None and best_domain.alignment is not None:
                            start = int(best_domain.alignment.target_from) + 1
                            end = int(best_domain.alignment.target_to)
                        hit_map[hit.name.decode()] = {
                            "score": float(hit.score),
                            "evalue": float(hit.evalue),
                            "start": start,
                            "end": end,
                        }
            except Exception as exc:
                for record in records:
                    results[record.id][domain_name] = DomainEvidence(
                        domain_name=domain_name,
                        pfam_id=spec["pfam_id"],
                        state=DOMAIN_NOT_ASSAYED,
                        backend="pyhmmer",
                        threshold_mode=threshold_mode,
                        asset_path=asset_path,
                        model_filename=asset["model_filename"],
                        model_source=call_level_model_source(asset, assay_performed=False),
                        model_accession=asset["model_accession"],
                        model_is_official_pfam=bool(asset["model_is_official_pfam"]),
                        note=f"pyhmmer_failed:{exc.__class__.__name__}",
                    )
                continue

            for record in records:
                hit = hit_map.get(record.id)
                if hit:
                    results[record.id][domain_name] = DomainEvidence(
                        domain_name=domain_name,
                        pfam_id=spec["pfam_id"],
                        state=DOMAIN_PRESENT,
                        score=hit["score"],
                        evalue=hit["evalue"],
                        start=hit["start"],
                        end=hit["end"],
                        backend="pyhmmer",
                        threshold_mode=threshold_mode,
                        asset_path=asset_path,
                        model_filename=asset["model_filename"],
                        model_source=call_level_model_source(asset, assay_performed=True),
                        model_accession=asset["model_accession"],
                        model_is_official_pfam=bool(asset["model_is_official_pfam"]),
                        note=f"resolved_filename={asset['resolved_filename']}; resolved_asset_path={asset['resolved_asset_path']}",
                    )
                else:
                    results[record.id][domain_name] = DomainEvidence(
                        domain_name=domain_name,
                        pfam_id=spec["pfam_id"],
                        state=DOMAIN_ABSENT,
                        backend="pyhmmer",
                        threshold_mode=threshold_mode,
                        asset_path=asset_path,
                        model_filename=asset["model_filename"],
                        model_source=call_level_model_source(asset, assay_performed=True),
                        model_accession=asset["model_accession"],
                        model_is_official_pfam=bool(asset["model_is_official_pfam"]),
                        note=f"resolved_filename={asset['resolved_filename']}; resolved_asset_path={asset['resolved_asset_path']}",
                    )
        return results

    @staticmethod
    def _parse_domtbl(domtbl_path: Path) -> Dict[str, Dict[str, Any]]:
        hit_map: Dict[str, Dict[str, Any]] = {}
        if not domtbl_path.exists():
            return hit_map
        with open(domtbl_path, "r", encoding="utf-8", errors="ignore") as handle:
            for line in handle:
                if not line.strip() or line.startswith("#"):
                    continue
                fields = line.split()
                if len(fields) < 22:
                    continue
                sequence_id = fields[0]
                evalue = float(fields[12])
                score = float(fields[13])
                start = int(fields[19])
                end = int(fields[20])
                previous = hit_map.get(sequence_id)
                if previous is None or evalue < previous["evalue"] or score > previous["score"]:
                    hit_map[sequence_id] = {
                        "evalue": evalue,
                        "score": score,
                        "start": start,
                        "end": end,
                    }
        return hit_map


class AtlasDatabase:
    def __init__(self, db_path: Path):
        self.db_path = db_path
        self.conn = sqlite3.connect(db_path)
        self.conn.row_factory = sqlite3.Row

    def initialize(self) -> None:
        cursor = self.conn.cursor()
        cursor.executescript(
            """
            CREATE TABLE IF NOT EXISTS runs (
                run_id TEXT PRIMARY KEY,
                created_at TEXT NOT NULL,
                pipeline_version TEXT NOT NULL,
                input_source TEXT NOT NULL,
                build_mode TEXT NOT NULL,
                hmm_mode TEXT NOT NULL,
                threshold_mode TEXT NOT NULL,
                pfam_version TEXT,
                git_commit TEXT,
                tool_versions_json TEXT NOT NULL,
                asset_manifest_json TEXT NOT NULL
            );

            CREATE TABLE IF NOT EXISTS species (
                species_id INTEGER PRIMARY KEY AUTOINCREMENT,
                species_name TEXT NOT NULL UNIQUE
            );

            CREATE TABLE IF NOT EXISTS proteins (
                protein_row_id INTEGER PRIMARY KEY AUTOINCREMENT,
                run_id TEXT NOT NULL,
                sequence_id TEXT NOT NULL,
                species_id INTEGER NOT NULL,
                input_source TEXT NOT NULL,
                description TEXT,
                seq_length INTEGER NOT NULL,
                sequence TEXT NOT NULL,
                is_chs_candidate INTEGER NOT NULL,
                candidate_basis TEXT NOT NULL,
                domain_architecture TEXT NOT NULL,
                chs_class TEXT NOT NULL,
                chs_class_explanation TEXT NOT NULL,
                class_call_confidence TEXT NOT NULL,
                class_call_basis TEXT NOT NULL,
                class_call_note TEXT NOT NULL,
                tm_count_estimate INTEGER,
                tm_method TEXT,
                motor_linked_candidate INTEGER NOT NULL,
                motor_linked_candidate_state TEXT NOT NULL,
                motor_domain_functional_signature TEXT NOT NULL,
                mmd_positive INTEGER NOT NULL,
                cytb5_positive INTEGER NOT NULL,
                dek_positive INTEGER NOT NULL,
                cs2_core_positive INTEGER NOT NULL,
                likely_class_iv INTEGER NOT NULL,
                likely_class_v_vii INTEGER NOT NULL,
                unresolved_but_specialized INTEGER NOT NULL,
                target_interest_score INTEGER NOT NULL,
                target_interest_basis TEXT NOT NULL,
                truncation_warning INTEGER NOT NULL,
                evidence_summary TEXT NOT NULL,
                pipeline_version TEXT NOT NULL,
                pfam_version TEXT,
                threshold_mode TEXT NOT NULL,
                FOREIGN KEY(run_id) REFERENCES runs(run_id),
                FOREIGN KEY(species_id) REFERENCES species(species_id)
            );

            CREATE TABLE IF NOT EXISTS domain_hits (
                domain_hit_id INTEGER PRIMARY KEY AUTOINCREMENT,
                run_id TEXT NOT NULL,
                sequence_id TEXT NOT NULL,
                domain_name TEXT NOT NULL,
                pfam_id TEXT NOT NULL,
                state TEXT NOT NULL,
                score REAL,
                evalue REAL,
                start_coord INTEGER,
                end_coord INTEGER,
                backend TEXT NOT NULL,
                threshold_mode TEXT NOT NULL,
                asset_path TEXT,
                model_filename TEXT,
                model_source TEXT NOT NULL,
                model_accession TEXT,
                model_is_official_pfam INTEGER NOT NULL,
                note TEXT,
                FOREIGN KEY(run_id) REFERENCES runs(run_id)
            );

            CREATE TABLE IF NOT EXISTS motif_hits (
                motif_hit_id INTEGER PRIMARY KEY AUTOINCREMENT,
                run_id TEXT NOT NULL,
                sequence_id TEXT NOT NULL,
                motif_name TEXT NOT NULL,
                state TEXT NOT NULL,
                coordinate INTEGER,
                FOREIGN KEY(run_id) REFERENCES runs(run_id)
            );

            CREATE TABLE IF NOT EXISTS ipg_mappings (
                ipg_mapping_id INTEGER PRIMARY KEY AUTOINCREMENT,
                run_id TEXT NOT NULL,
                sequence_id TEXT NOT NULL,
                protein_accession TEXT,
                nucleotide_accession TEXT,
                start_coord INTEGER,
                end_coord INTEGER,
                strand TEXT,
                mapping_note TEXT,
                FOREIGN KEY(run_id) REFERENCES runs(run_id)
            );
            """
        )
        self.conn.commit()

    def upsert_species(self, species_name: str) -> int:
        cursor = self.conn.cursor()
        cursor.execute("INSERT OR IGNORE INTO species(species_name) VALUES (?)", (species_name,))
        cursor.execute("SELECT species_id FROM species WHERE species_name = ?", (species_name,))
        row = cursor.fetchone()
        assert row is not None
        return int(row["species_id"])

    def insert_run(self, metadata: RunMetadata) -> None:
        cursor = self.conn.cursor()
        cursor.execute(
            """
            INSERT INTO runs (
                run_id, created_at, pipeline_version, input_source, build_mode,
                hmm_mode, threshold_mode, pfam_version, git_commit,
                tool_versions_json, asset_manifest_json
            ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
            """,
            (
                metadata.run_id,
                metadata.created_at,
                metadata.pipeline_version,
                metadata.input_source,
                metadata.build_mode,
                metadata.hmm_mode,
                metadata.threshold_mode,
                metadata.pfam_version,
                metadata.git_commit,
                json.dumps(metadata.tool_versions, sort_keys=True),
                json.dumps(metadata.asset_manifest, sort_keys=True),
            ),
        )
        self.conn.commit()

    def insert_protein(
        self,
        run_id: str,
        species_id: int,
        row: Dict[str, Any],
        domains: Dict[str, DomainEvidence],
        motifs: Dict[str, MotifEvidence],
    ) -> None:
        cursor = self.conn.cursor()
        cursor.execute(
            """
            INSERT INTO proteins (
                run_id, sequence_id, species_id, input_source, description, seq_length,
                sequence, is_chs_candidate, candidate_basis, domain_architecture,
                chs_class, chs_class_explanation, class_call_confidence,
                class_call_basis, class_call_note, tm_count_estimate, tm_method,
                motor_linked_candidate, motor_linked_candidate_state,
                motor_domain_functional_signature, mmd_positive, cytb5_positive,
                dek_positive, cs2_core_positive, likely_class_iv,
                likely_class_v_vii, unresolved_but_specialized, target_interest_score,
                target_interest_basis, truncation_warning, evidence_summary,
                pipeline_version, pfam_version, threshold_mode
            ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
            """,
            (
                run_id,
                row["sequence_id"],
                species_id,
                row["input_source"],
                row["description"],
                row["seq_length"],
                row["sequence"],
                int(row["is_chs_candidate"]),
                row["candidate_basis"],
                row["domain_architecture"],
                row["chs_class"],
                row["chs_class_explanation"],
                row["class_call_confidence"],
                row["class_call_basis"],
                row["class_call_note"],
                row["TM_count_estimate"],
                row["TM_method"],
                int(row["motor_linked_candidate"]),
                row["motor_linked_candidate_state"],
                row["motor_domain_functional_signature"],
                int(row["mmd_positive"]),
                int(row["cytb5_positive"]),
                int(row["dek_positive"]),
                int(row["cs2_core_positive"]),
                int(row["likely_class_iv"]),
                int(row["likely_class_v_vii"]),
                int(row["unresolved_but_specialized"]),
                row["target_interest_score"],
                row["target_interest_basis"],
                int(row["truncation_warning"]),
                row["evidence_summary"],
                row["pipeline_version"],
                row["pfam_version"],
                row["threshold_mode"],
            ),
        )
        for domain_name, evidence in domains.items():
            cursor.execute(
                """
                INSERT INTO domain_hits (
                    run_id, sequence_id, domain_name, pfam_id, state, score, evalue,
                    start_coord, end_coord, backend, threshold_mode, asset_path,
                    model_filename, model_source, model_accession, model_is_official_pfam, note
                ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
                """,
                (
                    run_id,
                    row["sequence_id"],
                    domain_name,
                    evidence.pfam_id,
                    evidence.state,
                    evidence.score,
                    evidence.evalue,
                    evidence.start,
                    evidence.end,
                    evidence.backend,
                    evidence.threshold_mode,
                    evidence.asset_path,
                    evidence.model_filename,
                    evidence.model_source,
                    evidence.model_accession,
                    int(evidence.model_is_official_pfam),
                    evidence.note,
                ),
            )
        for motif_name, evidence in motifs.items():
            cursor.execute(
                """
                INSERT INTO motif_hits (run_id, sequence_id, motif_name, state, coordinate)
                VALUES (?, ?, ?, ?, ?)
                """,
                (
                    run_id,
                    row["sequence_id"],
                    motif_name,
                    "PRESENT" if evidence.present else "ABSENT",
                    evidence.coordinate,
                ),
            )
        self.conn.commit()

    def fetch_rows(self, sql: str, params: Sequence[Any] = ()) -> List[sqlite3.Row]:
        cursor = self.conn.cursor()
        cursor.execute(sql, params)
        return cursor.fetchall()

    def table_columns(self, table_name: str) -> List[str]:
        cursor = self.conn.cursor()
        cursor.execute(f"PRAGMA table_info({table_name})")
        return [str(row["name"]) for row in cursor.fetchall()]

    def close(self) -> None:
        self.conn.close()


def candidate_basis(sequence: str, motifs: Dict[str, MotifEvidence], domains: Dict[str, DomainEvidence], min_length: int) -> Tuple[bool, str]:
    motif_hits = sum(1 for item in motifs.values() if item.present)
    if domains["CS2"].state == DOMAIN_PRESENT and len(sequence) >= min_length:
        return True, "cs2_hmm"
    if len(sequence) >= min_length and motif_hits >= 2:
        return True, f"motif_screen_{motif_hits}of3"
    return False, "below_candidate_threshold"


def classify_candidate(domains: Dict[str, DomainEvidence], is_candidate: bool) -> Tuple[str, str]:
    if not is_candidate:
        return "Not_CHS_candidate", "Sequence failed conservative CHS candidate screen"

    def state(name: str) -> str:
        return domains[name].state

    if state("CS2") == DOMAIN_PRESENT and state("CS1N") == DOMAIN_PRESENT and state("CS1") == DOMAIN_PRESENT:
        return "I/II/III", "CS1N, CS1, and CS2 are PRESENT"
    if state("CS2") == DOMAIN_PRESENT and (state("CS1N") == DOMAIN_PRESENT or state("CS1") == DOMAIN_PRESENT):
        return "I/II/III", "CS2 is PRESENT with CS1N and/or CS1"
    if state("CS2") == DOMAIN_PRESENT and state("MMD") == DOMAIN_PRESENT and state("DEK") == DOMAIN_PRESENT and state("Cyt-b5") == DOMAIN_PRESENT:
        return "V/VII", "CS2, MMD, DEK, and Cyt-b5 are PRESENT"
    if state("CS2") == DOMAIN_PRESENT and state("MMD") == DOMAIN_PRESENT and (
        state("DEK") == DOMAIN_ABSENT or state("Cyt-b5") == DOMAIN_ABSENT
    ):
        if state("DEK") != DOMAIN_NOT_ASSAYED and state("Cyt-b5") != DOMAIN_NOT_ASSAYED:
            return "V/VII-like", "CS2 and MMD are PRESENT with an incompletely supported accessory complement"
    if state("CS2") == DOMAIN_PRESENT and state("Cyt-b5") == DOMAIN_PRESENT and state("MMD") == DOMAIN_ABSENT and state("DEK") == DOMAIN_ABSENT:
        return "IV", "CS2 and Cyt-b5 are PRESENT while MMD and DEK are assayed ABSENT"
    if state("CS2") == DOMAIN_PRESENT and all(
        state(name) == DOMAIN_ABSENT for name in ["CS1N", "CS1", "Cyt-b5", "MMD", "DEK"]
    ):
        return "VI", "CS2 is PRESENT and the other monitored domains are assayed ABSENT"
    if state("CS2") == DOMAIN_NOT_ASSAYED:
        return "Unclassified", "CS2 was not assayed; candidate retained only by motif/length evidence"
    return "Unclassified", "Observed domain states do not satisfy a fully supported class rule"


def annotate_class_call(
    domains: Dict[str, DomainEvidence],
    is_candidate: bool,
    chs_class: str,
    class_explanation: str,
) -> ClassCallMetadata:
    if not is_candidate:
        return ClassCallMetadata(
            confidence="excluded",
            basis="candidate_screen_fail",
            note="Sequence did not pass the conservative CHS candidate screen.",
        )

    cs1_missing = domains["CS1"].state == DOMAIN_NOT_ASSAYED
    if chs_class == "I/II/III":
        if cs1_missing:
            return ClassCallMetadata(
                confidence="provisional",
                basis="compatibility_label_cs1n_cs2_without_cs1_assay",
                note=(
                    "Compatibility label retained because CS1N and CS2 are present, "
                    "but PF01644/CS1 was not assayed in this run."
                ),
            )
        if domains["CS1"].state == DOMAIN_ABSENT and domains["CS1N"].state == DOMAIN_PRESENT:
            return ClassCallMetadata(
                confidence="provisional",
                basis="compatibility_label_cs1n_cs2_with_cs1_absent",
                note=(
                    "Compatibility label retained because CS1N and CS2 are present, "
                    "but the current CS1 assay did not recover PF01644/CS1."
                ),
            )
        return ClassCallMetadata(
            confidence="supported",
            basis="core_class_i_ii_iii_domain_support",
            note="CS1N/CS1 and CS2 support the compatibility label.",
        )
    if chs_class == "IV":
        return ClassCallMetadata(
            confidence="supported",
            basis="cs2_cytb5_with_assayed_motor_absence",
            note="Class IV was only assigned because MMD and DEK were assayed ABSENT.",
        )
    if chs_class == "V/VII":
        return ClassCallMetadata(
            confidence="supported",
            basis="full_specialized_accessory_complement",
            note="CS2, Cyt-b5, MMD, and DEK are all PRESENT in the current HMM-backed assay.",
        )
    if chs_class == "V/VII-like":
        return ClassCallMetadata(
            confidence="supported",
            basis="partial_specialized_accessory_complement",
            note="A specialized accessory complement is PRESENT, but one assayed accessory domain is ABSENT.",
        )
    if chs_class == "VI":
        return ClassCallMetadata(
            confidence="supported",
            basis="cs2_only_with_other_monitored_domains_assayed_absent",
            note="Class VI is only assigned when the other monitored domains are assayed ABSENT.",
        )
    if chs_class == "Unclassified" and domains["CS2"].state == DOMAIN_NOT_ASSAYED:
        return ClassCallMetadata(
            confidence="low",
            basis="motif_length_retained_without_cs2_assay",
            note="Candidate retained by motif and length evidence only because CS2 was not assayed.",
        )
    if (
        chs_class == "Unclassified"
        and domains["CS2"].state == DOMAIN_PRESENT
        and domains["CS1"].state == DOMAIN_NOT_ASSAYED
        and all(domains[name].state == DOMAIN_ABSENT for name in ["CS1N", "Cyt-b5", "MMD", "DEK"])
    ):
        return ClassCallMetadata(
            confidence="withheld",
            basis="cs2_only_but_cs1_unassayed",
            note="Class VI was withheld because PF01644/CS1 was not assayed in this run.",
        )
    if chs_class == "Unclassified" and any(
        domains[name].state == DOMAIN_PRESENT for name in ["Cyt-b5", "MMD", "DEK"]
    ):
        return ClassCallMetadata(
            confidence="withheld",
            basis="specialized_architecture_incomplete_for_safe_class_call",
            note="Specialized architecture is evident, but the observed complement does not satisfy a fully supported class rule.",
        )
    return ClassCallMetadata(
        confidence="withheld",
        basis="no_supported_class_rule",
        note=class_explanation,
    )


def motor_signature(sequence: str, mmd: DomainEvidence) -> str:
    if mmd.state == DOMAIN_NOT_ASSAYED:
        return "not_assayed"
    if mmd.state == DOMAIN_ABSENT:
        return "absent"
    region = sequence
    if mmd.start and mmd.end and 1 <= mmd.start <= mmd.end <= len(sequence):
        region = sequence[mmd.start - 1 : mmd.end]
    motif_hits = sum(1 for pattern in MOTOR_SIGNATURE_PATTERNS.values() if pattern.search(region.upper()))
    if motif_hits >= 2:
        return "motif_supported"
    return "degenerate_mmd_like"


def motor_linked_state(domains: Dict[str, DomainEvidence]) -> str:
    cs2_state = domains["CS2"].state
    mmd_state = domains["MMD"].state
    dek_state = domains["DEK"].state
    if cs2_state == DOMAIN_NOT_ASSAYED or mmd_state == DOMAIN_NOT_ASSAYED or dek_state == DOMAIN_NOT_ASSAYED:
        return DOMAIN_NOT_ASSAYED
    if cs2_state == DOMAIN_PRESENT and mmd_state == DOMAIN_PRESENT:
        return DOMAIN_PRESENT
    return DOMAIN_ABSENT


def specialized_flags(domains: Dict[str, DomainEvidence], chs_class: str) -> Dict[str, bool]:
    cs2_positive = domains["CS2"].state == DOMAIN_PRESENT
    mmd_positive = domains["MMD"].state == DOMAIN_PRESENT
    cytb5_positive = domains["Cyt-b5"].state == DOMAIN_PRESENT
    dek_positive = domains["DEK"].state == DOMAIN_PRESENT
    likely_class_iv = (
        cs2_positive
        and cytb5_positive
        and domains["MMD"].state == DOMAIN_ABSENT
        and domains["DEK"].state == DOMAIN_ABSENT
    )
    likely_class_v_vii = cs2_positive and mmd_positive and (cytb5_positive or dek_positive)
    unresolved_but_specialized = chs_class == "Unclassified" and (mmd_positive or cytb5_positive or dek_positive)
    return {
        "mmd_positive": mmd_positive,
        "cytb5_positive": cytb5_positive,
        "dek_positive": dek_positive,
        "cs2_core_positive": cs2_positive,
        "likely_class_iv": likely_class_iv,
        "likely_class_v_vii": likely_class_v_vii,
        "unresolved_but_specialized": unresolved_but_specialized,
    }


def motif_hit_count(motifs: Dict[str, MotifEvidence]) -> int:
    return sum(1 for item in motifs.values() if item.present)


def compute_target_interest(
    domains: Dict[str, DomainEvidence],
    motifs: Dict[str, MotifEvidence],
    chs_class: str,
    motor_state: str,
    motor_signature_value: str,
    class_metadata: ClassCallMetadata,
) -> TargetInterest:
    score = 0
    reasons: List[str] = []
    motif_hits = motif_hit_count(motifs)
    truncation_warning = domains["CS2"].state == DOMAIN_PRESENT and motif_hits < 3

    if domains["CS2"].state == DOMAIN_PRESENT:
        score += 35
        reasons.append("CS2_core_present")
    elif domains["CS2"].state == DOMAIN_NOT_ASSAYED:
        score += 8
        reasons.append("candidate_without_cs2_assay")

    motif_points = {0: 0, 1: 3, 2: 7, 3: 12}[motif_hits]
    if motif_points:
        score += motif_points
        reasons.append(f"motifs={motif_hits}/3")

    if domains["MMD"].state == DOMAIN_PRESENT:
        score += 10
        reasons.append("MMD_present")
    if domains["Cyt-b5"].state == DOMAIN_PRESENT:
        score += 10
        reasons.append("Cyt-b5_present")
    if domains["DEK"].state == DOMAIN_PRESENT:
        score += 10
        reasons.append("DEK_present")
    if motor_state == DOMAIN_PRESENT:
        score += 15
        reasons.append("motor_linked_candidate")
    if motor_signature_value == "motif_supported":
        score += 5
        reasons.append("motor_signature_supported")
    if chs_class == "IV":
        score += 5
        reasons.append("class_iv_architecture")
    if chs_class in {"V/VII", "V/VII-like"}:
        score += 5
        reasons.append("specialized_class_architecture")

    if truncation_warning:
        score -= 8
        reasons.append("truncation_warning")
    if chs_class == "Unclassified":
        score -= 12
        reasons.append("unresolved_penalty")
    if class_metadata.confidence == "provisional":
        score -= 5
        reasons.append("provisional_penalty")
    if class_metadata.confidence == "withheld":
        score -= 8
        reasons.append("withheld_penalty")
    if class_metadata.confidence == "low":
        score -= 10
        reasons.append("low_confidence_penalty")

    return TargetInterest(
        score=max(0, min(100, score)),
        basis="; ".join(reasons),
        truncation_warning=truncation_warning,
    )


def evidence_summary(
    is_candidate: bool,
    candidate_basis_value: str,
    motifs: Dict[str, MotifEvidence],
    domains: Dict[str, DomainEvidence],
    chs_class: str,
    class_explanation: str,
    class_metadata: ClassCallMetadata,
    tm_count: int,
    hmm_mode: str,
) -> str:
    motif_bits = []
    for motif_name in ["QXXEY", "EDRXL", "QXRRW"]:
        evidence = motifs[motif_name]
        if evidence.present:
            motif_bits.append(f"{motif_name}@{evidence.coordinate}")
        else:
            motif_bits.append(f"{motif_name}=ABSENT")
    domain_bits = [f"{name}={domains[name].state}" for name in ["CS1N", "CS1", "CS2", "Cyt-b5", "MMD", "DEK"]]
    source_bits = [f"{name}={domains[name].model_source}" for name in ["CS1N", "CS1", "CS2", "Cyt-b5", "MMD", "DEK"]]
    return (
        f"candidate={is_candidate}; basis={candidate_basis_value}; "
        f"class={chs_class}; rationale={class_explanation}; "
        f"class_confidence={class_metadata.confidence}; class_note={class_metadata.note}; "
        f"domains[{', '.join(domain_bits)}]; motifs[{', '.join(motif_bits)}]; "
        f"model_sources[{', '.join(source_bits)}]; "
        f"TM_count_estimate={tm_count}; HMM_mode={hmm_mode}"
    )


class AtlasBuilder:
    def __init__(self, args: argparse.Namespace):
        self.args = args
        self.root = repo_root()
        self.output_dir = Path(args.out).resolve()
        self.output_dir.mkdir(parents=True, exist_ok=True)
        self.asset_manager = PfamAssetManager(Path(args.hmm_dir).resolve() if args.hmm_dir else None)
        self.asset_manifest = self.asset_manager.discover()
        self.searcher = DomainSearcher(self.asset_manifest, threshold_evalue=args.evalue)

    def build(self) -> int:
        if self.args.proteome:
            input_path = Path(self.args.proteome).resolve()
        else:
            if not discover_command_path("datasets"):
                raise SystemExit("NCBI Datasets CLI is not available; use --proteome for local build mode")
            raise SystemExit("Network-backed build mode is not implemented in this audit; use --proteome")

        records = parse_fasta_records(input_path)
        if not records:
            raise SystemExit(f"No FASTA records found in {input_path}")

        domain_results = self.searcher.search(records)
        build_mode = "local_proteome"
        run_id = f"run_{datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')}_{uuid.uuid4().hex[:8]}"
        threshold_support = [item["ga_threshold"] is not None for item in self.asset_manifest.values() if item["asset_path"]]
        if self.searcher.hmm_mode == "disabled":
            threshold_mode = "disabled_not_assayed"
        elif threshold_support and all(threshold_support):
            threshold_mode = "cut_ga"
        elif any(threshold_support):
            threshold_mode = "mixed_ga_or_evalue"
        else:
            threshold_mode = f"evalue<={self.args.evalue:g}"
        metadata = RunMetadata(
            run_id=run_id,
            created_at=datetime.now(timezone.utc).isoformat(),
            pipeline_version=ATLAS_VERSION,
            input_source=str(input_path),
            build_mode=build_mode,
            hmm_mode=self.searcher.hmm_mode,
            threshold_mode=threshold_mode,
            pfam_version=None,
            git_commit=git_commit_hash(self.root),
            tool_versions=collect_tool_versions(),
            asset_manifest=self.asset_manifest,
        )

        db = AtlasDatabase(self.output_dir / "atlas.sqlite")
        db.initialize()
        db.insert_run(metadata)

        tsv_rows: List[Dict[str, Any]] = []
        candidate_entries: List[Dict[str, Any]] = []
        for record in records:
            sequence = record.seq.upper()
            motifs = scan_motifs(sequence)
            is_candidate, candidate_basis_value = candidate_basis(
                sequence,
                motifs,
                domain_results[record.id],
                self.args.min_length,
            )
            if not is_candidate:
                continue

            species_name = parse_species(record.description, self.args.taxon)
            species_id = db.upsert_species(species_name)
            tm_count, tm_method = estimate_tm_count(sequence)
            domains = domain_results[record.id]
            chs_class, class_explanation = classify_candidate(domains, is_candidate)
            class_metadata = annotate_class_call(domains, is_candidate, chs_class, class_explanation)
            motor_state = motor_linked_state(domains)
            motor_bool = motor_state == DOMAIN_PRESENT
            motor_signature_value = (
                "not_assayed" if motor_state == DOMAIN_NOT_ASSAYED else motor_signature(sequence, domains["MMD"])
            )
            architecture = build_domain_architecture(domains)
            flags = specialized_flags(domains, chs_class)
            target_interest = compute_target_interest(
                domains,
                motifs,
                chs_class,
                motor_state,
                motor_signature_value,
                class_metadata,
            )
            row: Dict[str, Any] = {
                "sequence_id": record.id,
                "species": species_name,
                "input_source": str(input_path),
                "description": record.description,
                "seq_length": len(record.seq),
                "sequence": sequence,
                "is_chs_candidate": is_candidate,
                "candidate_basis": candidate_basis_value,
                "TM_count_estimate": tm_count,
                "TM_method": tm_method,
                "domain_architecture": architecture,
                "chs_class": chs_class,
                "chs_class_explanation": class_explanation,
                "class_call_confidence": class_metadata.confidence,
                "class_call_basis": class_metadata.basis,
                "class_call_note": class_metadata.note,
                "motor_linked_candidate": motor_bool,
                "motor_linked_candidate_state": motor_state,
                "motor_domain_functional_signature": motor_signature_value,
                "mmd_positive": flags["mmd_positive"],
                "cytb5_positive": flags["cytb5_positive"],
                "dek_positive": flags["dek_positive"],
                "cs2_core_positive": flags["cs2_core_positive"],
                "likely_class_iv": flags["likely_class_iv"],
                "likely_class_v_vii": flags["likely_class_v_vii"],
                "unresolved_but_specialized": flags["unresolved_but_specialized"],
                "target_interest_score": target_interest.score,
                "target_interest_basis": target_interest.basis,
                "truncation_warning": target_interest.truncation_warning,
                "pipeline_version": ATLAS_VERSION,
                "pfam_version": metadata.pfam_version or "unknown",
                "threshold_mode": metadata.threshold_mode,
            }
            row["evidence_summary"] = evidence_summary(
                is_candidate=is_candidate,
                candidate_basis_value=candidate_basis_value,
                motifs=motifs,
                domains=domains,
                chs_class=chs_class,
                class_explanation=class_explanation,
                class_metadata=class_metadata,
                tm_count=tm_count,
                hmm_mode=self.searcher.hmm_mode,
            )
            db.insert_protein(run_id, species_id, row, domains, motifs)
            tsv_rows.append(self._flatten_row(row, domains, motifs, run_id))
            candidate_entries.append(
                {
                    "record": record,
                    "row": row,
                    "domains": domains,
                    "motifs": motifs,
                    "run_id": run_id,
                }
            )

        self._write_outputs(metadata, tsv_rows, candidate_entries)
        db.close()
        print(f"Run ID: {metadata.run_id}")
        print(f"Candidates stored: {len(tsv_rows)}")
        print(f"DB: {self.output_dir / 'atlas.sqlite'}")
        return 0

    def _flatten_row(
        self,
        row: Dict[str, Any],
        domains: Dict[str, DomainEvidence],
        motifs: Dict[str, MotifEvidence],
        run_id: str,
    ) -> Dict[str, Any]:
        flat = {
            "run_id": run_id,
            "pipeline_version": row["pipeline_version"],
            "pfam_version": row["pfam_version"],
            "threshold_mode": row["threshold_mode"],
            "sequence_id": row["sequence_id"],
            "species": row["species"],
            "input_source": row["input_source"],
            "seq_length": row["seq_length"],
            "domain_architecture": row["domain_architecture"],
            "chs_class": row["chs_class"],
            "chs_class_explanation": row["chs_class_explanation"],
            "class_call_confidence": row["class_call_confidence"],
            "class_call_basis": row["class_call_basis"],
            "class_call_note": row["class_call_note"],
            "TM_count_estimate": row["TM_count_estimate"],
            "TM_method": row["TM_method"],
            "motor_linked_candidate": row["motor_linked_candidate"],
            "motor_linked_candidate_state": row["motor_linked_candidate_state"],
            "motor_domain_functional_signature": row["motor_domain_functional_signature"],
            "mmd_positive": row["mmd_positive"],
            "cytb5_positive": row["cytb5_positive"],
            "dek_positive": row["dek_positive"],
            "cs2_core_positive": row["cs2_core_positive"],
            "likely_class_iv": row["likely_class_iv"],
            "likely_class_v_vii": row["likely_class_v_vii"],
            "unresolved_but_specialized": row["unresolved_but_specialized"],
            "target_interest_score": row["target_interest_score"],
            "target_interest_basis": row["target_interest_basis"],
            "truncation_warning": row["truncation_warning"],
            "evidence_summary": row["evidence_summary"],
        }
        for domain_name, evidence in domains.items():
            prefix = flatten_domain_prefix(domain_name)
            flat[f"{prefix}_state"] = evidence.state
            flat[f"{prefix}_score"] = evidence.score
            flat[f"{prefix}_evalue"] = evidence.evalue
            flat[f"{prefix}_coords"] = f"{evidence.start}-{evidence.end}" if evidence.start and evidence.end else ""
            flat[f"{prefix}_backend"] = evidence.backend
            flat[f"{prefix}_threshold_mode"] = evidence.threshold_mode
            flat[f"{prefix}_model_filename"] = evidence.model_filename
            flat[f"{prefix}_model_source"] = evidence.model_source
            flat[f"{prefix}_model_accession"] = evidence.model_accession
            flat[f"{prefix}_model_is_official_pfam"] = evidence.model_is_official_pfam
            flat[f"{prefix}_note"] = evidence.note
        for motif_name, evidence in motifs.items():
            flat[f"{motif_name}_present"] = evidence.present
            flat[f"{motif_name}_coord"] = evidence.coordinate
        return flat

    def _write_outputs(
        self,
        metadata: RunMetadata,
        rows: List[Dict[str, Any]],
        candidate_entries: List[Dict[str, Any]],
    ) -> None:
        metadata_path = self.output_dir / "run_metadata.json"
        with open(metadata_path, "w", encoding="utf-8") as handle:
            json.dump(asdict(metadata), handle, indent=2, sort_keys=True)

        proteins_tsv = self.output_dir / "chs_candidates.tsv"
        self._write_tsv(proteins_tsv, rows)
        self._write_tsv(self.output_dir / "domain_hits.tsv", self._domain_rows(candidate_entries))
        self._write_tsv(self.output_dir / "motif_hits.tsv", self._motif_rows(candidate_entries))
        self._write_tsv(self.output_dir / "species_summary.tsv", self._species_summary_rows(rows))
        self._write_tsv(self.output_dir / "specialized_candidates.tsv", self._specialized_rows(rows))
        self._write_fasta_partitions(candidate_entries)

    @staticmethod
    def _write_tsv(path: Path, rows: List[Dict[str, Any]]) -> None:
        columns: List[str] = []
        for row in rows:
            for key in row:
                if key not in columns:
                    columns.append(key)
        with open(path, "w", encoding="utf-8") as handle:
            if columns:
                handle.write("\t".join(columns) + "\n")
                for row in rows:
                    handle.write("\t".join(serialize_value(row.get(column)) for column in columns) + "\n")

    @staticmethod
    def _domain_rows(candidate_entries: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
        rows: List[Dict[str, Any]] = []
        for entry in candidate_entries:
            row = entry["row"]
            for domain_name, evidence in entry["domains"].items():
                rows.append(
                    {
                        "run_id": entry["run_id"],
                        "sequence_id": row["sequence_id"],
                        "species": row["species"],
                        "chs_class": row["chs_class"],
                        "domain_architecture": row["domain_architecture"],
                        "domain_name": domain_name,
                        "pfam_id": evidence.pfam_id,
                        "state": evidence.state,
                        "backend": evidence.backend,
                        "threshold_mode": evidence.threshold_mode,
                        "model_filename": evidence.model_filename,
                        "model_source": evidence.model_source,
                        "model_accession": evidence.model_accession,
                        "model_is_official_pfam": evidence.model_is_official_pfam,
                        "score": evidence.score,
                        "evalue": evidence.evalue,
                        "start": evidence.start,
                        "end": evidence.end,
                        "asset_path": evidence.asset_path,
                        "note": evidence.note,
                    }
                )
        return rows

    @staticmethod
    def _motif_rows(candidate_entries: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
        rows: List[Dict[str, Any]] = []
        for entry in candidate_entries:
            row = entry["row"]
            for motif_name, evidence in entry["motifs"].items():
                rows.append(
                    {
                        "run_id": entry["run_id"],
                        "sequence_id": row["sequence_id"],
                        "species": row["species"],
                        "chs_class": row["chs_class"],
                        "motif_name": motif_name,
                        "state": DOMAIN_PRESENT if evidence.present else DOMAIN_ABSENT,
                        "coordinate": evidence.coordinate,
                    }
                )
        return rows

    @staticmethod
    def _species_summary_rows(rows: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
        summary: Dict[str, Dict[str, Any]] = {}
        for row in rows:
            species_summary = summary.setdefault(
                row["species"],
                {
                    "species": row["species"],
                    "candidate_count": 0,
                    "I_II_III_count": 0,
                    "IV_count": 0,
                    "V_VII_count": 0,
                    "V_VII_like_count": 0,
                    "Unclassified_count": 0,
                    "motor_linked_candidate_count": 0,
                    "mmd_positive_count": 0,
                    "cytb5_positive_count": 0,
                    "dek_positive_count": 0,
                    "likely_class_iv_count": 0,
                    "likely_class_v_vii_count": 0,
                    "unresolved_but_specialized_count": 0,
                    "sum_target_interest_score": 0,
                    "max_target_interest_score": 0,
                },
            )
            species_summary["candidate_count"] += 1
            species_summary["motor_linked_candidate_count"] += int(row["motor_linked_candidate"])
            species_summary["mmd_positive_count"] += int(row["mmd_positive"])
            species_summary["cytb5_positive_count"] += int(row["cytb5_positive"])
            species_summary["dek_positive_count"] += int(row["dek_positive"])
            species_summary["likely_class_iv_count"] += int(row["likely_class_iv"])
            species_summary["likely_class_v_vii_count"] += int(row["likely_class_v_vii"])
            species_summary["unresolved_but_specialized_count"] += int(row["unresolved_but_specialized"])
            species_summary["sum_target_interest_score"] += int(row["target_interest_score"])
            species_summary["max_target_interest_score"] = max(
                species_summary["max_target_interest_score"],
                int(row["target_interest_score"]),
            )
            class_key = {
                "I/II/III": "I_II_III_count",
                "IV": "IV_count",
                "V/VII": "V_VII_count",
                "V/VII-like": "V_VII_like_count",
                "Unclassified": "Unclassified_count",
            }.get(row["chs_class"])
            if class_key:
                species_summary[class_key] += 1

        ordered_rows: List[Dict[str, Any]] = []
        for species in sorted(summary):
            item = dict(summary[species])
            candidate_count = item["candidate_count"] or 1
            item["mean_target_interest_score"] = round(item["sum_target_interest_score"] / candidate_count, 2)
            del item["sum_target_interest_score"]
            ordered_rows.append(item)
        return ordered_rows

    @staticmethod
    def _specialized_rows(rows: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
        filtered = [
            row
            for row in rows
            if row["motor_linked_candidate"]
            or row["mmd_positive"]
            or row["cytb5_positive"]
            or row["dek_positive"]
            or row["unresolved_but_specialized"]
        ]
        return sorted(filtered, key=lambda item: (-int(item["target_interest_score"]), item["species"], item["sequence_id"]))

    def _write_fasta_partitions(self, candidate_entries: List[Dict[str, Any]]) -> None:
        partition_root = self.output_dir / "fasta_partitions"
        class_dir = partition_root / "by_class"
        flag_dir = partition_root / "by_flag"
        class_dir.mkdir(parents=True, exist_ok=True)
        flag_dir.mkdir(parents=True, exist_ok=True)

        class_groups: Dict[str, List[FastaRecord]] = {}
        flag_groups: Dict[str, List[FastaRecord]] = {
            "motor_linked_candidate": [],
            "mmd_positive": [],
            "cytb5_positive": [],
            "dek_positive": [],
            "likely_class_iv": [],
            "likely_class_v_vii": [],
            "unresolved_but_specialized": [],
        }
        for entry in candidate_entries:
            row = entry["row"]
            record = entry["record"]
            class_groups.setdefault(row["chs_class"], []).append(record)
            for flag_name in flag_groups:
                if row.get(flag_name):
                    flag_groups[flag_name].append(record)

        for class_name, records in class_groups.items():
            write_fasta_records(records, class_dir / f"{safe_label(class_name).lower()}.fasta")
        for flag_name, records in flag_groups.items():
            if records:
                write_fasta_records(records, flag_dir / f"{safe_label(flag_name).lower()}.fasta")


def resolve_db_path(out_dir: str) -> Path:
    out_path = Path(out_dir).resolve()
    if out_path.is_dir():
        return out_path / "atlas.sqlite"
    return out_path


def infer_legacy_model_source(state: str, asset_path: Optional[str]) -> str:
    if state == DOMAIN_NOT_ASSAYED:
        return MODEL_SOURCE_MISSING if not asset_path else MODEL_SOURCE_NOT_ASSAYED
    if not asset_path:
        return MODEL_SOURCE_MISSING
    lowered = Path(asset_path).name.lower()
    if "chytrid" in lowered:
        return MODEL_SOURCE_LOCAL_CHYTRID
    return MODEL_SOURCE_LOCAL_CUSTOM


def augment_rows_with_domain_and_motif_fields(db: AtlasDatabase, rows: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    if not rows:
        return rows

    sequence_ids = [row["sequence_id"] for row in rows]
    placeholders = ",".join("?" for _ in sequence_ids)
    domain_columns = set(db.table_columns("domain_hits"))

    domain_sql = f"SELECT * FROM domain_hits WHERE sequence_id IN ({placeholders})"
    domain_rows = [dict(item) for item in db.fetch_rows(domain_sql, sequence_ids)]
    domain_lookup: Dict[str, Dict[str, Any]] = {}
    for domain_row in domain_rows:
        sequence_id = str(domain_row["sequence_id"])
        prefix = flatten_domain_prefix(str(domain_row["domain_name"]))
        asset_path = domain_row.get("asset_path")
        model_source = domain_row.get("model_source")
        if not model_source:
            model_source = infer_legacy_model_source(str(domain_row["state"]), asset_path)
        model_filename = domain_row.get("model_filename")
        if not model_filename and asset_path:
            model_filename = Path(asset_path).name
        per_sequence = domain_lookup.setdefault(sequence_id, {})
        per_sequence[f"{prefix}_state"] = domain_row.get("state")
        per_sequence[f"{prefix}_score"] = domain_row.get("score")
        per_sequence[f"{prefix}_evalue"] = domain_row.get("evalue")
        start_coord = domain_row.get("start_coord")
        end_coord = domain_row.get("end_coord")
        per_sequence[f"{prefix}_coords"] = f"{start_coord}-{end_coord}" if start_coord and end_coord else ""
        per_sequence[f"{prefix}_backend"] = domain_row.get("backend")
        per_sequence[f"{prefix}_threshold_mode"] = domain_row.get("threshold_mode")
        per_sequence[f"{prefix}_model_filename"] = model_filename
        per_sequence[f"{prefix}_model_source"] = model_source
        per_sequence[f"{prefix}_model_accession"] = domain_row.get("model_accession")
        per_sequence[f"{prefix}_model_is_official_pfam"] = domain_row.get("model_is_official_pfam", 0)
        if "note" in domain_columns:
            per_sequence[f"{prefix}_note"] = domain_row.get("note")

    motif_sql = f"SELECT * FROM motif_hits WHERE sequence_id IN ({placeholders})"
    motif_rows = [dict(item) for item in db.fetch_rows(motif_sql, sequence_ids)]
    motif_lookup: Dict[str, Dict[str, Any]] = {}
    for motif_row in motif_rows:
        sequence_id = str(motif_row["sequence_id"])
        motif_name = str(motif_row["motif_name"])
        per_sequence = motif_lookup.setdefault(sequence_id, {})
        per_sequence[f"{motif_name}_present"] = motif_row.get("state") == DOMAIN_PRESENT
        per_sequence[f"{motif_name}_coord"] = motif_row.get("coordinate")

    for row in rows:
        row.update(domain_lookup.get(row["sequence_id"], {}))
        row.update(motif_lookup.get(row["sequence_id"], {}))
    return rows


def resolve_atlas_dir(out_dir: str) -> Path:
    out_path = Path(out_dir).resolve()
    return out_path if out_path.is_dir() else out_path.parent


def fetch_run_record(db: AtlasDatabase) -> Optional[Dict[str, Any]]:
    rows = db.fetch_rows(
        """
        SELECT run_id, created_at, pipeline_version, input_source, build_mode, hmm_mode,
               threshold_mode, pfam_version, git_commit, tool_versions_json, asset_manifest_json
        FROM runs
        ORDER BY created_at DESC
        LIMIT 1
        """
    )
    if not rows:
        return None
    row = dict(rows[0])
    for key in ["tool_versions_json", "asset_manifest_json"]:
        value = row.get(key)
        row[key] = json.loads(value) if value else {}
    return row


def fetch_species_names(db: AtlasDatabase) -> List[str]:
    return [str(row["species_name"]) for row in db.fetch_rows("SELECT species_name FROM species ORDER BY species_name")]


def suggest_species_names(db: AtlasDatabase, requested: str, limit: int = 5) -> List[str]:
    requested = requested.strip()
    species_names = fetch_species_names(db)
    lowered = requested.lower()
    contains = [name for name in species_names if lowered in name.lower()]
    close = difflib.get_close_matches(requested, species_names, n=limit, cutoff=0.4)
    suggestions: List[str] = []
    for name in contains + close:
        if name not in suggestions:
            suggestions.append(name)
        if len(suggestions) >= limit:
            break
    return suggestions


def resolve_species_name(db: AtlasDatabase, requested: str) -> Tuple[Optional[str], List[str]]:
    rows = db.fetch_rows(
        "SELECT species_name FROM species WHERE lower(species_name) = lower(?) ORDER BY species_name",
        (requested,),
    )
    matches = [str(row["species_name"]) for row in rows]
    if matches:
        return matches[0], matches
    return None, suggest_species_names(db, requested)


def require_species_name(db: AtlasDatabase, requested: str) -> str:
    canonical, suggestions = resolve_species_name(db, requested)
    if canonical:
        return canonical
    message = [f"No species matched '{requested}' in this atlas."]
    if suggestions:
        message.append("Close matches:")
        message.extend(f"- {item}" for item in suggestions)
    raise SystemExit("\n".join(message))


def _candidate_select_sql(db: AtlasDatabase) -> str:
    protein_columns = set(db.table_columns("proteins"))

    def select_or_default(column_name: str, default_sql: str) -> str:
        if column_name in protein_columns:
            return f"p.{column_name}"
        return f"{default_sql} AS {column_name}"

    return """
        SELECT p.sequence_id, s.species_name AS species, p.input_source, p.seq_length,
               p.domain_architecture, p.chs_class, p.chs_class_explanation,
               {class_call_confidence}, {class_call_basis}, {class_call_note},
               p.tm_count_estimate, p.tm_method, p.motor_linked_candidate,
               p.motor_linked_candidate_state, p.motor_domain_functional_signature,
               {mmd_positive}, {cytb5_positive}, {dek_positive}, {cs2_core_positive},
               {likely_class_iv}, {likely_class_v_vii}, {unresolved_but_specialized},
               {target_interest_score}, {target_interest_basis}, {truncation_warning},
               p.evidence_summary, p.run_id, p.pipeline_version, p.pfam_version,
               p.threshold_mode
        FROM proteins p
        JOIN species s ON s.species_id = p.species_id
        WHERE 1 = 1
    """.format(
        class_call_confidence=select_or_default("class_call_confidence", "'unknown'"),
        class_call_basis=select_or_default("class_call_basis", "''"),
        class_call_note=select_or_default("class_call_note", "''"),
        mmd_positive=select_or_default("mmd_positive", "0"),
        cytb5_positive=select_or_default("cytb5_positive", "0"),
        dek_positive=select_or_default("dek_positive", "0"),
        cs2_core_positive=select_or_default("cs2_core_positive", "0"),
        likely_class_iv=select_or_default("likely_class_iv", "0"),
        likely_class_v_vii=select_or_default("likely_class_v_vii", "0"),
        unresolved_but_specialized=select_or_default("unresolved_but_specialized", "0"),
        target_interest_score=select_or_default("target_interest_score", "0"),
        target_interest_basis=select_or_default("target_interest_basis", "''"),
        truncation_warning=select_or_default("truncation_warning", "0"),
    )


def postprocess_candidate_rows(rows: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    for row in rows:
        row["accession"] = base_accession(str(row["sequence_id"]))
        row["division"] = class_to_division(str(row["chs_class"]))
        row["mmd_status"] = row.get("MMD_state")
        row["dek_status"] = row.get("DEK_state")
        row["cytb5_status"] = row.get("Cyt_b5_state")
        row["cs2_status"] = row.get("CS2_state")
        row["cs1_status"] = row.get("CS1_state")
        row["cs1n_status"] = row.get("CS1N_state")
    return rows


def fetch_candidate_rows(
    db: AtlasDatabase,
    species: Optional[str] = None,
    specialised: Optional[str] = None,
    top: Optional[int] = None,
    sequence_id: Optional[str] = None,
    accession: Optional[str] = None,
    special_only: bool = False,
) -> List[Dict[str, Any]]:
    protein_columns = set(db.table_columns("proteins"))
    sql = _candidate_select_sql(db) + " AND p.is_chs_candidate = 1"
    params: List[Any] = []
    if species:
        sql += " AND s.species_name = ?"
        params.append(species)
    if specialised:
        sql += f" AND {SPECIALISED_FILTERS[specialised]}"
    if special_only:
        sql += f" AND {SPECIAL_ANY_FILTER}"
    if sequence_id:
        sql += " AND p.sequence_id = ?"
        params.append(sequence_id)
    if accession:
        sql += """
            AND (
                lower(p.sequence_id) = lower(?)
                OR lower(p.sequence_id) LIKE lower(?)
                OR EXISTS (
                    SELECT 1
                    FROM ipg_mappings i
                    WHERE i.run_id = p.run_id
                      AND i.sequence_id = p.sequence_id
                      AND lower(ifnull(i.protein_accession, '')) = lower(?)
                )
            )
        """
        params.extend([accession, f"{accession}.%", accession])
    if "target_interest_score" in protein_columns:
        sql += " ORDER BY p.target_interest_score DESC, p.sequence_id"
    else:
        sql += " ORDER BY p.sequence_id"
    if top is not None:
        sql += " LIMIT ?"
        params.append(top)
    rows = [dict(row) for row in db.fetch_rows(sql, params)]
    return postprocess_candidate_rows(augment_rows_with_domain_and_motif_fields(db, rows))


def fetch_species_candidate_rows(
    db: AtlasDatabase,
    species: str,
    specialised: Optional[str] = None,
    top: Optional[int] = None,
    sequence_id: Optional[str] = None,
    accession: Optional[str] = None,
) -> List[Dict[str, Any]]:
    return fetch_candidate_rows(
        db,
        species=species,
        specialised=specialised,
        top=top,
        sequence_id=sequence_id,
        accession=accession,
    )


def summarize_species_rows(rows: List[Dict[str, Any]], top_n: int) -> Dict[str, Any]:
    if not rows:
        return {
            "species_summary": [{"metric": "candidate_count", "value": 0}],
            "class_distribution": [],
            "confidence_distribution": [],
            "top_candidates": [],
            "notes": ["No CHS candidates were found for the requested species in this atlas."],
        }

    score_sum = 0
    class_counts = {name: 0 for name in ["I/II/III", "IV", "V/VII", "V/VII-like", "VI", "Unclassified"]}
    confidence_counts: Dict[str, int] = {}
    cs1_sources = set()
    for row in rows:
        score_sum += int(row.get("target_interest_score") or 0)
        class_counts[row["chs_class"]] = class_counts.get(row["chs_class"], 0) + 1
        confidence = str(row.get("class_call_confidence") or "unknown")
        confidence_counts[confidence] = confidence_counts.get(confidence, 0) + 1
        if row.get("CS1_model_source"):
            cs1_sources.add(str(row["CS1_model_source"]))

    summary_row = [
        {"metric": "species", "value": rows[0]["species"]},
        {"metric": "candidate_count", "value": len(rows)},
        {"metric": "I/II/III_count", "value": class_counts["I/II/III"]},
        {"metric": "IV_count", "value": class_counts["IV"]},
        {"metric": "V/VII_count", "value": class_counts["V/VII"]},
        {"metric": "V/VII-like_count", "value": class_counts["V/VII-like"]},
        {"metric": "VI_count", "value": class_counts["VI"]},
        {"metric": "Unclassified_count", "value": class_counts["Unclassified"]},
        {"metric": "motor_linked_candidate_count", "value": sum(int(row.get("motor_linked_candidate") or 0) for row in rows)},
        {"metric": "cytb5_positive_count", "value": sum(int(row.get("cytb5_positive") or 0) for row in rows)},
        {"metric": "dek_positive_count", "value": sum(int(row.get("dek_positive") or 0) for row in rows)},
        {
            "metric": "unresolved_but_specialized_count",
            "value": sum(int(row.get("unresolved_but_specialized") or 0) for row in rows),
        },
        {"metric": "max_target_interest_score", "value": max(int(row.get("target_interest_score") or 0) for row in rows)},
        {"metric": "mean_target_interest_score", "value": round(score_sum / len(rows), 2)},
    ]
    class_distribution = [{"chs_class": class_name, "count": class_counts[class_name]} for class_name in class_counts]
    confidence_distribution = [
        {"class_call_confidence": confidence, "count": count}
        for confidence, count in sorted(confidence_counts.items())
    ]
    top_candidates = []
    for idx, row in enumerate(rows[:top_n], start=1):
        top_candidates.append(
            {
                "rank": idx,
                "sequence_id": row["sequence_id"],
                "chs_class": row["chs_class"],
                "domain_architecture": row["domain_architecture"],
                "target_interest_score": row.get("target_interest_score", 0),
                "class_call_confidence": row.get("class_call_confidence", "unknown"),
                "motor_linked_candidate": row.get("motor_linked_candidate", 0),
                "cytb5_positive": row.get("cytb5_positive", 0),
                "dek_positive": row.get("dek_positive", 0),
                "motor_domain_functional_signature": row.get("motor_domain_functional_signature", ""),
            }
        )
    notes: List[str] = []
    if "LOCAL_CUSTOM" in cs1_sources:
        notes.append(
            "CS1/PF01644 was assayed with a LOCAL_CUSTOM model in this atlas; this improves I/II/III and VI support but is not official Pfam validation."
        )
    if class_counts["Unclassified"]:
        notes.append("Remaining unclassified candidates retain evidence-backed architectures but still do not satisfy a fully supported class rule.")
    if any(confidence != "supported" for confidence in confidence_counts):
        notes.append("Class-call confidence remains conservative; inspect class_call_confidence and class_call_note for withheld or provisional cases.")
    return {
        "species_summary": summary_row,
        "class_distribution": class_distribution,
        "confidence_distribution": confidence_distribution,
        "top_candidates": top_candidates,
        "notes": notes,
    }


def fetch_clade_species_summary_rows(db: AtlasDatabase, specialised: Optional[str] = None) -> List[Dict[str, Any]]:
    sql = """
        SELECT s.species_name AS species,
               COUNT(*) AS candidate_count,
               SUM(CASE WHEN p.chs_class = 'I/II/III' THEN 1 ELSE 0 END) AS I_II_III_count,
               SUM(CASE WHEN p.chs_class = 'IV' THEN 1 ELSE 0 END) AS IV_count,
               SUM(CASE WHEN p.chs_class = 'V/VII' THEN 1 ELSE 0 END) AS V_VII_count,
               SUM(CASE WHEN p.chs_class = 'V/VII-like' THEN 1 ELSE 0 END) AS V_VII_like_count,
               SUM(CASE WHEN p.chs_class = 'VI' THEN 1 ELSE 0 END) AS VI_count,
               SUM(CASE WHEN p.chs_class = 'Unclassified' THEN 1 ELSE 0 END) AS Unclassified_count,
               SUM(p.motor_linked_candidate) AS motor_linked_candidate_count,
               SUM(p.mmd_positive) AS mmd_positive_count,
               SUM(p.cytb5_positive) AS cytb5_positive_count,
               SUM(p.dek_positive) AS dek_positive_count,
               SUM(p.unresolved_but_specialized) AS unresolved_but_specialized_count,
               MAX(p.target_interest_score) AS max_target_interest_score,
               ROUND(AVG(p.target_interest_score), 2) AS mean_target_interest_score
        FROM proteins p
        JOIN species s ON s.species_id = p.species_id
        WHERE p.is_chs_candidate = 1
    """
    params: List[Any] = []
    if specialised:
        sql += f" AND {SPECIALISED_FILTERS[specialised]}"
    sql += """
        GROUP BY s.species_name
        ORDER BY candidate_count DESC, max_target_interest_score DESC, s.species_name
    """
    return [dict(row) for row in db.fetch_rows(sql, params)]


def print_tsv_section(name: str, columns: Sequence[str], rows: Sequence[Dict[str, Any]]) -> None:
    sys.stdout.write(f"# {name}\n")
    sys.stdout.write("\t".join(columns) + "\n")
    for row in rows:
        sys.stdout.write("\t".join(serialize_value(row.get(column)) for column in columns) + "\n")


def print_selected_rows(rows: Sequence[Dict[str, Any]], field_specs: Sequence[Tuple[str, str]]) -> None:
    headers = [header for header, _ in field_specs]
    sys.stdout.write("\t".join(headers) + "\n")
    for row in rows:
        sys.stdout.write("\t".join(serialize_value(row.get(key)) for _, key in field_specs) + "\n")


def render_species_report_markdown(
    species: str,
    atlas_dir: Path,
    run_record: Optional[Dict[str, Any]],
    summary_payload: Dict[str, Any],
    all_fasta_path: Path,
    motor_fasta_path: Path,
) -> str:
    today = datetime.now(timezone.utc).date().isoformat()
    summary_lookup = {row["metric"]: row["value"] for row in summary_payload["species_summary"]}
    class_lookup = {row["chs_class"]: row["count"] for row in summary_payload["class_distribution"]}
    top_rows = summary_payload["top_candidates"]
    note_lines = summary_payload["notes"] or ["No additional caveats were generated for this species."]
    lines = [
        f"# {species} CHS Report",
        "",
        f"Date: {today}",
        f"Atlas source: `{atlas_dir}`",
    ]
    if run_record:
        lines.extend(
            [
                f"Run ID: `{run_record['run_id']}`",
                f"Pipeline version: `{run_record['pipeline_version']}`",
                f"Threshold mode: `{run_record['threshold_mode']}`",
            ]
        )
    lines.extend(
        [
            "",
            "## Summary",
            "",
            f"- CHS candidates: `{summary_lookup.get('candidate_count', 0)}`",
            "- class distribution:",
            f"  - `I/II/III`: `{class_lookup.get('I/II/III', 0)}`",
            f"  - `IV`: `{class_lookup.get('IV', 0)}`",
            f"  - `V/VII`: `{class_lookup.get('V/VII', 0)}`",
            f"  - `V/VII-like`: `{class_lookup.get('V/VII-like', 0)}`",
            f"  - `VI`: `{class_lookup.get('VI', 0)}`",
            f"  - `Unclassified`: `{class_lookup.get('Unclassified', 0)}`",
            f"- `motor_linked_candidate = 1`: `{summary_lookup.get('motor_linked_candidate_count', 0)}`",
            f"- `cytb5_positive = 1`: `{summary_lookup.get('cytb5_positive_count', 0)}`",
            f"- `dek_positive = 1`: `{summary_lookup.get('dek_positive_count', 0)}`",
            f"- `unresolved_but_specialized = 1`: `{summary_lookup.get('unresolved_but_specialized_count', 0)}`",
            f"- `max_target_interest_score`: `{summary_lookup.get('max_target_interest_score', 0)}`",
            f"- `mean_target_interest_score`: `{summary_lookup.get('mean_target_interest_score', 0)}`",
            "",
            "## Model-Provenance Notes",
            "",
        ]
    )
    for note in note_lines:
        lines.append(f"- {note}")
    lines.extend(
        [
            "- This report reflects the current atlas state only; it should not be described as full official Pfam validation unless all supporting models are official Pfam extractions.",
            "",
            "## Highest-Interest Candidates",
            "",
            "| Rank | Sequence ID | Class | Architecture | Score | Confidence | Motor-linked | Cyt-b5 | DEK | Motor signature |",
            "| --- | --- | --- | --- | ---: | --- | ---: | ---: | ---: | --- |",
        ]
    )
    for row in top_rows:
        lines.append(
            "| {rank} | {sequence_id} | {chs_class} | {domain_architecture} | {target_interest_score} | "
            "{class_call_confidence} | {motor_linked_candidate} | {cytb5_positive} | {dek_positive} | "
            "{motor_domain_functional_signature} |".format(**row)
        )
    lines.extend(
        [
            "",
            "## Exports",
            "",
            f"- all candidates FASTA: `{all_fasta_path}`",
            f"- motor-linked FASTA: `{motor_fasta_path}`",
        ]
    )
    return "\n".join(lines) + "\n"


def query_records(args: argparse.Namespace) -> int:
    db = AtlasDatabase(resolve_db_path(args.out))
    if bool(args.species) == bool(args.clade):
        db.close()
        raise SystemExit("Use either --species or --clade with `chs query`.")

    if args.clade:
        if not args.summary:
            db.close()
            raise SystemExit("Clade-level query currently supports --summary output only.")
        rows = fetch_clade_species_summary_rows(db, args.specialised)
        db.close()
        if args.json:
            json.dump({"clade": args.clade, "species_summary": rows}, sys.stdout, indent=2)
            sys.stdout.write("\n")
            return 0
        columns = [
            "species",
            "candidate_count",
            "I_II_III_count",
            "IV_count",
            "V_VII_count",
            "V_VII_like_count",
            "VI_count",
            "Unclassified_count",
            "motor_linked_candidate_count",
            "mmd_positive_count",
            "cytb5_positive_count",
            "dek_positive_count",
            "unresolved_but_specialized_count",
            "max_target_interest_score",
            "mean_target_interest_score",
        ]
        sys.stdout.write("\t".join(columns) + "\n")
        for row in rows:
            sys.stdout.write("\t".join(serialize_value(row.get(column)) for column in columns) + "\n")
        return 0

    species = require_species_name(db, args.species)
    fetch_top = None if args.summary else args.top
    rows = fetch_species_candidate_rows(
        db,
        species,
        args.specialised,
        top=fetch_top,
        sequence_id=args.sequence_id,
        accession=args.accession,
    )
    db.close()

    if args.summary:
        summary_payload = summarize_species_rows(rows, top_n=args.top or 10)
        if args.json:
            json.dump(summary_payload, sys.stdout, indent=2)
            sys.stdout.write("\n")
            return 0
        print_tsv_section("species_summary", ["metric", "value"], summary_payload["species_summary"])
        print_tsv_section("class_distribution", ["chs_class", "count"], summary_payload["class_distribution"])
        print_tsv_section(
            "confidence_distribution",
            ["class_call_confidence", "count"],
            summary_payload["confidence_distribution"],
        )
        print_tsv_section(
            "top_candidates",
            [
                "rank",
                "sequence_id",
                "chs_class",
                "domain_architecture",
                "target_interest_score",
                "class_call_confidence",
                "motor_linked_candidate",
                "cytb5_positive",
                "dek_positive",
                "motor_domain_functional_signature",
            ],
            summary_payload["top_candidates"],
        )
        if summary_payload["notes"]:
            print_tsv_section("notes", ["note"], [{"note": note} for note in summary_payload["notes"]])
        return 0

    if args.json:
        json.dump(rows, sys.stdout, indent=2)
        sys.stdout.write("\n")
        return 0

    print_selected_rows(rows, parse_output_fields(args.fields, DEFAULT_QUERY_FIELDS))
    return 0


def parse_filter_expression(expression: Optional[str]) -> Tuple[Optional[str], Optional[str]]:
    if not expression:
        return None, None
    if "=" not in expression:
        raise SystemExit("--filter must use key=value syntax")
    key, value = expression.split("=", 1)
    column = FILTER_COLUMN_ALIASES.get(key.strip(), key.strip())
    return column, value.strip()


def export_records(args: argparse.Namespace) -> int:
    if not args.fasta:
        raise SystemExit("Only --fasta export is currently implemented")
    filter_key, filter_value = parse_filter_expression(args.filter)
    db = AtlasDatabase(resolve_db_path(args.out))
    species = require_species_name(db, args.species)
    protein_columns = set(db.table_columns("proteins"))
    sql = """
        SELECT p.sequence_id, p.sequence, p.description
        FROM proteins p
        JOIN species s ON s.species_id = p.species_id
        WHERE p.is_chs_candidate = 1 AND s.species_name = ?
    """
    params: List[Any] = [species]
    if filter_key:
        if filter_key not in protein_columns:
            db.close()
            raise SystemExit(f"Filter column not available in this atlas DB: {filter_key}")
        sql += f" AND p.{filter_key} = ?"
        if filter_value in {"0", "1"}:
            params.append(int(filter_value))
        else:
            params.append(filter_value)
    rows = db.fetch_rows(sql, params)
    db.close()
    for row in rows:
        description = row["description"] or row["sequence_id"]
        sys.stdout.write(f">{row['sequence_id']} {description}\n")
        sequence = row["sequence"]
        for idx in range(0, len(sequence), 60):
            sys.stdout.write(sequence[idx : idx + 60] + "\n")
    return 0


def fetch_species_fasta_records(
    db: AtlasDatabase,
    species: str,
    filter_key: Optional[str] = None,
    filter_value: Optional[str] = None,
) -> List[FastaRecord]:
    species = require_species_name(db, species)
    protein_columns = set(db.table_columns("proteins"))
    sql = """
        SELECT p.sequence_id, p.sequence, p.description
        FROM proteins p
        JOIN species s ON s.species_id = p.species_id
        WHERE p.is_chs_candidate = 1 AND s.species_name = ?
    """
    params: List[Any] = [species]
    if filter_key:
        if filter_key not in protein_columns:
            raise SystemExit(f"Filter column not available in this atlas DB: {filter_key}")
        sql += f" AND p.{filter_key} = ?"
        if filter_value in {"0", "1"}:
            params.append(int(filter_value))
        else:
            params.append(filter_value)
    records: List[FastaRecord] = []
    for row in db.fetch_rows(sql, params):
        description = row["description"] or row["sequence_id"]
        records.append(FastaRecord(id=row["sequence_id"], description=description, seq=row["sequence"]))
    return records


def write_species_report(args: argparse.Namespace) -> int:
    db = AtlasDatabase(resolve_db_path(args.out))
    atlas_dir = resolve_atlas_dir(args.out)
    run_record = fetch_run_record(db)
    species = require_species_name(db, args.species)
    rows = fetch_species_candidate_rows(db, species, None, top=None)
    summary_payload = summarize_species_rows(rows, top_n=args.top)

    export_dir = Path(args.export_dir).resolve() if args.export_dir else atlas_dir
    export_dir.mkdir(parents=True, exist_ok=True)
    species_label = safe_label(species).lower()
    all_fasta_path = export_dir / f"{species_label}_all_candidates.fasta"
    motor_fasta_path = export_dir / f"{species_label}_motor_linked.fasta"
    write_fasta_records(fetch_species_fasta_records(db, species), all_fasta_path)
    write_fasta_records(
        fetch_species_fasta_records(db, species, filter_key="motor_linked_candidate", filter_value="1"),
        motor_fasta_path,
    )
    db.close()

    markdown_path = Path(args.markdown).resolve() if args.markdown else atlas_dir / f"{species_label}_chs_report.md"
    report_text = render_species_report_markdown(
        species=species,
        atlas_dir=atlas_dir,
        run_record=run_record,
        summary_payload=summary_payload,
        all_fasta_path=all_fasta_path,
        motor_fasta_path=motor_fasta_path,
    )
    with open(markdown_path, "w", encoding="utf-8") as handle:
        handle.write(report_text)
    print(markdown_path)
    return 0


def run_mafft_alignment(input_fasta: Path, aligned_fasta: Path) -> Tuple[str, str]:
    mafft_path = discover_mafft_path()
    if not mafft_path:
        raise SystemExit("MAFFT is not available; tree regeneration is blocked.")
    env = mafft_runtime_env(mafft_path)
    proc = subprocess.run(
        [mafft_path, "--auto", str(input_fasta)],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        env=env,
        check=True,
    )
    with open(aligned_fasta, "w", encoding="utf-8") as handle:
        handle.write(proc.stdout)
    version = command_version([mafft_path, "--version"], env=env, ok_returncodes=(0, 1)) or "unknown"
    return mafft_path, version


def run_fasttree_alignment(aligned_fasta: Path, tree_path: Path) -> Tuple[str, str]:
    fasttree_path = discover_fasttree_path()
    if not fasttree_path:
        raise SystemExit("FastTree is not available; tree regeneration is blocked.")
    with open(tree_path, "w", encoding="utf-8") as handle:
        subprocess.run(
            [fasttree_path, "-quiet", str(aligned_fasta)],
            stdout=handle,
            stderr=subprocess.PIPE,
            text=True,
            check=True,
        )
    version = command_version([fasttree_path], ok_returncodes=(0, 1)) or "unknown"
    return fasttree_path, version


def build_phylogeny(args: argparse.Namespace) -> int:
    db = AtlasDatabase(resolve_db_path(args.out))
    atlas_dir = resolve_atlas_dir(args.out)
    run_record = fetch_run_record(db)
    if run_record is None:
        db.close()
        raise SystemExit("No atlas runs are recorded in this database.")

    dest = Path(args.dest).resolve() if args.dest else atlas_dir / f"atlas_phylogeny_{run_record['run_id']}"
    dest.mkdir(parents=True, exist_ok=True)
    raw_dir = dest / "raw_cs2_regions"
    aligned_dir = dest / "aligned_cs2_regions"
    tree_dir = dest / "trees"
    metadata_dir = dest / "tip_metadata"
    for directory in [raw_dir, aligned_dir, tree_dir, metadata_dir]:
        directory.mkdir(parents=True, exist_ok=True)

    if args.classes:
        class_names = list(args.classes)
    else:
        class_rows = db.fetch_rows(
            """
            SELECT DISTINCT chs_class
            FROM proteins
            WHERE is_chs_candidate = 1
            ORDER BY CASE chs_class
                WHEN 'I/II/III' THEN 1
                WHEN 'IV' THEN 2
                WHEN 'V/VII' THEN 3
                WHEN 'V/VII-like' THEN 4
                WHEN 'VI' THEN 5
                WHEN 'Unclassified' THEN 6
                ELSE 7
            END, chs_class
            """
        )
        class_names = [str(row["chs_class"]) for row in class_rows]

    manifest_rows: List[Dict[str, Any]] = []
    mafft_version = None
    fasttree_version = None
    mafft_path = None
    fasttree_path = None
    for chs_class in class_names:
        rows = db.fetch_rows(
            """
            SELECT p.sequence_id, p.sequence, p.domain_architecture, p.class_call_confidence,
                   p.target_interest_score, p.motor_linked_candidate, p.mmd_positive,
                   p.cytb5_positive, p.dek_positive, s.species_name,
                   d.start_coord, d.end_coord
            FROM proteins p
            JOIN species s ON s.species_id = p.species_id
            JOIN domain_hits d ON d.run_id = p.run_id AND d.sequence_id = p.sequence_id
            WHERE p.is_chs_candidate = 1
              AND p.chs_class = ?
              AND d.domain_name = 'CS2'
              AND d.state = ?
            ORDER BY p.sequence_id
            """,
            (chs_class, DOMAIN_PRESENT),
        )
        records: List[FastaRecord] = []
        tip_rows: List[Dict[str, Any]] = []
        for row in rows:
            start = row["start_coord"]
            end = row["end_coord"]
            if not start or not end or start > end or end > len(row["sequence"]):
                continue
            cs2_seq = row["sequence"][start - 1 : end]
            description = f"{row['sequence_id']} [{row['species_name']}]"
            records.append(FastaRecord(id=row["sequence_id"], description=description, seq=cs2_seq))
            tip_rows.append(
                {
                    "sequence_id": row["sequence_id"],
                    "species": row["species_name"],
                    "chs_class": chs_class,
                    "domain_architecture": row["domain_architecture"],
                    "target_interest_score": row["target_interest_score"],
                    "class_call_confidence": row["class_call_confidence"],
                    "motor_linked_candidate": row["motor_linked_candidate"],
                    "mmd_positive": row["mmd_positive"],
                    "cytb5_positive": row["cytb5_positive"],
                    "dek_positive": row["dek_positive"],
                    "cs2_start": start,
                    "cs2_end": end,
                    "cs2_length": len(cs2_seq),
                }
            )
        if len(records) < args.min_sequences:
            manifest_rows.append(
                {
                    "chs_class": chs_class,
                    "sequence_count": len(records),
                    "status": "skipped_too_few_sequences",
                    "raw_fasta": "",
                    "aligned_fasta": "",
                    "tree_file": "",
                    "tip_metadata": "",
                    "region": "CS2",
                    "support_metric": "SH-like local support values",
                }
            )
            continue

        label = safe_label(chs_class).lower()
        raw_fasta = raw_dir / f"{label}_cs2.fasta"
        aligned_fasta = aligned_dir / f"{label}_cs2.aligned.fasta"
        tree_path = tree_dir / f"{label}_cs2.fasttree.nwk"
        tip_metadata = metadata_dir / f"{label}_cs2.tip_metadata.tsv"
        write_fasta_records(records, raw_fasta)
        mafft_path, mafft_version = run_mafft_alignment(raw_fasta, aligned_fasta)
        fasttree_path, fasttree_version = run_fasttree_alignment(aligned_fasta, tree_path)
        AtlasBuilder._write_tsv(tip_metadata, tip_rows)
        manifest_rows.append(
            {
                "chs_class": chs_class,
                "sequence_count": len(records),
                "status": "tree_built",
                "raw_fasta": str(raw_fasta),
                "aligned_fasta": str(aligned_fasta),
                "tree_file": str(tree_path),
                "tip_metadata": str(tip_metadata),
                "region": "CS2",
                "support_metric": "SH-like local support values",
            }
        )

    AtlasBuilder._write_tsv(dest / "phylogeny_manifest.tsv", manifest_rows)
    with open(dest / "phylogeny_metadata.json", "w", encoding="utf-8") as handle:
        json.dump(
            {
                "atlas_run_id": run_record["run_id"],
                "atlas_pipeline_version": run_record["pipeline_version"],
                "atlas_threshold_mode": run_record["threshold_mode"],
                "atlas_dir": str(atlas_dir),
                "phylogeny_output_dir": str(dest),
                "region": "CS2",
                "mafft_path": mafft_path,
                "mafft_version": mafft_version,
                "fasttree_path": fasttree_path,
                "fasttree_version": fasttree_version,
                "support_metric": "FastTree internal node labels are SH-like local support values.",
                "class_manifest": manifest_rows,
            },
            handle,
            indent=2,
            sort_keys=True,
        )
    db.close()
    print(dest)
    return 0


def resolve_phylogeny_dir(atlas_dir: Path, explicit_dir: Optional[str] = None) -> Path:
    if explicit_dir:
        phylogeny_dir = Path(explicit_dir).resolve()
        if not phylogeny_dir.is_dir():
            raise SystemExit(f"Phylogeny directory not found: {phylogeny_dir}")
        return phylogeny_dir
    candidates = sorted(
        [path for path in atlas_dir.glob("atlas_phylogeny_*") if path.is_dir()],
        key=lambda path: path.stat().st_mtime,
    )
    if not candidates:
        raise SystemExit(
            f"No atlas-derived phylogeny directory was found under {atlas_dir}. "
            "Run `chs phylogeny --out <atlas_dir>` first."
        )
    return candidates[-1]


def load_phylogeny_manifest_rows(phylogeny_dir: Path) -> List[Dict[str, Any]]:
    manifest_path = phylogeny_dir / "phylogeny_manifest.tsv"
    if not manifest_path.exists():
        raise SystemExit(f"Phylogeny manifest is missing: {manifest_path}")
    with open(manifest_path, "r", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = [dict(row) for row in reader]
    for row in rows:
        tree_file = row.get("tree_file", "")
        row["partition"] = Path(tree_file).name.replace(".fasttree.nwk", "") if tree_file else ""
        row["division"] = class_to_division(str(row.get("chs_class", "")))
    return rows


def load_tip_metadata_rows(tip_metadata_path: Path) -> List[Dict[str, Any]]:
    with open(tip_metadata_path, "r", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return [dict(row) for row in reader]


def render_tree_figure(
    tree_path: Path,
    tip_metadata_path: Path,
    out_path: Path,
    chs_class: str,
    division: str,
    highlight_species: Optional[str] = None,
    highlight_sequence_ids: Optional[Sequence[str]] = None,
    label_mode: str = "auto",
) -> Dict[str, Any]:
    os.environ.setdefault("MPLCONFIGDIR", tempfile.mkdtemp(prefix="chs_mpl_"))
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from Bio import Phylo
    except Exception as exc:
        raise SystemExit(f"Tree rendering requires matplotlib and Bio.Phylo: {exc}") from exc

    tip_rows = load_tip_metadata_rows(tip_metadata_path)
    species_by_id = {str(row["sequence_id"]): str(row.get("species", "")) for row in tip_rows}
    requested_species = highlight_species or ""
    requested_species_lower = requested_species.lower()
    species_tip_ids = {
        sequence_id
        for sequence_id, species in species_by_id.items()
        if requested_species and species.lower() == requested_species_lower
    }
    explicit_ids = {item for item in (highlight_sequence_ids or []) if item}
    matched_explicit_ids = {item for item in explicit_ids if item in species_by_id}
    highlight_ids = species_tip_ids | matched_explicit_ids

    resolved_label_mode = label_mode
    if resolved_label_mode == "auto":
        resolved_label_mode = "sequence_id" if (requested_species or explicit_ids or len(tip_rows) <= 80) else "none"
    if resolved_label_mode == "species" and explicit_ids:
        resolved_label_mode = "sequence_id"

    def label_func(clade: Any) -> Optional[str]:
        if not getattr(clade, "is_terminal", lambda: False)():
            return None
        sequence_id = str(clade.name or "")
        if resolved_label_mode == "none":
            return None
        if resolved_label_mode == "species":
            return species_by_id.get(sequence_id, sequence_id)
        return sequence_id

    tree = Phylo.read(str(tree_path), "newick")
    try:
        tree.root_at_midpoint()
    except Exception:
        pass

    terminal_count = len(tree.get_terminals())
    figure_height = max(8.0, min(60.0, 4.0 + terminal_count * 0.18))
    figure_width = 20.0 if terminal_count > 40 else 16.0
    fig = plt.figure(figsize=(figure_width, figure_height), dpi=200)
    ax = fig.add_subplot(1, 1, 1)
    Phylo.draw(tree, axes=ax, do_show=False, label_func=label_func, show_confidence=False)

    species_label_text = highlight_species if highlight_species else ""
    for text in ax.texts:
        label = text.get_text().strip()
        should_highlight = False
        if resolved_label_mode == "sequence_id" and label in highlight_ids:
            should_highlight = True
        elif resolved_label_mode == "species" and species_label_text and label == species_label_text:
            should_highlight = True
        if should_highlight:
            text.set_color("#C62828")
            text.set_fontweight("bold")
            text.set_bbox(dict(facecolor="#FFE0B2", edgecolor="#C62828", boxstyle="round,pad=0.2"))

    title = f"Division {division or 'NA'} ({chs_class}) CS2 Tree"
    ax.set_title(
        f"{title}\nFastTree SH-like local support values; midpoint-rooted for display only",
        fontsize=16,
        pad=20,
    )

    note_lines: List[str] = []
    if highlight_species:
        if species_tip_ids:
            note_lines.append(f"{highlight_species} tips highlighted: {len(species_tip_ids)}")
        else:
            note_lines.append(f"{highlight_species} is absent from this partition; tree rendered without highlight.")
    if explicit_ids:
        missing_ids = sorted(explicit_ids - matched_explicit_ids)
        if matched_explicit_ids:
            note_lines.append(f"Sequence IDs highlighted: {len(matched_explicit_ids)}")
        if missing_ids:
            note_lines.append(f"Requested sequence IDs absent from this partition: {', '.join(missing_ids)}")
    if not note_lines:
        note_lines.append("No explicit highlight target was requested.")
    ax.text(
        0.01,
        1.01,
        " ".join(note_lines),
        transform=ax.transAxes,
        fontsize=11,
        color="#6D4C41" if not highlight_ids else "#C62828",
        ha="left",
        va="bottom",
    )
    plt.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)

    return {
        "partition": tree_path.name.replace(".fasttree.nwk", ""),
        "chs_class": chs_class,
        "division": division,
        "requested_species": highlight_species or "",
        "requested_sequence_ids": ",".join(sorted(explicit_ids)),
        "highlighted_tip_count": len(highlight_ids),
        "species_tip_count": len(species_tip_ids),
        "output_path": str(out_path),
        "tree_file": str(tree_path),
        "tip_metadata": str(tip_metadata_path),
        "note": " ".join(note_lines),
        "support_metric": "SH-like local support values",
    }


def list_records(args: argparse.Namespace) -> int:
    db = AtlasDatabase(resolve_db_path(args.out))
    species = require_species_name(db, args.species)
    rows = fetch_species_candidate_rows(
        db,
        species,
        specialised=None,
        top=args.top,
        sequence_id=args.sequence_id,
        accession=args.accession,
    )
    db.close()
    if args.json:
        json.dump(rows, sys.stdout, indent=2)
        sys.stdout.write("\n")
        return 0
    print_selected_rows(rows, parse_output_fields(args.fields, DEFAULT_QUERY_FIELDS))
    return 0


def special_records(args: argparse.Namespace) -> int:
    db = AtlasDatabase(resolve_db_path(args.out))
    species = require_species_name(db, args.species)
    rows = fetch_candidate_rows(
        db,
        species=species,
        specialised=args.specialised,
        top=args.top,
        sequence_id=args.sequence_id,
        accession=args.accession,
        special_only=args.specialised is None,
    )
    db.close()
    if args.summary:
        payload = summarize_species_rows(rows, top_n=args.top or 10)
        if args.json:
            json.dump(payload, sys.stdout, indent=2)
            sys.stdout.write("\n")
            return 0
        print_tsv_section("species_summary", ["metric", "value"], payload["species_summary"])
        print_tsv_section("class_distribution", ["chs_class", "count"], payload["class_distribution"])
        print_tsv_section("top_candidates", ["rank", "sequence_id", "chs_class", "domain_architecture", "target_interest_score", "class_call_confidence", "motor_linked_candidate", "cytb5_positive", "dek_positive", "motor_domain_functional_signature"], payload["top_candidates"])
        if payload["notes"]:
            print_tsv_section("notes", ["note"], [{"note": note} for note in payload["notes"]])
        return 0
    if args.json:
        json.dump(rows, sys.stdout, indent=2)
        sys.stdout.write("\n")
        return 0
    print_selected_rows(rows, parse_output_fields(args.fields, SPECIAL_DEFAULT_FIELDS))
    return 0


def where_species(args: argparse.Namespace) -> int:
    db = AtlasDatabase(resolve_db_path(args.out))
    species = require_species_name(db, args.species)
    atlas_dir = resolve_atlas_dir(args.out)
    db.close()

    phylogeny_dir = resolve_phylogeny_dir(atlas_dir, args.phylogeny_dir)
    rows: List[Dict[str, Any]] = []
    for manifest_row in load_phylogeny_manifest_rows(phylogeny_dir):
        if manifest_row.get("status") != "tree_built":
            continue
        tip_path = Path(str(manifest_row["tip_metadata"]))
        tip_rows = load_tip_metadata_rows(tip_path)
        match_count = sum(1 for row in tip_rows if str(row.get("species", "")).lower() == species.lower())
        if match_count:
            rows.append(
                {
                    "species": species,
                    "division": manifest_row.get("division", ""),
                    "chs_class": manifest_row.get("chs_class", ""),
                    "partition": manifest_row.get("partition", ""),
                    "species_tip_count": match_count,
                    "tree_file": manifest_row.get("tree_file", ""),
                    "tip_metadata": manifest_row.get("tip_metadata", ""),
                }
            )
    if args.json:
        json.dump(rows, sys.stdout, indent=2)
        sys.stdout.write("\n")
        return 0
    if not rows:
        print_tsv_section("partitions", ["species", "division", "chs_class", "partition", "species_tip_count", "tree_file", "tip_metadata"], [])
        print_tsv_section("notes", ["note"], [{"note": f"{species} has no tips in the current atlas-derived phylogeny partitions."}])
        return 0
    print_selected_rows(
        rows,
        [
            ("species", "species"),
            ("division", "division"),
            ("chs_class", "chs_class"),
            ("partition", "partition"),
            ("species_tip_count", "species_tip_count"),
            ("tree_file", "tree_file"),
            ("tip_metadata", "tip_metadata"),
        ],
    )
    return 0


def render_tree_command(args: argparse.Namespace) -> int:
    atlas_dir = resolve_atlas_dir(args.atlas)
    phylogeny_dir = resolve_phylogeny_dir(atlas_dir, args.phylogeny_dir)
    manifest_rows = [row for row in load_phylogeny_manifest_rows(phylogeny_dir) if row.get("status") == "tree_built"]
    manifest_by_partition = {str(row["partition"]): row for row in manifest_rows if row.get("partition")}

    db = AtlasDatabase(resolve_db_path(args.atlas))
    highlight_species = args.highlight_species or args.species
    if highlight_species:
        highlight_species = require_species_name(db, highlight_species)
    db.close()

    if args.partition:
        partitions = [canonical_partition_name(args.partition)]
    elif args.division:
        division = str(args.division)
        if division not in DIVISION_TO_PARTITIONS:
            raise SystemExit(f"Unsupported division: {args.division}")
        partitions = list(DIVISION_TO_PARTITIONS[division])
    elif args.all_partitions:
        partitions = [row["partition"] for row in manifest_rows]
    else:
        raise SystemExit("Specify --partition, --division, or --all-partitions.")

    requested_ids = [item.strip() for item in (args.highlight_sequence_id or []) if item.strip()]
    format_name = args.format.lower()
    if format_name not in {"png", "svg", "pdf"}:
        raise SystemExit("Tree format must be one of: png, svg, pdf")

    output_target = Path(args.out).resolve() if args.out else None
    multi_render = len(partitions) > 1 or args.all_partitions
    render_rows: List[Dict[str, Any]] = []
    for partition in partitions:
        if partition not in manifest_by_partition:
            raise SystemExit(f"Partition not found in phylogeny manifest: {partition}")
        manifest_row = manifest_by_partition[partition]
        tree_path = Path(str(manifest_row["tree_file"]))
        tip_metadata_path = Path(str(manifest_row["tip_metadata"]))
        if output_target:
            if multi_render or output_target.suffix == "":
                base_dir = output_target if output_target.suffix == "" else output_target.parent
                out_path = base_dir / f"{partition}.{format_name}"
            else:
                out_path = output_target
        else:
            render_root = phylogeny_dir / "tree_renders"
            highlight_label = safe_label(highlight_species or "tree").lower()
            out_path = render_root / f"{partition}_{highlight_label}.{format_name}"
        render_rows.append(
            render_tree_figure(
                tree_path=tree_path,
                tip_metadata_path=tip_metadata_path,
                out_path=out_path,
                chs_class=str(manifest_row.get("chs_class", "")),
                division=str(manifest_row.get("division", "")),
                highlight_species=highlight_species,
                highlight_sequence_ids=requested_ids,
                label_mode=args.label_mode,
            )
        )

    if args.json:
        json.dump(render_rows, sys.stdout, indent=2)
        sys.stdout.write("\n")
        return 0
    print_selected_rows(
        render_rows,
        [
            ("partition", "partition"),
            ("division", "division"),
            ("chs_class", "chs_class"),
            ("requested_species", "requested_species"),
            ("highlighted_tip_count", "highlighted_tip_count"),
            ("species_tip_count", "species_tip_count"),
            ("note", "note"),
            ("output_path", "output_path"),
        ],
    )
    return 0


def map_summary(args: argparse.Namespace) -> int:
    db = AtlasDatabase(resolve_db_path(args.out))
    protein_columns = set(db.table_columns("proteins"))

    def sum_or_zero(column_name: str, alias: str) -> str:
        if column_name in protein_columns:
            return f"SUM(p.{column_name}) AS {alias}"
        return f"0 AS {alias}"

    if args.group_by == "species":
        sql = """
            SELECT s.species_name AS species,
                   COUNT(*) AS sequence_count,
                   SUM(CASE WHEN p.chs_class = 'I/II/III' THEN 1 ELSE 0 END) AS I_II_III_count,
                   SUM(CASE WHEN p.chs_class = 'IV' THEN 1 ELSE 0 END) AS IV_count,
                   SUM(CASE WHEN p.chs_class = 'V/VII' THEN 1 ELSE 0 END) AS V_VII_count,
                   SUM(CASE WHEN p.chs_class = 'V/VII-like' THEN 1 ELSE 0 END) AS V_VII_like_count,
                   SUM(CASE WHEN p.chs_class = 'VI' THEN 1 ELSE 0 END) AS VI_count,
                   SUM(CASE WHEN p.chs_class = 'Unclassified' THEN 1 ELSE 0 END) AS Unclassified_count,
                   SUM(p.motor_linked_candidate) AS motor_linked_count,
                   {mmd_positive_count},
                   {cytb5_positive_count},
                   {dek_positive_count},
                   {likely_class_iv_count},
                   {likely_class_v_vii_count},
                   {unresolved_but_specialized_count},
                   {max_target_interest_score},
                   {mean_target_interest_score}
            FROM proteins p
            JOIN species s ON s.species_id = p.species_id
            WHERE p.is_chs_candidate = 1
            GROUP BY s.species_name
            ORDER BY sequence_count DESC, max_target_interest_score DESC, s.species_name
        """.format(
            mmd_positive_count=sum_or_zero("mmd_positive", "mmd_positive_count"),
            cytb5_positive_count=sum_or_zero("cytb5_positive", "cytb5_positive_count"),
            dek_positive_count=sum_or_zero("dek_positive", "dek_positive_count"),
            likely_class_iv_count=sum_or_zero("likely_class_iv", "likely_class_iv_count"),
            likely_class_v_vii_count=sum_or_zero("likely_class_v_vii", "likely_class_v_vii_count"),
            unresolved_but_specialized_count=sum_or_zero("unresolved_but_specialized", "unresolved_but_specialized_count"),
            max_target_interest_score=(
                "MAX(p.target_interest_score) AS max_target_interest_score"
                if "target_interest_score" in protein_columns
                else "0 AS max_target_interest_score"
            ),
            mean_target_interest_score=(
                "ROUND(AVG(p.target_interest_score), 2) AS mean_target_interest_score"
                if "target_interest_score" in protein_columns
                else "0 AS mean_target_interest_score"
            ),
        )
    else:
        sql = """
            SELECT s.species_name AS species,
                   p.chs_class,
                   p.domain_architecture,
                   COUNT(*) AS sequence_count,
                   SUM(p.motor_linked_candidate) AS motor_linked_count,
                   {mmd_positive_count},
                   {cytb5_positive_count},
                   {dek_positive_count},
                   {likely_class_iv_count},
                   {likely_class_v_vii_count},
                   {unresolved_but_specialized_count},
                   {max_target_interest_score},
                   {mean_target_interest_score}
            FROM proteins p
            JOIN species s ON s.species_id = p.species_id
            WHERE p.is_chs_candidate = 1
            GROUP BY s.species_name, p.chs_class, p.domain_architecture
            ORDER BY s.species_name, sequence_count DESC, p.chs_class
        """.format(
            mmd_positive_count=sum_or_zero("mmd_positive", "mmd_positive_count"),
            cytb5_positive_count=sum_or_zero("cytb5_positive", "cytb5_positive_count"),
            dek_positive_count=sum_or_zero("dek_positive", "dek_positive_count"),
            likely_class_iv_count=sum_or_zero("likely_class_iv", "likely_class_iv_count"),
            likely_class_v_vii_count=sum_or_zero("likely_class_v_vii", "likely_class_v_vii_count"),
            unresolved_but_specialized_count=sum_or_zero("unresolved_but_specialized", "unresolved_but_specialized_count"),
            max_target_interest_score=(
                "MAX(p.target_interest_score) AS max_target_interest_score"
                if "target_interest_score" in protein_columns
                else "0 AS max_target_interest_score"
            ),
            mean_target_interest_score=(
                "ROUND(AVG(p.target_interest_score), 2) AS mean_target_interest_score"
                if "target_interest_score" in protein_columns
                else "0 AS mean_target_interest_score"
            ),
        )
    rows = [dict(row) for row in db.fetch_rows(sql)]
    db.close()
    if args.summary:
        if args.group_by == "species":
            columns = [
                "species",
                "sequence_count",
                "I_II_III_count",
                "IV_count",
                "V_VII_count",
                "V_VII_like_count",
                "VI_count",
                "Unclassified_count",
                "motor_linked_count",
                "mmd_positive_count",
                "cytb5_positive_count",
                "dek_positive_count",
                "likely_class_iv_count",
                "likely_class_v_vii_count",
                "unresolved_but_specialized_count",
                "max_target_interest_score",
                "mean_target_interest_score",
            ]
        else:
            columns = [
                "species",
                "chs_class",
                "domain_architecture",
                "sequence_count",
                "motor_linked_count",
                "mmd_positive_count",
                "cytb5_positive_count",
                "dek_positive_count",
                "likely_class_iv_count",
                "likely_class_v_vii_count",
                "unresolved_but_specialized_count",
                "max_target_interest_score",
                "mean_target_interest_score",
            ]
        sys.stdout.write("\t".join(columns) + "\n")
        for row in rows:
            sys.stdout.write("\t".join(serialize_value(row.get(column)) for column in columns) + "\n")
    else:
        json.dump(rows, sys.stdout, indent=2)
        sys.stdout.write("\n")
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Build and query a provenance-rich local CHS atlas")
    subparsers = parser.add_subparsers(dest="command", required=True)

    build_parser_cmd = subparsers.add_parser("build", help="Build an atlas DB from a local proteome or taxon")
    build_parser_cmd.add_argument("--taxon", help="Taxon name used for species labeling or future NCBI download mode")
    build_parser_cmd.add_argument("--proteome", help="Local protein FASTA file")
    build_parser_cmd.add_argument("--out", default="atlas_db", help="Output directory for SQLite DB and exports")
    build_parser_cmd.add_argument("--hmm-dir", default="pfam_hmms", help="Directory containing canonical Pfam HMM assets")
    build_parser_cmd.add_argument("--evalue", type=float, default=1e-5, help="Fallback conservative E-value threshold")
    build_parser_cmd.add_argument("--min-length", type=int, default=700, help="Minimum aa length for motif-only candidate retention")
    build_parser_cmd.add_argument("--refseq", action="store_true", help="Reserved for future NCBI Datasets mode")
    build_parser_cmd.add_argument("--genbank", action="store_true", help="Reserved for future NCBI Datasets mode")
    build_parser_cmd.set_defaults(func=lambda args: AtlasBuilder(args).build())

    query_parser = subparsers.add_parser("query", help="Query CHS candidates by species or summarise the atlas by clade label")
    query_parser.add_argument("--species", help="Species name in the atlas DB (case-insensitive)")
    query_parser.add_argument("--clade", help="DB-local clade label for summary output")
    query_parser.add_argument(
        "--specialised",
        choices=[
            "motor_linked",
            "myosin",
            "cytb5_positive",
            "dek_positive",
            "cs2_core_positive",
            "likely_class_iv",
            "likely_class_v_vii",
            "unresolved_but_specialized",
        ],
        help="Optional specialised filter",
    )
    query_parser.add_argument("--fields", help="Comma-separated output fields for detailed row output")
    query_parser.add_argument("--sequence-id", help="Optional exact sequence ID filter")
    query_parser.add_argument("--accession", help="Optional accession or base accession filter")
    query_parser.add_argument("--summary", action="store_true", help="Print a concise species summary plus top candidates")
    query_parser.add_argument("--top", type=int, help="Limit returned rows or top candidates")
    query_parser.add_argument("--json", action="store_true", help="Return JSON output")
    query_parser.add_argument("--out", default="atlas_db", help="Atlas DB directory or atlas.sqlite path")
    query_parser.set_defaults(func=query_records)

    list_parser = subparsers.add_parser("list", help="List CHS candidates for a species")
    list_parser.add_argument("--species", required=True, help="Species name in the atlas DB (case-insensitive)")
    list_parser.add_argument("--fields", help="Comma-separated output fields")
    list_parser.add_argument("--sequence-id", help="Optional exact sequence ID filter")
    list_parser.add_argument("--accession", help="Optional accession or base accession filter")
    list_parser.add_argument("--top", type=int, help="Limit returned rows")
    list_parser.add_argument("--json", action="store_true", help="Return JSON output")
    list_parser.add_argument("--out", default="atlas_db", help="Atlas DB directory or atlas.sqlite path")
    list_parser.set_defaults(func=list_records)

    special_parser = subparsers.add_parser("special", help="List specialised CHS candidates for a species")
    special_parser.add_argument("--species", required=True, help="Species name in the atlas DB (case-insensitive)")
    special_parser.add_argument(
        "--specialised",
        choices=[
            "motor_linked",
            "myosin",
            "cytb5_positive",
            "dek_positive",
            "cs2_core_positive",
            "likely_class_iv",
            "likely_class_v_vii",
            "unresolved_but_specialized",
        ],
        help="Optional specialised filter; default is all specialised candidates",
    )
    special_parser.add_argument("--fields", help="Comma-separated output fields")
    special_parser.add_argument("--sequence-id", help="Optional exact sequence ID filter")
    special_parser.add_argument("--accession", help="Optional accession or base accession filter")
    special_parser.add_argument("--summary", action="store_true", help="Print a species summary plus top specialised candidates")
    special_parser.add_argument("--top", type=int, help="Limit returned rows or top candidates")
    special_parser.add_argument("--json", action="store_true", help="Return JSON output")
    special_parser.add_argument("--out", default="atlas_db", help="Atlas DB directory or atlas.sqlite path")
    special_parser.set_defaults(func=special_records)

    where_parser = subparsers.add_parser("where", help="Show which atlas-derived tree partitions contain a species")
    where_parser.add_argument("--species", required=True, help="Species name in the atlas DB (case-insensitive)")
    where_parser.add_argument("--phylogeny-dir", help="Optional explicit atlas-derived phylogeny directory")
    where_parser.add_argument("--json", action="store_true", help="Return JSON output")
    where_parser.add_argument("--out", default="atlas_db", help="Atlas DB directory or atlas.sqlite path")
    where_parser.set_defaults(func=where_species)

    export_parser = subparsers.add_parser("export", help="Export CHS candidate sequences")
    export_parser.add_argument("--species", required=True, help="Species name in the atlas DB (case-insensitive)")
    export_parser.add_argument("--fasta", action="store_true", help="Export FASTA")
    export_parser.add_argument("--filter", help="Simple key=value filter expression")
    export_parser.add_argument("--out", default="atlas_db", help="Atlas DB directory or atlas.sqlite path")
    export_parser.set_defaults(func=export_records)

    report_parser = subparsers.add_parser("report", help="Write a Markdown CHS report for a species")
    report_parser.add_argument("--species", required=True, help="Species name in the atlas DB (case-insensitive)")
    report_parser.add_argument("--markdown", help="Output Markdown path")
    report_parser.add_argument("--export-dir", help="Directory for report-linked FASTA exports")
    report_parser.add_argument("--top", type=int, default=10, help="Number of top candidates to include")
    report_parser.add_argument("--out", default="atlas_db", help="Atlas DB directory or atlas.sqlite path")
    report_parser.set_defaults(func=write_species_report)

    map_parser = subparsers.add_parser("map", help="Summarise CHS architectures in the local atlas DB")
    map_parser.add_argument("--clade", help="Reserved label for the queried clade; current summary is DB-local")
    map_parser.add_argument("--group-by", choices=["species", "species_class_architecture"], default="species_class_architecture")
    map_parser.add_argument("--summary", action="store_true", help="Print TSV summary")
    map_parser.add_argument("--out", default="atlas_db", help="Atlas DB directory or atlas.sqlite path")
    map_parser.set_defaults(func=map_summary)

    phylogeny_parser = subparsers.add_parser("phylogeny", help="Build atlas-derived CS2 alignments and FastTree trees")
    phylogeny_parser.add_argument("--classes", nargs="*", help="Optional explicit class list")
    phylogeny_parser.add_argument("--dest", help="Output directory for alignments, trees, and metadata")
    phylogeny_parser.add_argument("--min-sequences", type=int, default=3, help="Minimum sequences required per class")
    phylogeny_parser.add_argument("--out", default="atlas_db", help="Atlas DB directory or atlas.sqlite path")
    phylogeny_parser.set_defaults(func=build_phylogeny)

    tree_parser = subparsers.add_parser("tree", help="Render atlas-derived trees with species-aware highlighting")
    tree_parser.add_argument("--division", help="Division number to render (for example: 3)")
    tree_parser.add_argument("--partition", help="Partition label such as vi_cs2")
    tree_parser.add_argument("--species", help="Species name to highlight across one or more partitions")
    tree_parser.add_argument("--highlight-species", help="Explicit species name to highlight")
    tree_parser.add_argument("--highlight-sequence-id", action="append", help="Exact sequence ID to highlight; repeat as needed")
    tree_parser.add_argument("--all-partitions", action="store_true", help="Render all atlas-derived partitions")
    tree_parser.add_argument("--label-mode", choices=["auto", "sequence_id", "species", "none"], default="auto")
    tree_parser.add_argument("--format", default="png", help="Output format: png, svg, or pdf")
    tree_parser.add_argument("--phylogeny-dir", help="Optional explicit atlas-derived phylogeny directory")
    tree_parser.add_argument("--atlas", default="atlas_db", help="Atlas DB directory or atlas.sqlite path")
    tree_parser.add_argument("--out", help="Output image path or directory for rendered trees")
    tree_parser.add_argument("--json", action="store_true", help="Return JSON output")
    tree_parser.set_defaults(func=render_tree_command)

    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
