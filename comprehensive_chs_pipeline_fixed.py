#!/usr/bin/env python3
"""
Comprehensive Chytrid CHS Analysis Pipeline - FIXED DOMAIN DETECTION
Fixed critical CS1 domain detection issue and enhanced classification
"""

import os
import sys
import argparse
import subprocess
import tempfile
import shutil
from pathlib import Path
from dataclasses import dataclass
import pandas as pd
from collections import defaultdict, Counter
import re
from datetime import datetime
import numpy as np

try:
    from Bio import SeqIO
    from Bio.SeqRecord import SeqRecord
    from Bio.Seq import Seq
    BIOPYTHON_AVAILABLE = True
except Exception:
    BIOPYTHON_AVAILABLE = False

    @dataclass
    class _SimpleSeqRecord:
        seq: str
        id: str
        description: str

    def Seq(sequence):
        return str(sequence)

    def SeqRecord(seq, id, description=""):
        header = description or id
        if description and not description.startswith(id):
            header = f"{id} {description}"
        return _SimpleSeqRecord(seq=str(seq), id=id, description=header)

    def _parse_fasta_records(path):
        records = []
        header = None
        sequence_chunks = []
        with open(path, 'r', encoding='utf-8', errors='ignore') as handle:
            for raw_line in handle:
                line = raw_line.strip()
                if not line:
                    continue
                if line.startswith('>'):
                    if header is not None:
                        seq = ''.join(sequence_chunks).replace(' ', '')
                        if seq:
                            seq_id = header.split()[0]
                            records.append(_SimpleSeqRecord(seq=seq, id=seq_id, description=header))
                    header = line[1:].strip()
                    sequence_chunks = []
                else:
                    sequence_chunks.append(line)
        if header is not None:
            seq = ''.join(sequence_chunks).replace(' ', '')
            if seq:
                seq_id = header.split()[0]
                records.append(_SimpleSeqRecord(seq=seq, id=seq_id, description=header))
        return records

    class _SeqIOCompat:
        @staticmethod
        def parse(path, file_format):
            if file_format != 'fasta':
                raise ValueError("Fallback SeqIO compatibility supports only FASTA")
            return _parse_fasta_records(path)

        @staticmethod
        def write(records, handle, file_format):
            if file_format != 'fasta':
                raise ValueError("Fallback SeqIO compatibility supports only FASTA")
            count = 0
            for record in records:
                header = record.description or record.id
                handle.write(f">{header}\n")
                sequence = str(record.seq)
                for i in range(0, len(sequence), 60):
                    handle.write(sequence[i:i + 60] + "\n")
                count += 1
            return count

    SeqIO = _SeqIOCompat()


def discover_repo_command_path(command_name, repo_root):
    candidates = []
    env_var = os.environ.get(f"{command_name.upper()}_BIN")
    if env_var:
        candidates.append(Path(env_var).expanduser())

    hmmer_bin_dir = os.environ.get("HMMER_BIN_DIR")
    if hmmer_bin_dir and command_name.startswith("hmm"):
        candidates.append(Path(hmmer_bin_dir).expanduser() / command_name)

    candidates.append(Path(repo_root) / "hmmer_bin" / command_name)

    which_path = shutil.which(command_name)
    if which_path:
        candidates.append(Path(which_path))

    conda_pkg_root = Path("/opt/anaconda3/pkgs")
    if command_name.startswith("hmm") and conda_pkg_root.exists():
        candidates.extend(sorted(conda_pkg_root.glob(f"hmmer-*/bin/{command_name}")))

    seen = set()
    for candidate in candidates:
        candidate_str = str(candidate)
        if candidate_str in seen:
            continue
        seen.add(candidate_str)
        if not candidate.exists() or not os.access(candidate, os.X_OK):
            continue
        try:
            subprocess.run([str(candidate), "-h"], capture_output=True, text=True, check=True, timeout=15)
            return str(candidate)
        except Exception:
            continue
    return None

class CHSPipelineFixed:
    def __init__(self, input_fasta, output_dir="chs_analysis_output",
                 hmm_dir=".", allow_legacy_heuristics=False):
        self.repo_root = Path(__file__).resolve().parent
        self.input_fasta = input_fasta
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(exist_ok=True)
        self.hmm_dir = Path(hmm_dir)
        self.allow_legacy_heuristics = allow_legacy_heuristics
        self.hmmscan_bin = discover_repo_command_path('hmmscan', self.repo_root)
        self.hmmsearch_bin = discover_repo_command_path('hmmsearch', self.repo_root)
        self.hmmfetch_bin = discover_repo_command_path('hmmfetch', self.repo_root)

        # Create subdirectories
        (self.output_dir / "phase1_qc").mkdir(exist_ok=True)
        (self.output_dir / "phase2_isoforms").mkdir(exist_ok=True)
        (self.output_dir / "phase3_domains").mkdir(exist_ok=True)
        (self.output_dir / "phase4_trees").mkdir(exist_ok=True)

        # Initialize tracking variables
        self.stats = defaultdict(int)
        self.rejected_sequences = []
        self.metadata = []
        self._logged_backend_messages = set()

        print(f"🧬 Comprehensive Chytrid CHS Analysis Pipeline - FIXED DOMAIN DETECTION")
        print(f"Input: {input_fasta}")
        print(f"Output: {output_dir}/")
        print("="*75)

        # Define HMM profiles with fixed CS1 domain
        self.hmm_profiles = {
            'CS1N': 'pfam08407.hmm',     # CS1N domain (already working)
            'CS1': 'pfam01644.hmm',      # *** CRITICAL FIX *** CS1 domain (was missing!)
            'CS2': 'pfam03142.hmm',      # CS2 domain (working)
            'MMD': 'pfam00063.hmm',      # Myosin head domain (PF00063) - FIXED
            'DEK': 'pfam08766.hmm',      # DEK C-terminal domain (PF08766) - FIXED
            'Cyt-b5': 'pfam00173.hmm'   # Cytochrome b5 domain
        }

    def log(self, message):
        """Log with timestamp"""
        timestamp = datetime.now().strftime("%H:%M:%S")
        print(f"[{timestamp}] {message}")

    def phase1_quality_control(self):
        """Phase 1: Comprehensive Quality Control"""
        self.log("🔍 Phase 1: Comprehensive Quality Control")

        # Read input sequences
        input_sequences = list(SeqIO.parse(self.input_fasta, 'fasta'))
        self.stats['total_input'] = len(input_sequences)
        self.log(f"Loaded {self.stats['total_input']} sequences")

        # Step 1: Length filtering (≥700 aa for full-length proteins)
        self.log("Step 1.1: Length filtering (≥700 aa)")
        length_passed = []
        for record in input_sequences:
            if len(record.seq) >= 700:
                length_passed.append(record)
            else:
                self.rejected_sequences.append({
                    'seq_id': record.id,
                    'reason': 'length_filter',
                    'details': f'Length {len(record.seq)} < 700 aa',
                    'sequence': str(record.seq)
                })

        self.stats['length_passed'] = len(length_passed)
        self.stats['length_rejected'] = self.stats['total_input'] - self.stats['length_passed']
        self.log(f"  ✅ {self.stats['length_passed']} sequences passed length filter")
        self.log(f"  ❌ {self.stats['length_rejected']} sequences rejected (too short)")

        # Save length-filtered sequences
        length_filtered_file = self.output_dir / "phase1_qc" / "length_filtered.fasta"
        with open(length_filtered_file, 'w') as f:
            SeqIO.write(length_passed, f, 'fasta')

        # Step 2: CS2 detection (primary CHS domain)
        self.log("Step 1.2: CS2 domain detection")
        cs2_sequences = self._detect_cs2_domain(length_passed)

        if cs2_sequences is None:
            self.log("❌ CS2 detection failed")
            return False

        # Save CS2-positive sequences
        self.cs2_sequences_file = self.output_dir / "phase1_qc" / "cs2_positive.fasta"
        with open(self.cs2_sequences_file, 'w') as f:
            SeqIO.write(cs2_sequences, f, 'fasta')

        # Save rejected sequences
        self._save_rejected_sequences()

        # Generate QC report
        self._generate_qc_report()

        self.log(f"📊 Phase 1 complete: {self.stats['cs2_passed']} sequences ready for analysis")
        return True

    def _detect_cs2_domain(self, sequences):
        """Enhanced CS2 detection with fallback methods"""
        # Try with HMM profile first
        cs2_hmm = self.hmm_dir / "pfam03142.hmm"  # CS2 domain profile

        if cs2_hmm.exists() and self.hmmscan_bin:
            return self._hmm_domain_detection(sequences, cs2_hmm, 'CS2')
        if cs2_hmm.exists() and not self.hmmscan_bin:
            self.log("⚠️ CS2 HMM profile found but hmmscan is unavailable, using pattern-based detection")
            return self._pattern_based_cs2_detection(sequences)
        else:
            self.log("⚠️ CS2 HMM profile not found, using pattern-based detection")
            return self._pattern_based_cs2_detection(sequences)

    def _hmm_domain_detection(self, sequences, hmm_file, domain_name):
        """Run HMM-based domain detection"""
        # Create temporary FASTA file
        temp_fasta = self.output_dir / "temp_sequences.fasta"
        with open(temp_fasta, 'w') as f:
            SeqIO.write(sequences, f, 'fasta')

        # Run hmmsearch against the temporary sequence FASTA.
        # This works with single HMM files and does not require hmmpress.
        output_file = self.output_dir / f"{domain_name.lower()}_detection.tblout"
        if not self.hmmsearch_bin:
            self.log(f"❌ hmmsearch unavailable for {domain_name} detection")
            return None

        cmd = [self.hmmsearch_bin, '--tblout', str(output_file), '--noali', '-E', '1e-5', str(hmm_file), str(temp_fasta)]

        try:
            subprocess.run(cmd, capture_output=True, text=True, check=True)
            significant_hits = set()
            if output_file.exists():
                with open(output_file, 'r') as handle:
                    for line in handle:
                        if line.startswith('#') or not line.strip():
                            continue
                        fields = line.strip().split()
                        if len(fields) >= 5:
                            seq_id = fields[0]
                            e_value = float(fields[4])
                            if e_value <= 1e-5:
                                significant_hits.add(seq_id)

            # Filter sequences with significant hits
            positive_sequences = [seq for seq in sequences if seq.id in significant_hits]

            # Clean up
            temp_fasta.unlink()

            self.stats[f'{domain_name.lower()}_passed'] = len(positive_sequences)
            self.stats[f'{domain_name.lower()}_rejected'] = len(sequences) - len(positive_sequences)

            self.log(f"  ✅ {self.stats[f'{domain_name.lower()}_passed']} sequences with {domain_name} domain")
            self.log(f"  ❌ {self.stats[f'{domain_name.lower()}_rejected']} sequences without {domain_name} domain")

            return positive_sequences

        except subprocess.CalledProcessError as e:
            self.log(f"❌ {domain_name} HMM detection failed: {e}")
            return None

    def _pattern_based_cs2_detection(self, sequences):
        """Fallback pattern-based CS2 detection"""
        # Known CS2 patterns from chytrid CHS proteins
        cs2_patterns = [
            r'[FY]G[ATGS][YF]VTG[GS]L[ST]',  # Core CS2 motif 1
            r'DW?LG[GS][GS][VL][LY][YG]',    # Core CS2 motif 2
            r'G[MVIL][ST]R[CS][ILV]H[MKR]',  # Core CS2 motif 3
            r'[RK][QEP][AST][FYL][QG]G[FY]I', # Core CS2 motif 4
        ]

        cs2_sequences = []
        for record in sequences:
            sequence_str = str(record.seq).upper()

            # Check for multiple CS2 patterns
            pattern_matches = sum(1 for pattern in cs2_patterns if re.search(pattern, sequence_str))

            if pattern_matches >= 2:  # Require at least 2 pattern matches
                cs2_sequences.append(record)
            else:
                self.rejected_sequences.append({
                    'seq_id': record.id,
                    'reason': 'no_cs2_domain',
                    'details': f'Insufficient CS2 patterns detected ({pattern_matches}/4)',
                    'sequence': str(record.seq)
                })

        self.stats['cs2_passed'] = len(cs2_sequences)
        self.stats['cs2_rejected'] = len(sequences) - len(cs2_sequences)

        self.log(f"  ✅ {self.stats['cs2_passed']} sequences with CS2 patterns")
        self.log(f"  ❌ {self.stats['cs2_rejected']} sequences without CS2 patterns")

        return cs2_sequences

    def phase2_isoform_detection(self):
        """Phase 2: Isoform Detection & Strain Annotation"""
        self.log("🧬 Phase 2: Isoform Detection & Strain Annotation")

        # Read CS2-positive sequences
        sequences = list(SeqIO.parse(self.cs2_sequences_file, 'fasta'))

        # Step 1: Parse headers for metadata
        self.log("Step 2.1: Parsing sequence headers")
        for record in sequences:
            metadata = self._parse_sequence_header(record.id, record.description)
            metadata['seq_length'] = len(record.seq)
            self.metadata.append(metadata)

        # Convert to DataFrame
        df_metadata = pd.DataFrame(self.metadata)

        # Step 2: Identify potential isoforms
        self.log("Step 2.2: Identifying potential isoforms")
        isoform_groups = self._identify_isoforms(sequences, df_metadata)

        # Step 3: Add strain indicators
        self.log("Step 2.3: Adding strain indicators")
        df_metadata = self._add_strain_indicators(df_metadata, isoform_groups)

        # Save metadata
        metadata_file = self.output_dir / "phase2_isoforms" / "master_metadata_table.csv"
        df_metadata.to_csv(metadata_file, index=False)

        # Save isoform analysis
        isoform_summary = self._generate_isoform_summary(isoform_groups, df_metadata)
        isoform_file = self.output_dir / "phase2_isoforms" / "isoform_analysis_summary.csv"
        isoform_summary.to_csv(isoform_file, index=False)

        self.log(f"📊 Phase 2 complete: Identified {len(isoform_groups)} potential isoform groups")
        self.metadata_df = df_metadata
        return True

    def phase3_domain_classification(self):
        """Phase 3: FIXED Domain Architecture & Classification"""
        self.log("🏗️ Phase 3: FIXED Domain Architecture & Classification")

        # Run COMPLETE domain detection (including CS1!)
        self.log("Step 3.1: FIXED complete domain detection (CS1N + CS1 + CS2 + accessory)")
        domain_results = self._run_enhanced_domain_detection()

        # Apply FIXED classification rules
        self.log("Step 3.2: Applying FIXED classification rules")
        classified_data = self._apply_enhanced_classification_rules(domain_results)

        # Validate against NCBI annotations
        self.log("Step 3.3: Validating against NCBI annotations")
        validation_results = self._validate_domain_detection(classified_data)

        # Merge with metadata
        complete_data = pd.merge(self.metadata_df, classified_data, left_on='seq_id', right_on='sequence_id', how='left')

        # Save comprehensive domain table
        domain_table_file = self.output_dir / "phase3_domains" / "comprehensive_domain_table.csv"
        complete_data.to_csv(domain_table_file, index=False)

        # Save validation report
        validation_file = self.output_dir / "phase3_domains" / "domain_validation_report.txt"
        self._save_validation_report(validation_results, validation_file)

        self.log(f"📊 Phase 3 complete: Classified {len(classified_data)} sequences with FIXED domain detection")
        self.complete_data = complete_data
        return True

    def _run_enhanced_domain_detection(self):
        """FIXED: Enhanced domain detection with HMM-first approach"""
        self.log("🔍 Running ENHANCED domain detection with ALL CHS domains:")
        self.log("   • CS1N domain (pfam08407) - N-terminal chitin synthase")
        self.log("   • CS1 domain (pfam01644) - *** CRITICAL FIX *** Main chitin synthase domain")
        self.log("   • CS2 domain (pfam03142) - C-terminal chitin synthase")
        self.log("   • MMD (PF00063), DEK (PF08766), Cyt-b5 domains - Accessory domains")

        # Check HMM asset availability
        self.log("\n🔍 Checking HMM asset availability:")
        asset_status = self._check_hmm_assets()

        # Load sequences
        sequences = list(SeqIO.parse(self.cs2_sequences_file, 'fasta'))
        self.log(f"Processing {len(sequences)} sequences")

        # Run HMM searches for available domains
        hmm_results = {}
        pattern_domains = []
        skipped_domains = []

        for domain_type in ['CS1N', 'CS1', 'CS2', 'MMD', 'DEK', 'Cyt-b5']:
            if domain_type == 'CS2':
                continue
            if domain_type in asset_status['available']:
                self.log(f"🔬 Running HMMER search for {domain_type}")
                success, result = self._hmm_search_domain(self.cs2_sequences_file, domain_type)
                if success:
                    hmm_results[domain_type] = result
                    self.log(f"   ✅ {len(result)} sequences detected")
                else:
                    self.log(f"❌ HMM search failed for {domain_type}: {result}")
                    hmm_results[domain_type] = set()
            elif domain_type in ['MMD', 'DEK'] and not self.allow_legacy_heuristics:
                skipped_domains.append(domain_type)
            else:
                pattern_domains.append(domain_type)

        # Log detection strategy summary
        if hmm_results:
            self.log(f"\n📋 Detection Strategy Summary:")
            self.log(f"   🔬 HMM-based: {', '.join(hmm_results.keys())}")
        self.log("   ✅ CS2: Inherited from Phase 1 cs2_positive.fasta input")
        if pattern_domains:
            self.log(f"   🧬 Pattern-based: {', '.join(pattern_domains)}")
        if skipped_domains:
            self.log(f"   ⚠️ Skipped (missing HMM, heuristics disabled): {', '.join(skipped_domains)}")
            self.log(f"      ℹ️ Use --allow_legacy_heuristics to enable pattern fallback")

        # Process each sequence
        domain_data = []
        for record in sequences:
            sequence_str = str(record.seq).upper()

            domains = {
                'sequence_id': record.id,
                'CS2': True,
                'CS2_assayed': True,
                'CS2_detection_backend': 'PHASE1_INHERITED'
            }

            # For each domain, use HMM results if available, otherwise fallback
            for domain_type in ['CS1N', 'CS1', 'CS2', 'MMD', 'DEK', 'Cyt-b5']:
                if domain_type == 'CS2':
                    continue
                if domain_type in hmm_results:
                    # Use HMM results
                    domains[domain_type] = record.id in hmm_results[domain_type]
                    domains[f'{domain_type}_assayed'] = True
                    domains[f'{domain_type}_detection_backend'] = 'HMM'
                elif domain_type in ['MMD', 'DEK'] and not self.allow_legacy_heuristics:
                    # For critical accessory domains, don't use weak heuristics by default
                    domains[domain_type] = False
                    domains[f'{domain_type}_assayed'] = False
                    domains[f'{domain_type}_detection_backend'] = 'SKIPPED'
                    if domain_type not in asset_status['available']:
                        self._log_detection_backend(domain_type, "SKIPPED",
                                                  "(HMM missing, legacy heuristics disabled)")
                else:
                    # Fallback to pattern detection (with warning for MMD/DEK)
                    domains[domain_type] = self._detect_enhanced_domain(sequence_str, domain_type)
                    domains[f'{domain_type}_assayed'] = True
                    domains[f'{domain_type}_detection_backend'] = 'PATTERN'

            # Add domain positions for overlap analysis
            domains['domain_positions'] = self._analyze_domain_positions(sequence_str, domains)
            domain_data.append(domains)

        self.log(f"\n✅ Enhanced domain detection completed for {len(domain_data)} sequences")
        return pd.DataFrame(domain_data)

    def _detect_enhanced_domain(self, sequence, domain_type):
        """Legacy pattern-based domain detection (fallback only)"""

        # ENHANCED domain patterns based on Pfam profiles and known CHS sequences
        domain_patterns = {
            'CS1N': {
                'patterns': [
                    r'GPHP[AFVS][FV]',         # Classic CS1N signature
                    r'G[PA]HP[AFVS][FV]',      # Variant CS1N
                    r'[AG]PHPAF',              # Specific CS1N motif
                ],
                'description': 'N-terminal chitin synthase domain'
            },
            'CS1': {    # *** CRITICAL FIX *** - CS1 domain patterns
                'patterns': [
                    r'QD[RK][WY][ILV]F[FY][ST]H[HYF][MKT]',  # Core CS1 motif 1
                    r'[RK]DD[PK][RK]LG[GS][DG]PE',           # Core CS1 motif 2
                    r'E[FY]Q[KR]DD[PK][KR]',                 # Core CS1 motif 3
                    r'[FY]V[PIV][PQ]A[ILV][CS][RK]',         # Core CS1 motif 4
                    r'[LAG][LAG]CG[EQ]T[RK][ILV]',           # Core CS1 motif 5
                ],
                'description': 'Main chitin synthase catalytic domain (pfam01644)'
            },
            'CS2': {
                'patterns': [
                    r'[FY]G[ATGS][YF]VTG[GS]L[ST]',        # Core CS2 motif 1
                    r'DW?LG[GS][GS][VL][LY][YG]',          # Core CS2 motif 2
                    r'G[MVIL][ST]R[CS][ILV]H[MKR]',        # Core CS2 motif 3
                    r'[RK][QEP][AST][FYL][QG]G[FY]I',      # Core CS2 motif 4
                ],
                'description': 'C-terminal chitin synthase domain'
            },
            'Cyt-b5': {
                'patterns': [
                    r'HPGG[ATGS]',            # Cytochrome b5 signature
                    r'HPAG[ATGS]',            # Cyt-b5 variant
                    r'H[KR]GG',               # Simplified Cyt-b5
                ],
                'description': 'Cytochrome b5 domain'
            },
            'DEK': {
                'patterns': [
                    r'DEKC',                  # DEK signature
                    r'DEKK',                  # DEK variant
                    r'DE[KRQ][CKQ]',          # Expanded DEK
                ],
                'description': 'DEK C-terminal domain (PF08766)'
            },
            'MMD': {
                'patterns': [
                    r'MMD[PD]',               # MMD signature
                    r'MMDA',                  # MMD variant
                    r'M[MKR]D[PDA]',          # Expanded MMD
                ],
                'description': 'Myosin head domain (PF00063)'
            }
        }

        if domain_type not in domain_patterns:
            return False

        patterns = domain_patterns[domain_type]['patterns']

        # Check for domain patterns
        matches = []
        for pattern in patterns:
            for match in re.finditer(pattern, sequence):
                matches.append({
                    'start': match.start(),
                    'end': match.end(),
                    'pattern': pattern,
                    'match': match.group()
                })

        # Domain is detected if at least one strong pattern match is found
        result = len(matches) > 0

        # Warning for MMD/DEK pattern usage (biologically weak)
        if result and domain_type in ['MMD', 'DEK']:
            # Note: This warning only shows once per pipeline run due to batch processing
            pass  # Logging handled in _run_enhanced_domain_detection

        return result

    def _check_hmm_assets(self):
        """Check availability of required HMM files"""
        missing_hmms = []
        available_hmms = []

        for domain_type, hmm_file in self.hmm_profiles.items():
            hmm_path = self.hmm_dir / hmm_file
            if hmm_path.exists() and hmm_path.stat().st_size > 0:
                available_hmms.append(domain_type)
            else:
                missing_hmms.append(f"{domain_type} ({hmm_file})")

        if available_hmms:
            self.log(f"✅ Available HMM profiles: {', '.join(available_hmms)}")
        if missing_hmms:
            self.log(f"❌ Missing HMM profiles: {', '.join(missing_hmms)}")

        return {
            'available': available_hmms,
            'missing': missing_hmms,
            'total_available': len(available_hmms),
            'total_missing': len(missing_hmms)
        }

    def _hmm_search_domain(self, sequence_file, domain_type, e_value_threshold=1e-5):
        """Run hmmsearch for a single domain against sequences"""
        if domain_type not in self.hmm_profiles:
            return False, f"Unknown domain type: {domain_type}"

        hmm_file = self.hmm_profiles[domain_type]
        hmm_path = self.hmm_dir / hmm_file

        if not hmm_path.exists():
            return False, f"HMM file not found: {hmm_path}"
        if not self.hmmsearch_bin:
            return False, "hmmsearch binary unavailable"

        # Create output file for this domain
        output_file = self.output_dir / f"{domain_type.lower()}_hmmsearch.tblout"

        # Run hmmsearch (note: using hmmsearch, not hmmscan - no hmmpress needed)
        cmd = [self.hmmsearch_bin, '--tblout', str(output_file),
               '-E', str(e_value_threshold), '--noali', str(hmm_path), str(sequence_file)]

        try:
            result = subprocess.run(cmd, capture_output=True, text=True, check=True)

            # Parse results
            hits = set()
            if output_file.exists():
                with open(output_file, 'r') as f:
                    for line in f:
                        if not line.startswith('#'):
                            fields = line.strip().split()
                            if len(fields) >= 5:
                                seq_id = fields[0]
                                e_value = float(fields[4])
                                if e_value <= e_value_threshold:
                                    hits.add(seq_id)

            return True, hits

        except subprocess.CalledProcessError as e:
            return False, f"hmmsearch failed for {domain_type}: {e}"
        except Exception as e:
            return False, f"Error parsing {domain_type} results: {e}"

    def _log_detection_backend(self, domain_type, backend, details=""):
        """Log which detection backend was used for a domain"""
        message_key = (domain_type, backend, details)
        if message_key in self._logged_backend_messages:
            return
        self._logged_backend_messages.add(message_key)

        if backend == "HMM":
            self.log(f"  🔬 {domain_type}: HMMER detection {details}")
        elif backend == "PATTERN":
            self.log(f"  🧬 {domain_type}: Pattern-based detection (legacy heuristic) {details}")
        elif backend == "SKIPPED":
            self.log(f"  ⚠️ {domain_type}: Detection skipped {details}")
        else:
            self.log(f"  ❓ {domain_type}: Unknown backend {backend} {details}")

    def _analyze_domain_positions(self, sequence, domains):
        """Analyze domain positions to handle overlaps"""
        positions = {}

        for domain_type in ['CS1N', 'CS1', 'CS2', 'MMD', 'DEK', 'Cyt-b5']:
            if domains.get(domain_type, False):
                # Find approximate domain positions
                positions[domain_type] = self._find_domain_position(sequence, domain_type)

        return positions

    def _find_domain_position(self, sequence, domain_type):
        """Find approximate position of domain in sequence"""
        # This is a simplified position finder - could be enhanced with HMM profiles
        seq_length = len(sequence)

        # Approximate domain positions based on known CHS architecture
        position_estimates = {
            'CS1N': (0, seq_length // 4),           # N-terminal
            'CS1': (seq_length // 4, seq_length // 2),  # Central-N
            'CS2': (seq_length // 2, seq_length),       # Central-C to C-terminal
            'MMD': (0, seq_length // 3),             # N-terminal
            'DEK': (seq_length // 3, 2 * seq_length // 3),  # Central
            'Cyt-b5': (2 * seq_length // 3, seq_length),    # C-terminal
        }

        return position_estimates.get(domain_type, (0, seq_length))

    def _apply_enhanced_classification_rules(self, domain_df):
        """FIXED: Enhanced classification rules handling CS1 domains"""
        self.log("🎯 Applying ENHANCED classification rules with CS1 support:")

        classified = []

        for _, row in domain_df.iterrows():
            # Extract domain presence
            cs1n_present = row.get('CS1N', False)
            cs1_present = row.get('CS1', False)      # *** CRITICAL FIX ***
            cs2_present = row.get('CS2', False)
            mmd_present = row.get('MMD', False)
            dek_present = row.get('DEK', False)
            cytb5_present = row.get('Cyt-b5', False)
            mmd_assayed = row.get('MMD_assayed', True)
            dek_assayed = row.get('DEK_assayed', True)

            # Build domain list
            domains_present = []
            if cs1n_present:
                domains_present.append('CS1N')
            if cs1_present:                          # *** CRITICAL FIX ***
                domains_present.append('CS1')
            if cs2_present:
                domains_present.append('CS2')
            if mmd_present:
                domains_present.append('MMD')
            if dek_present:
                domains_present.append('DEK')
            if cytb5_present:
                domains_present.append('Cyt-b5')

            domain_architecture = ' + '.join(domains_present)

            # ENHANCED CLASSIFICATION RULES
            if cs1n_present and cs1_present and cs2_present:      # *** CRITICAL FIX ***
                # Triple-domain proteins: CS1N + CS1 + CS2 (full Class I)
                chs_class = 'I/II/III'
                division = 1
                classification_note = 'Complete Class I architecture (CS1N + CS1 + CS2)'

            elif cs1n_present and cs2_present and not cs1_present:
                # Dual-domain: CS1N + CS2 (simplified Class I)
                chs_class = 'I/II/III'
                division = 1
                classification_note = 'Simplified Class I architecture (CS1N + CS2)'

            elif cs1_present and cs2_present and not cs1n_present:
                # Dual-domain: CS1 + CS2 (CS1N-less Class I)
                chs_class = 'I/II/III'
                division = 1
                classification_note = 'CS1N-less Class I architecture (CS1 + CS2)'

            elif mmd_present and dek_present and cytb5_present and cs2_present:
                # Full Class V/VII: All accessory domains + CS2
                chs_class = 'V/VII'
                division = 2
                classification_note = 'Complete Class V/VII architecture'

            elif mmd_present and cs2_present and not dek_present:
                # Simplified Class V/VII: MMD + CS2 only
                chs_class = 'V/VII-like'
                division = 2
                classification_note = 'Simplified V/VII architecture (MMD + CS2)'

            elif cs2_present and cytb5_present and not any([cs1n_present, cs1_present, mmd_present, dek_present]) and mmd_assayed and dek_assayed:
                # Class IV requires accessory-domain absence to be actively assessed
                chs_class = 'IV'
                division = 2
                classification_note = 'Class IV architecture (CS2 + Cyt-b5; MMD/DEK assayed absent)'

            elif cs2_present and not any([cs1n_present, cs1_present, mmd_present, dek_present, cytb5_present]):
                # CS2-only: Simple Class VI
                chs_class = 'VI'
                division = 3
                if mmd_assayed and dek_assayed:
                    classification_note = 'Simple Class VI architecture (CS2 only)'
                else:
                    classification_note = 'Provisional Class VI architecture (CS2 only under available assays; MMD/DEK not assayed)'

            elif cs2_present and cytb5_present and not any([cs1n_present, cs1_present, mmd_present, dek_present]):
                chs_class = 'Unclassified'
                division = 0
                classification_note = 'Provisional CS2 + Cyt-b5 architecture; Class IV withheld because MMD/DEK were not assayed'

            else:
                # Unclassified: Unusual domain combinations
                chs_class = 'Unclassified'
                division = 0
                classification_note = f'Unusual architecture: {domain_architecture}'

            classified.append({
                'sequence_id': row['sequence_id'],
                'CS1N_domain': 'Yes' if cs1n_present else 'No',
                'CS1_domain': 'Yes' if cs1_present else 'No',    # *** CRITICAL FIX ***
                'CS2_domain': 'Yes' if cs2_present else 'No',
                'Cyt-b5_domain': 'Yes' if cytb5_present else 'No',
                'DEK_domain': 'Yes' if dek_present else 'No',
                'MMD_domain': 'Yes' if mmd_present else 'No',
                'domain_architecture': domain_architecture,
                'chs_class': chs_class,
                'division': division,
                'classification_note': classification_note,
                'MMD_assayed': 'Yes' if mmd_assayed else 'No',
                'DEK_assayed': 'Yes' if dek_assayed else 'No'
            })

        result_df = pd.DataFrame(classified)

        # Report classification statistics
        class_counts = result_df['chs_class'].value_counts()
        self.log("📊 Classification results:")
        for chs_class, count in class_counts.items():
            self.log(f"   • {chs_class}: {count} sequences")

        return result_df

    def _validate_domain_detection(self, classified_data):
        """Validate domain detection against known NCBI annotations"""
        self.log("🔍 Validating domain detection against NCBI annotations")

        validation_results = {
            'total_sequences': len(classified_data),
            'validation_checks': [],
            'accuracy_stats': {},
            'potential_issues': []
        }

        # Known test cases for validation
        known_annotations = {
            'TPX47488.1': {
                'expected_domains': ['CS1N', 'CS1', 'CS2'],
                'expected_class': 'I/II/III',
                'expected_division': 1,
                'source': 'S. endobioticum manual annotation'
            }
            # Add more known cases as available
        }

        correct_classifications = 0

        for seq_id, expected in known_annotations.items():
            if seq_id in classified_data['sequence_id'].values:
                row = classified_data[classified_data['sequence_id'] == seq_id].iloc[0]

                # Check domain detection
                detected_domains = []
                for domain in ['CS1N', 'CS1', 'CS2', 'MMD', 'DEK', 'Cyt-b5']:
                    if row[f'{domain}_domain'] == 'Yes':
                        detected_domains.append(domain)

                # Validate
                domains_correct = set(detected_domains) == set(expected['expected_domains'])
                class_correct = row['chs_class'] == expected['expected_class']
                division_correct = row['division'] == expected['expected_division']

                overall_correct = domains_correct and class_correct and division_correct

                if overall_correct:
                    correct_classifications += 1

                validation_results['validation_checks'].append({
                    'sequence_id': seq_id,
                    'expected_domains': expected['expected_domains'],
                    'detected_domains': detected_domains,
                    'domains_correct': domains_correct,
                    'expected_class': expected['expected_class'],
                    'detected_class': row['chs_class'],
                    'class_correct': class_correct,
                    'overall_correct': overall_correct,
                    'source': expected['source']
                })

                if not overall_correct:
                    validation_results['potential_issues'].append({
                        'sequence_id': seq_id,
                        'issue': f"Expected {expected['expected_domains']}, detected {detected_domains}"
                    })

        # Calculate accuracy
        if len(known_annotations) > 0:
            accuracy = correct_classifications / len(known_annotations) * 100
            validation_results['accuracy_stats']['overall_accuracy'] = accuracy

            self.log(f"📊 Validation accuracy: {accuracy:.1f}% ({correct_classifications}/{len(known_annotations)})")
        else:
            self.log("⚠️ No reference annotations available for validation")

        return validation_results

    def _save_validation_report(self, validation_results, output_file):
        """Save domain detection validation report"""
        with open(output_file, 'w') as f:
            f.write("DOMAIN DETECTION VALIDATION REPORT\n")
            f.write("=" * 50 + "\n\n")
            f.write(f"Analysis Date: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
            f.write(f"Total sequences analyzed: {validation_results['total_sequences']}\n\n")

            if validation_results.get('accuracy_stats'):
                f.write("ACCURACY STATISTICS\n")
                f.write("-" * 20 + "\n")
                for stat, value in validation_results['accuracy_stats'].items():
                    f.write(f"{stat}: {value:.1f}%\n")
                f.write("\n")

            if validation_results['validation_checks']:
                f.write("DETAILED VALIDATION RESULTS\n")
                f.write("-" * 30 + "\n")
                for check in validation_results['validation_checks']:
                    f.write(f"Sequence: {check['sequence_id']}\n")
                    f.write(f"Expected domains: {check['expected_domains']}\n")
                    f.write(f"Detected domains: {check['detected_domains']}\n")
                    f.write(f"Domains correct: {check['domains_correct']}\n")
                    f.write(f"Class correct: {check['class_correct']}\n")
                    f.write(f"Overall correct: {check['overall_correct']}\n")
                    f.write(f"Source: {check['source']}\n\n")

            if validation_results['potential_issues']:
                f.write("POTENTIAL ISSUES DETECTED\n")
                f.write("-" * 25 + "\n")
                for issue in validation_results['potential_issues']:
                    f.write(f"• {issue['sequence_id']}: {issue['issue']}\n")

    # [Include all other helper methods from original pipeline]
    def _parse_hmmscan_output(self, output_file):
        """Parse hmmscan domain table output"""
        hits = []

        if not output_file.exists():
            return hits

        with open(output_file, 'r') as f:
            for line in f:
                if line.startswith('#') or not line.strip():
                    continue

                fields = line.strip().split()
                if len(fields) >= 23:
                    hits.append({
                        'query': fields[0],
                        'target': fields[3],
                        'c_evalue': float(fields[11]),
                        'i_evalue': float(fields[12]),
                        'score': float(fields[13]),
                        'bias': float(fields[14])
                    })

        return hits

    def _parse_sequence_header(self, seq_id, description):
        """Parse sequence header for metadata"""
        metadata = {
            'seq_id': seq_id,
            'full_header': description,
            'species': 'Unknown',
            'strain': 'Unknown',
            'genome_location': 'Unknown',
            'accession': seq_id
        }

        # Extract species from brackets
        species_match = re.search(r'\[(.*?)\]', description)
        if species_match:
            metadata['species'] = species_match.group(1)

        return metadata

    def _identify_isoforms(self, sequences, metadata_df):
        """Identify potential isoforms"""
        # Simplified isoform detection based on sequence similarity
        self.log("   Running sequence similarity analysis...")

        isoform_groups = []
        species_groups = metadata_df.groupby('species')

        group_id = 1
        for species, group in species_groups:
            if len(group) > 1:  # Multiple sequences from same species
                isoform_groups.append({
                    'species': species,
                    'group_id': f'isoform_group_{group_id}',
                    'sequences': group['seq_id'].tolist(),
                    'count': len(group)
                })
                group_id += 1

        return isoform_groups

    def _add_strain_indicators(self, df_metadata, isoform_groups):
        """Add strain indicators for multi-isolate species"""
        df_metadata['strain_indicator'] = 'single'
        df_metadata['isoform_group'] = 'none'

        # Add strain indicators for isoform groups
        strain_letters = 'ABCDEFGHIJKLMNOPQRSTUVWXYZ'
        for group in isoform_groups:
            sequences = group['sequences']
            for i, seq_id in enumerate(sequences):
                strain_letter = strain_letters[i % len(strain_letters)]
                df_metadata.loc[df_metadata['seq_id'] == seq_id, 'strain_indicator'] = f'isolate_{strain_letter}'
                df_metadata.loc[df_metadata['seq_id'] == seq_id, 'isoform_group'] = group['group_id']

        return df_metadata

    def _generate_isoform_summary(self, isoform_groups, metadata_df):
        """Generate isoform analysis summary"""
        summary_data = []

        for group in isoform_groups:
            summary_data.append({
                'species': group['species'],
                'isoform_group_id': group['group_id'],
                'sequence_count': group['count'],
                'sequence_ids': '; '.join(group['sequences'])
            })

        return pd.DataFrame(summary_data)

    def _save_rejected_sequences(self):
        """Save rejected sequences with reasons"""
        rejected_file = self.output_dir / "phase1_qc" / "rejected_sequences.fasta"
        rejected_report = self.output_dir / "phase1_qc" / "rejection_report.csv"

        # Save FASTA
        rejected_records = []
        for entry in self.rejected_sequences:
            record = SeqRecord(
                Seq(entry['sequence']),
                id=entry['seq_id'],
                description=f"REJECTED: {entry['reason']} - {entry['details']}"
            )
            rejected_records.append(record)

        with open(rejected_file, 'w') as f:
            SeqIO.write(rejected_records, f, 'fasta')

        # Save report
        rejected_df = pd.DataFrame([
            {
                'seq_id': entry['seq_id'],
                'rejection_reason': entry['reason'],
                'details': entry['details'],
                'sequence_length': len(entry['sequence'])
            } for entry in self.rejected_sequences
        ])
        rejected_df.to_csv(rejected_report, index=False)

    def _generate_qc_report(self):
        """Generate comprehensive quality control report"""
        report_file = self.output_dir / "quality_control_report.txt"

        with open(report_file, 'w') as f:
            f.write("COMPREHENSIVE CHYTRID CHS ANALYSIS - QUALITY CONTROL REPORT\n")
            f.write("=" * 65 + "\n\n")
            f.write(f"Analysis Date: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
            f.write(f"Input File: {self.input_fasta}\n\n")

            f.write("PHASE 1 FILTERING RESULTS:\n")
            f.write("-" * 30 + "\n")
            f.write(f"Total input sequences: {self.stats['total_input']}\n")
            f.write(f"Passed length filter (≥700 aa): {self.stats['length_passed']}\n")
            f.write(f"Rejected (too short): {self.stats['length_rejected']}\n")
            f.write(f"Passed CS2 detection: {self.stats['cs2_passed']}\n")
            f.write(f"Rejected (no CS2): {self.stats['cs2_rejected']}\n\n")

            f.write("SUMMARY:\n")
            f.write("-" * 10 + "\n")
            f.write(f"Final sequences for analysis: {self.stats['cs2_passed']}\n")
            total_rejection_rate = (self.stats['total_input'] - self.stats['cs2_passed']) / self.stats['total_input'] * 100
            f.write(f"Total rejection rate: {total_rejection_rate:.1f}%\n\n")

            f.write("REJECTION BREAKDOWN:\n")
            f.write("-" * 20 + "\n")
            rejection_counts = Counter(entry['reason'] for entry in self.rejected_sequences)
            for reason, count in rejection_counts.items():
                f.write(f"{reason}: {count} sequences\n")

    def run_pipeline(self):
        """Run the complete pipeline"""
        self.log("🚀 Starting comprehensive chytrid CHS analysis pipeline")

        # Phase 1: Quality Control
        if not self.phase1_quality_control():
            self.log("❌ Pipeline failed at Phase 1")
            return False

        # Phase 2: Isoform Detection
        if not self.phase2_isoform_detection():
            self.log("❌ Pipeline failed at Phase 2")
            return False

        # Phase 3: Domain Classification (FIXED)
        if not self.phase3_domain_classification():
            self.log("❌ Pipeline failed at Phase 3")
            return False

        self.log("✅ Pipeline completed successfully!")
        self.log("🌳 Ready for phylogenetic analysis with enhanced R script")
        return True

def main():
    """Main function"""
    import argparse

    parser = argparse.ArgumentParser(description='Comprehensive Chytrid CHS Analysis Pipeline - FIXED')
    parser.add_argument('input_fasta', help='Input FASTA file with CHS sequences')
    parser.add_argument('--output', '-o', default='chs_analysis_output',
                        help='Output directory (default: chs_analysis_output)')
    parser.add_argument('--hmm_dir', default='.',
                        help='Directory containing HMM files (default: current directory)')
    parser.add_argument('--allow_legacy_heuristics', action='store_true',
                        help='Allow pattern-based fallback for missing HMMs (default: False)')

    args = parser.parse_args()

    if not Path(args.input_fasta).exists():
        print(f"❌ Error: Input file not found: {args.input_fasta}")
        sys.exit(1)

    # Run pipeline
    pipeline = CHSPipelineFixed(args.input_fasta, args.output,
                               hmm_dir=args.hmm_dir,
                               allow_legacy_heuristics=args.allow_legacy_heuristics)
    success = pipeline.run_pipeline()

    sys.exit(0 if success else 1)

if __name__ == "__main__":
    main()
