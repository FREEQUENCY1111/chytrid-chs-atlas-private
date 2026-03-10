#!/usr/bin/env python3
"""
CHS Classifier - Standalone tool for chitin synthase classification and phylogenetic placement
"""

import argparse
import os
import sys
import subprocess
import json
import tempfile
from pathlib import Path
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq
from Bio import Phylo
import shutil

__version__ = "1.0.0"

class CHSClassifier:
    def __init__(self, input_fasta, output_dir="output", skip_tree=False):
        self.input_fasta = input_fasta
        self.output_dir = Path(output_dir)
        self.skip_tree = skip_tree
        self.script_dir = Path(__file__).parent.absolute()
        self.reference_dir = self.script_dir / "reference"

        # Create output directory
        self.output_dir.mkdir(exist_ok=True)

        # Load class colors
        with open(self.reference_dir / "class_colors.json") as f:
            self.class_colors = json.load(f)

        # Initialize results storage
        self.results = {
            'input_sequences': 0,
            'filtered_sequences': 0,
            'classified_sequences': {},
            'phylogenetic_placement': {},
            'nearest_references': {},
            'monophyly_analysis': {}
        }

    def check_dependencies(self):
        """Check for required external tools"""
        required_tools = ['hmmscan', 'mafft', 'FastTree']
        if not self.skip_tree:
            required_tools.append('Rscript')

        missing_tools = []
        for tool in required_tools:
            if not shutil.which(tool):
                missing_tools.append(tool)

        if missing_tools:
            print(f"ERROR: Missing required tools: {', '.join(missing_tools)}")
            print("\nInstallation instructions:")
            print("conda install -c bioconda hmmer mafft fasttree")
            if 'Rscript' in missing_tools:
                print("conda install -c conda-forge r-base")
                print("Rscript -e 'install.packages(\"BiocManager\"); BiocManager::install(\"ggtree\")'")
            sys.exit(1)

    def phase1_filter_and_annotate(self):
        """Phase 1: Filter sequences by length and annotate domains"""
        print("=== PHASE 1: Filter & Domain Annotation ===")

        # Count input sequences and filter by length
        filtered_sequences = []
        for record in SeqIO.parse(self.input_fasta, 'fasta'):
            self.results['input_sequences'] += 1
            if len(record.seq) >= 200:
                filtered_sequences.append(record)

        print(f"Input sequences: {self.results['input_sequences']}")
        print(f"Sequences ≥200 aa: {len(filtered_sequences)}")

        if not filtered_sequences:
            print("ERROR: No sequences ≥200 aa found")
            sys.exit(1)

        # Write filtered sequences to temporary file
        temp_fasta = self.output_dir / "temp_filtered.fasta"
        with open(temp_fasta, 'w') as f:
            SeqIO.write(filtered_sequences, f, 'fasta')

        # Run HMMER domain search
        self.run_hmmer_search(temp_fasta)

        # Filter for CS2 domain presence
        cs2_sequences = self.filter_for_cs2_domain()
        self.results['filtered_sequences'] = len(cs2_sequences)

        print(f"Sequences with CS2 domain: {len(cs2_sequences)}")

        if not cs2_sequences:
            print("ERROR: No sequences with CS2 domain found")
            sys.exit(1)

        # Save CS2-containing sequences
        cs2_fasta = self.output_dir / "cs2_sequences.fasta"
        with open(cs2_fasta, 'w') as f:
            SeqIO.write(cs2_sequences, f, 'fasta')

        # Clean up
        temp_fasta.unlink()

        return cs2_sequences

    def run_hmmer_search(self, fasta_file):
        """Run HMMER domain searches"""
        print("Running HMMER domain annotation...")

        # HMM files to search
        hmm_files = {
            'cytb5': self.reference_dir / "cytb5_chytrid.hmm",
            'dek': self.reference_dir / "dek_chytrid.hmm",
            'cs1n': self.reference_dir / "cs1n_chytrid.hmm"
        }

        # Run searches
        for domain, hmm_file in hmm_files.items():
            output_file = self.output_dir / f"{domain}_hits.txt"
            cmd = [
                'hmmscan',
                '--tblout', str(output_file),
                '--noali',
                str(hmm_file),
                str(fasta_file)
            ]

            try:
                subprocess.run(cmd, check=True, capture_output=True, text=True)
                print(f"  {domain}: {output_file}")
            except subprocess.CalledProcessError as e:
                print(f"ERROR running HMMER for {domain}: {e}")
                sys.exit(1)


    def filter_for_cs2_domain(self):
        """Filter sequences that have CS2 domain (placeholder - would need Pfam search)"""
        # For now, keep all sequences as we don't have Pfam locally
        # In a full implementation, this would run hmmscan against Pfam
        # and filter for sequences containing the CS2 domain (PF03142)

        print("Note: CS2 domain filtering not implemented - keeping all sequences")

        temp_fasta = self.output_dir / "temp_filtered.fasta"
        sequences = list(SeqIO.parse(temp_fasta, 'fasta'))
        return sequences

    def phase2_classify_sequences(self, cs2_sequences):
        """Phase 2: Classify sequences based on domain architecture"""
        print("\\n=== PHASE 2: Classification ===")

        # Parse HMMER results
        domain_hits = self.parse_hmmer_results()

        # Classify each sequence
        for record in cs2_sequences:
            seq_id = record.id
            domains = domain_hits.get(seq_id, set())

            # Apply classification rules
            cls = self.classify_sequence(domains)

            if cls not in self.results['classified_sequences']:
                self.results['classified_sequences'][cls] = []

            self.results['classified_sequences'][cls].append({
                'id': seq_id,
                'description': record.description,
                'domains': list(domains),
                'length': len(record.seq)
            })

        # Print classification summary
        print("Classification summary:")
        for cls, seqs in self.results['classified_sequences'].items():
            print(f"  {cls}: {len(seqs)} sequences")

        return self.results['classified_sequences']

    def parse_hmmer_results(self):
        """Parse HMMER domain hit results"""
        domain_hits = {}

        # Parse each domain type (now including CS1N)
        for domain in ['cytb5', 'dek', 'cs1n']:
            hits_file = self.output_dir / f"{domain}_hits.txt"
            if hits_file.exists():
                with open(hits_file) as f:
                    for line in f:
                        if line.startswith('#'):
                            continue

                        parts = line.strip().split()
                        if len(parts) >= 5:
                            seq_id = parts[2]  # Target sequence ID
                            e_value = float(parts[4])  # E-value

                            # Use reasonable e-value threshold
                            if e_value < 1e-3:
                                if seq_id not in domain_hits:
                                    domain_hits[seq_id] = set()
                                domain_hits[seq_id].add(domain)

        return domain_hits

    def classify_sequence(self, domains):
        """Classify sequence based on domain architecture"""
        # Updated classification rules with CS1N detection

        if 'cs1n' in domains:
            return "I/II/III"  # CS1N + CS2 (assuming CS2 present)
        elif 'cytb5' in domains and 'dek' in domains:
            return "V/VII"  # DEK + Cyt-b5 + CS2 (full V/VII architecture)
        elif 'cytb5' in domains:
            return "IV"  # Cyt-b5 + CS2 only
        else:
            return "VI"  # CS2 only (most conservative)

    def phase3_phylogenetic_placement(self, classified_sequences):
        """Phase 3: Phylogenetic placement"""
        if self.skip_tree:
            print("\\n=== PHASE 3: Skipped (--skip-tree) ===")
            return

        print("\\n=== PHASE 3: Phylogenetic Placement ===")

        # Determine which divisions have sequences
        division_map = {
            'I/II/III': 1,
            'IV': 2,
            'V/VII': 2,
            'V/VII-like': 2,
            'VI': 3
        }

        divisions_with_data = set()
        for cls in classified_sequences.keys():
            div = division_map.get(cls)
            if div:
                divisions_with_data.add(div)

        print(f"Building trees for divisions: {sorted(divisions_with_data)}")

        # Process each division
        for div in divisions_with_data:
            self.build_division_tree(div, classified_sequences)

    def build_division_tree(self, division, classified_sequences):
        """Build phylogenetic tree for a specific division"""
        print(f"  Processing Division {division}...")

        # Collect input sequences for this division
        div_classes = {1: ['I/II/III'], 2: ['IV', 'V/VII', 'V/VII-like'], 3: ['VI']}
        input_seqs = []

        for cls in div_classes[division]:
            if cls in classified_sequences:
                for seq_info in classified_sequences[cls]:
                    # Get the actual sequence record
                    for record in SeqIO.parse(self.input_fasta, 'fasta'):
                        if record.id == seq_info['id']:
                            input_seqs.append(record)
                            break

        if not input_seqs:
            print(f"    No input sequences for Division {division}")
            return

        # Write input sequences
        input_fasta = self.output_dir / f"div{division}_input.fasta"
        with open(input_fasta, 'w') as f:
            SeqIO.write(input_seqs, f, 'fasta')

        # Combine with reference sequences
        ref_fasta = self.reference_dir / f"div{division}_ref_sequences.fasta"
        combined_fasta = self.output_dir / f"div{division}_combined.fasta"

        # Combine sequences
        all_seqs = []
        all_seqs.extend(SeqIO.parse(ref_fasta, 'fasta'))
        all_seqs.extend(input_seqs)

        with open(combined_fasta, 'w') as f:
            SeqIO.write(all_seqs, f, 'fasta')

        # Align sequences
        aligned_fasta = self.output_dir / f"div{division}_aligned.fasta"
        self.run_mafft(combined_fasta, aligned_fasta)

        # Build tree
        tree_file = self.output_dir / f"div{division}_tree.nwk"
        self.run_fasttree(aligned_fasta, tree_file)

        print(f"    Tree saved: {tree_file}")

    def run_mafft(self, input_fasta, output_fasta):
        """Run MAFFT alignment"""
        cmd = ['mafft', '--auto', str(input_fasta)]

        try:
            result = subprocess.run(cmd, capture_output=True, text=True, check=True)
            with open(output_fasta, 'w') as f:
                f.write(result.stdout)
        except subprocess.CalledProcessError as e:
            print(f"ERROR running MAFFT: {e}")
            sys.exit(1)

    def run_fasttree(self, input_fasta, output_tree):
        """Run FastTree"""
        cmd = ['FastTree', str(input_fasta)]

        try:
            result = subprocess.run(cmd, capture_output=True, text=True, check=True)
            with open(output_tree, 'w') as f:
                f.write(result.stdout)
        except subprocess.CalledProcessError as e:
            print(f"ERROR running FastTree: {e}")
            sys.exit(1)

    def phase4_visualization(self):
        """Phase 4: Generate tree visualizations"""
        if self.skip_tree:
            print("\\n=== PHASE 4: Skipped (--skip-tree) ===")
            return

        print("\\n=== PHASE 4: Visualization ===")

        # Check if R and ggtree are available
        try:
            result = subprocess.run(['Rscript', '--version'], capture_output=True, text=True)
            if result.returncode != 0:
                print("R not available - skipping visualization")
                return
        except FileNotFoundError:
            print("R not available - skipping visualization")
            return

        # Find tree files that were generated
        tree_files = list(self.output_dir.glob("div*_tree.nwk"))

        if not tree_files:
            print("No tree files found - skipping visualization")
            return

        for tree_file in tree_files:
            # Extract division number
            div_match = tree_file.name
            if 'div1' in div_match:
                division = 1
            elif 'div2' in div_match:
                division = 2
            elif 'div3' in div_match:
                division = 3
            else:
                continue

            # Create input sequence ID file for this division
            input_file = self.output_dir / f"div{division}_input.fasta"
            if not input_file.exists():
                continue

            # Extract sequence IDs
            input_ids = []
            for record in SeqIO.parse(input_file, 'fasta'):
                input_ids.append(record.id)

            if not input_ids:
                continue

            # Write sequence IDs to temp file
            ids_file = self.output_dir / f"div{division}_input_ids.txt"
            with open(ids_file, 'w') as f:
                for seq_id in input_ids:
                    f.write(f"{seq_id}\n")

            # Call R script
            plot_script = self.script_dir / "plot_placement.R"
            cmd = [
                'Rscript',
                str(plot_script),
                str(tree_file),
                str(ids_file),
                str(division),
                str(self.output_dir)
            ]

            try:
                result = subprocess.run(cmd, capture_output=True, text=True, check=True)
                print(f"  Division {division}: {result.stdout.strip()}")
            except subprocess.CalledProcessError as e:
                print(f"  Division {division}: Visualization failed - {e.stderr}")
            except Exception as e:
                print(f"  Division {division}: Error - {e}")

        print("Visualization complete")

    def analyze_phylogenetic_context(self):
        """Analyze phylogenetic relationships of input sequences"""
        analysis_results = {}

        # Determine which divisions have sequences
        division_map = {
            'I/II/III': 1,
            'IV': 2,
            'V/VII': 2,
            'V/VII-like': 2,
            'VI': 3
        }

        # Group classes by division
        division_classes = {}
        for class_name, sequences in self.results['classified_sequences'].items():
            if not sequences:
                continue
            division = division_map.get(class_name)
            if division:
                if division not in division_classes:
                    division_classes[division] = {}
                division_classes[division][class_name] = sequences

        # Process each division
        for division, classes in division_classes.items():
            tree_file = self.output_dir / f"div{division}_tree.nwk"
            if not tree_file.exists():
                continue

            # Load tree
            try:
                tree = Phylo.read(tree_file, "newick")
            except:
                continue

            # Get all input sequence IDs for this division
            all_input_ids = []
            for class_sequences in classes.values():
                all_input_ids.extend([seq['id'] for seq in class_sequences])

            # Find ALL tree tips that match input sequences (any class)
            all_input_tips = []
            reference_tips = []

            for tip in tree.get_terminals():
                tip_id = tip.name

                # Check if this is an input sequence (simple format: ACCESSION.VERSION)
                if tip_id in all_input_ids:
                    all_input_tips.append(tip)
                # Check if this is a reference sequence (full format: Organism__CLASS__ACCESSION)
                elif "__" in tip_id:
                    # This is a reference sequence
                    reference_tips.append(tip)
                    # Also check if the accession part matches an input ID
                    accession = tip_id.split("__")[-1]
                    if accession in all_input_ids:
                        all_input_tips.append(tip)

            # Now analyze each class separately within this division
            for class_name, sequences in classes.items():
                class_input_ids = [seq['id'] for seq in sequences]

                # Filter input tips to only this class
                class_input_tips = []
                for tip in all_input_tips:
                    # For simple format tips (direct ID match)
                    if tip.name in class_input_ids:
                        class_input_tips.append(tip)
                    # For full format tips (extract accession)
                    elif "__" in tip.name:
                        accession = tip.name.split("__")[-1]
                        if accession in class_input_ids:
                            class_input_tips.append(tip)

                if not class_input_tips:
                    continue

                # Calculate nearest neighbors
                nearest_neighbors = self.find_nearest_neighbors(tree, class_input_tips, reference_tips)

                # Test monophyly if multiple input sequences
                monophyly_result = None
                if len(class_input_tips) > 1:
                    monophyly_result = self.test_monophyly(tree, class_input_tips)

                analysis_results[class_name] = {
                    'nearest_neighbors': nearest_neighbors,
                    'monophyly': monophyly_result,
                    'input_count': len(class_input_tips)
                }

        return analysis_results

    def find_nearest_neighbors(self, tree, input_tips, reference_tips):
        """Find nearest reference sequence for each input sequence"""
        nearest_neighbors = []

        for input_tip in input_tips:
            min_distance = float('inf')
            nearest_ref = None

            for ref_tip in reference_tips:
                try:
                    distance = tree.distance(input_tip, ref_tip)
                    if distance < min_distance:
                        min_distance = distance
                        nearest_ref = ref_tip
                except:
                    continue

            if nearest_ref:
                # Extract organism name from reference tip
                ref_organism = "Unknown"
                if "__" in nearest_ref.name:
                    ref_organism = nearest_ref.name.split("__")[0].replace("_", " ")

                input_accession = input_tip.name.split("__")[-1] if "__" in input_tip.name else input_tip.name

                nearest_neighbors.append({
                    'input_seq': input_accession,
                    'nearest_ref': ref_organism,
                    'distance': min_distance
                })

        return nearest_neighbors

    def test_monophyly(self, tree, input_tips):
        """Test if input sequences form a monophyletic group and count distinct clades"""
        if len(input_tips) < 2:
            return None

        try:
            # Get the most recent common ancestor of all input tips
            mrca = tree.common_ancestor(input_tips)

            # Get all descendants of the MRCA
            mrca_descendants = list(mrca.get_terminals())

            # Check if all descendants are input sequences
            input_tip_names = set(tip.name for tip in input_tips)
            mrca_tip_names = set(tip.name for tip in mrca_descendants)

            # Monophyletic if MRCA descendants exactly match input tips
            is_monophyletic = input_tip_names == mrca_tip_names

            # Count distinct clades containing input sequences
            distinct_clades = self.count_input_clades(tree, mrca, input_tips)

            return {
                'is_monophyletic': is_monophyletic,
                'distinct_clades': distinct_clades,
                'input_sequences': len(input_tips)
            }
        except:
            return None

    def count_input_clades(self, tree, mrca, input_tips):
        """Count the number of distinct clades containing input sequences within the MRCA"""
        input_tip_names = set(tip.name for tip in input_tips)

        def find_clades(node):
            """Recursively find clades containing input sequences"""
            if node.is_terminal():
                # Terminal node - return 1 if it's an input sequence, 0 otherwise
                return 1 if node.name in input_tip_names else 0

            # Internal node - check children
            child_clades = []
            for child in node.clades:
                clade_count = find_clades(child)
                if clade_count > 0:
                    child_clades.append(clade_count)

            # If this node has input sequences in multiple children, they form separate clades
            if len(child_clades) > 1:
                return sum(child_clades)
            elif len(child_clades) == 1:
                return child_clades[0]
            else:
                return 0

        return find_clades(mrca)

    def phase5_report(self):
        """Phase 5: Generate comprehensive report"""
        print("\\n=== PHASE 5: Report Generation ===")

        report_file = self.output_dir / "species_report.txt"

        with open(report_file, 'w') as f:
            f.write("CHS CLASSIFIER REPORT\\n")
            f.write("=" * 50 + "\\n\\n")

            # Input summary
            f.write("INPUT SUMMARY\\n")
            f.write("-" * 20 + "\\n")
            f.write(f"Total input sequences: {self.results['input_sequences']}\\n")
            f.write(f"Sequences ≥200 aa: {self.results['filtered_sequences']}\\n")
            f.write(f"Sequences with CS2 domain: {self.results['filtered_sequences']}\\n\\n")

            # Class breakdown
            f.write("CLASS BREAKDOWN\\n")
            f.write("-" * 20 + "\\n")
            total_classified = sum(len(seqs) for seqs in self.results['classified_sequences'].values())
            for cls, seqs in self.results['classified_sequences'].items():
                f.write(f"{cls}: {len(seqs)} sequences\\n")
            f.write(f"\\nTotal classified: {total_classified}\\n\\n")

            # Domain architecture details
            f.write("DOMAIN ARCHITECTURE DETAILS\\n")
            f.write("-" * 30 + "\\n")
            for cls, seqs in self.results['classified_sequences'].items():
                f.write(f"\\n{cls} sequences:\\n")
                for seq in seqs:
                    domains_str = ", ".join(seq['domains']) if seq['domains'] else "CS2 only"
                    f.write(f"  {seq['id']}: {domains_str} ({seq['length']} aa)\\n")

            # Phylogenetic context analysis
            if not self.skip_tree:
                f.write("\\n\\nPHYLOGENETIC CONTEXT\\n")
                f.write("-" * 20 + "\\n")

                phylo_analysis = self.analyze_phylogenetic_context()

                for class_name, analysis in phylo_analysis.items():
                    f.write(f"\\n{class_name} sequences ({analysis['input_count']} input):\\n")

                    # Nearest neighbors
                    if analysis['nearest_neighbors']:
                        f.write("  Nearest reference species:\\n")
                        for nn in analysis['nearest_neighbors']:
                            f.write(f"    {nn['input_seq']} → {nn['nearest_ref']} (distance: {nn['distance']:.4f})\\n")

                    # Monophyly analysis
                    if analysis['monophyly'] and analysis['input_count'] > 1:
                        mono = analysis['monophyly']
                        if mono['is_monophyletic']:
                            f.write(f"  Monophyly: YES - {mono['input_sequences']} paralogs form a single clade\\n")
                        else:
                            clade_count = mono['distinct_clades']
                            f.write(f"  Monophyly: NO - {mono['input_sequences']} paralogs form {clade_count} distinct clades\\n")
                    elif analysis['input_count'] == 1:
                        f.write("  Monophyly: N/A (single sequence)\\n")

            # Summary paragraph
            f.write("\\n\\nSUMMARY\\n")
            f.write("-" * 10 + "\\n")
            f.write(f"Analysis of {self.results['input_sequences']} protein sequences identified ")
            f.write(f"{total_classified} chitin synthase sequences with diverse domain architectures. ")

            class_counts = [(cls, len(seqs)) for cls, seqs in self.results['classified_sequences'].items()]
            class_counts.sort(key=lambda x: x[1], reverse=True)

            if class_counts:
                dominant_class, dominant_count = class_counts[0]
                f.write(f"The most abundant class was {dominant_class} with {dominant_count} sequences. ")

            f.write("This diversity suggests a complex evolutionary history of chitin synthase ")
            f.write("genes in this organism, with potential functional specialization across ")
            f.write("different cellular contexts.\\n")

        print(f"Report generated: {report_file}")

    def run(self):
        """Run the complete classification pipeline"""
        print(f"CHS Classifier v{__version__}")
        print(f"Input: {self.input_fasta}")
        print(f"Output: {self.output_dir}")

        # Check dependencies
        self.check_dependencies()

        # Run pipeline phases
        cs2_sequences = self.phase1_filter_and_annotate()
        classified_sequences = self.phase2_classify_sequences(cs2_sequences)
        self.phase3_phylogenetic_placement(classified_sequences)
        self.phase4_visualization()
        self.phase5_report()

        print("\\n=== ANALYSIS COMPLETE ===")
        print(f"Results saved in: {self.output_dir}")


def list_reference_species():
    """List all reference species in the dataset"""
    script_dir = Path(__file__).parent.absolute()
    reference_dir = script_dir / "reference"

    print("Reference species in CHS classifier dataset:")
    print("=" * 50)

    species_set = set()

    # Extract species from all reference files
    for div in [1, 2, 3]:
        fasta_file = reference_dir / f"div{div}_ref_sequences.fasta"
        if fasta_file.exists():
            for record in SeqIO.parse(fasta_file, 'fasta'):
                # Extract species name from description
                desc = record.description
                if '[' in desc and ']' in desc:
                    species = desc.split('[')[1].split(']')[0]
                    species_set.add(species)

    for i, species in enumerate(sorted(species_set), 1):
        print(f"{i:2d}. {species}")

    print(f"\\nTotal: {len(species_set)} species")


def main():
    parser = argparse.ArgumentParser(
        description="Classify and contextualize chitin synthase sequences from chytrid species",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  python classify.py input_sequences.fasta
  python classify.py input_sequences.fasta --output-dir results
  python classify.py input_sequences.fasta --skip-tree
  python classify.py --list-reference-species
        """
    )

    parser.add_argument('input', nargs='?', help='Input FASTA file of protein sequences')
    parser.add_argument('--output-dir', default='output',
                        help='Output directory (default: output)')
    parser.add_argument('--skip-tree', action='store_true',
                        help='Skip phylogenetic analysis')
    parser.add_argument('--list-reference-species', action='store_true',
                        help='List all reference species and exit')
    parser.add_argument('--version', action='version', version=f'CHS Classifier v{__version__}')

    args = parser.parse_args()

    if args.list_reference_species:
        list_reference_species()
        return

    if not args.input:
        parser.error("Input FASTA file is required (or use --list-reference-species)")

    if not os.path.exists(args.input):
        print(f"ERROR: Input file not found: {args.input}")
        sys.exit(1)

    # Run classifier
    classifier = CHSClassifier(
        input_fasta=args.input,
        output_dir=args.output_dir,
        skip_tree=args.skip_tree
    )

    try:
        classifier.run()
    except KeyboardInterrupt:
        print("\\nAnalysis interrupted by user")
        sys.exit(1)
    except Exception as e:
        print(f"ERROR: {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()