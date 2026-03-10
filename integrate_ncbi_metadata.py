#!/usr/bin/env python3
"""
Integrate NCBI Protein Coordinates with CHS Pipeline Metadata
Merges genomic coordinate data with existing domain detection and classification results
"""

import pandas as pd
import numpy as np
import argparse
from pathlib import Path
import logging

# Set up logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

class NCBIMetadataIntegrator:
    def __init__(self):
        self.coordinate_data = None
        self.pipeline_data = None
        self.integrated_data = None

    def load_coordinate_data(self, coordinate_file):
        """Load NCBI coordinate mapping results"""
        logger.info(f"Loading NCBI coordinate data from {coordinate_file}")

        try:
            self.coordinate_data = pd.read_csv(coordinate_file, sep='\t')
            logger.info(f"✅ Loaded {len(self.coordinate_data)} coordinate records")

            # Show data overview
            logger.info(f"Columns: {list(self.coordinate_data.columns)}")

            if not self.coordinate_data.empty:
                # Summary statistics
                unique_proteins = self.coordinate_data['protein_accession'].nunique()
                unique_organisms = self.coordinate_data['organism_name'].nunique()
                unique_assemblies = self.coordinate_data['assembly_accession'].nunique()

                logger.info(f"Summary: {unique_proteins} unique proteins, "
                           f"{unique_organisms} organisms, {unique_assemblies} assemblies")

            return True

        except Exception as e:
            logger.error(f"❌ Failed to load coordinate data: {e}")
            return False

    def load_pipeline_metadata(self, metadata_file):
        """Load existing CHS pipeline metadata"""
        logger.info(f"Loading pipeline metadata from {metadata_file}")

        try:
            self.pipeline_data = pd.read_csv(metadata_file)
            logger.info(f"✅ Loaded {len(self.pipeline_data)} pipeline records")

            # Show data overview
            logger.info(f"Columns: {list(self.pipeline_data.columns)}")

            if not self.pipeline_data.empty:
                # Check for accession column
                accession_cols = [col for col in self.pipeline_data.columns
                                if 'accession' in col.lower() or 'seq_id' in col.lower()]
                logger.info(f"Potential accession columns: {accession_cols}")

            return True

        except Exception as e:
            logger.error(f"❌ Failed to load pipeline metadata: {e}")
            return False

    def extract_accession_from_seqid(self, seq_id):
        """Extract accession from sequence ID (handle versioned accessions)"""
        if pd.isna(seq_id):
            return None

        # Handle different formats: KAJ3224057.1, KAJ3224057, etc.
        accession = str(seq_id)

        # Remove version if present for matching
        base_accession = accession.split('.')[0] if '.' in accession else accession

        return base_accession

    def prepare_coordinate_data_for_merge(self):
        """Prepare coordinate data for merging"""
        logger.info("Preparing coordinate data for merging...")

        # Create base accession column for matching
        self.coordinate_data['base_accession'] = self.coordinate_data['protein_accession'].apply(
            lambda x: x.split('.')[0] if '.' in str(x) else str(x)
        )

        # Remove duplicates, keeping first occurrence
        before_dedup = len(self.coordinate_data)
        self.coordinate_data = self.coordinate_data.drop_duplicates(subset=['base_accession'], keep='first')
        after_dedup = len(self.coordinate_data)

        if before_dedup != after_dedup:
            logger.info(f"Removed {before_dedup - after_dedup} duplicate protein mappings")

        return True

    def integrate_data(self, accession_column='seq_id'):
        """Integrate coordinate data with pipeline metadata"""
        logger.info("Integrating NCBI coordinates with pipeline metadata...")

        # Prepare pipeline data
        self.pipeline_data['base_accession'] = self.pipeline_data[accession_column].apply(
            self.extract_accession_from_seqid
        )

        # Merge data
        self.integrated_data = self.pipeline_data.merge(
            self.coordinate_data,
            on='base_accession',
            how='left',
            suffixes=('', '_ncbi')
        )

        # Add coordinate availability flag
        self.integrated_data['has_coordinates'] = ~self.integrated_data['nucleotide_accession'].isna()

        # Reorder columns to put coordinate info after existing columns
        coordinate_columns = [
            'organism_name', 'taxonomy_id', 'nucleotide_accession',
            'cds_start', 'cds_stop', 'strand', 'assembly_accession', 'has_coordinates'
        ]

        other_columns = [col for col in self.integrated_data.columns
                        if col not in coordinate_columns + ['base_accession']]

        final_columns = other_columns + coordinate_columns
        self.integrated_data = self.integrated_data[final_columns]

        logger.info(f"✅ Integration complete: {len(self.integrated_data)} total records")

        return True

    def generate_validation_report(self):
        """Generate validation report comparing pipeline vs NCBI data"""
        logger.info("Generating validation report...")

        report = {
            'total_sequences': len(self.integrated_data),
            'coordinates_found': self.integrated_data['has_coordinates'].sum(),
            'coordinates_missing': (~self.integrated_data['has_coordinates']).sum(),
            'success_rate': (self.integrated_data['has_coordinates'].sum() / len(self.integrated_data)) * 100,
            'species_comparison': {},
            'taxonomy_coverage': {},
            'genomic_coverage': {}
        }

        # Calculate success rate
        logger.info(f"📊 Coordinate mapping success: {report['success_rate']:.1f}% "
                   f"({report['coordinates_found']}/{report['total_sequences']})")

        # Species comparison (if species column exists in pipeline data)
        if 'species' in self.integrated_data.columns:
            # Compare pipeline species vs NCBI organism names
            coord_data = self.integrated_data[self.integrated_data['has_coordinates']]

            if len(coord_data) > 0:
                species_matches = []
                for _, row in coord_data.iterrows():
                    pipeline_species = str(row['species']).lower() if pd.notna(row['species']) else ''
                    ncbi_organism = str(row['organism_name']).lower() if pd.notna(row['organism_name']) else ''

                    # Simple species name matching
                    match = pipeline_species in ncbi_organism or ncbi_organism in pipeline_species
                    species_matches.append(match)

                species_match_rate = (sum(species_matches) / len(species_matches)) * 100
                report['species_comparison'] = {
                    'total_compared': len(species_matches),
                    'matches': sum(species_matches),
                    'match_rate': species_match_rate
                }

                logger.info(f"🔬 Species name consistency: {species_match_rate:.1f}% "
                           f"({sum(species_matches)}/{len(species_matches)})")

        # Taxonomy coverage
        if report['coordinates_found'] > 0:
            coord_data = self.integrated_data[self.integrated_data['has_coordinates']]
            unique_taxa = coord_data['taxonomy_id'].nunique()
            unique_organisms = coord_data['organism_name'].nunique()
            unique_assemblies = coord_data['assembly_accession'].nunique()

            report['taxonomy_coverage'] = {
                'unique_taxonomy_ids': unique_taxa,
                'unique_organisms': unique_organisms,
                'unique_assemblies': unique_assemblies
            }

            logger.info(f"🧬 Taxonomy coverage: {unique_taxa} taxa, "
                       f"{unique_organisms} organisms, {unique_assemblies} assemblies")

        # Genomic coordinate statistics
        if report['coordinates_found'] > 0:
            coord_data = self.integrated_data[self.integrated_data['has_coordinates']]

            # Convert coordinates to numeric
            coord_data_clean = coord_data.copy()
            coord_data_clean['cds_start'] = pd.to_numeric(coord_data_clean['cds_start'], errors='coerce')
            coord_data_clean['cds_stop'] = pd.to_numeric(coord_data_clean['cds_stop'], errors='coerce')

            # Calculate gene lengths
            valid_coords = coord_data_clean.dropna(subset=['cds_start', 'cds_stop'])
            if len(valid_coords) > 0:
                gene_lengths = abs(valid_coords['cds_stop'] - valid_coords['cds_start'])

                report['genomic_coverage'] = {
                    'valid_coordinates': len(valid_coords),
                    'mean_gene_length': gene_lengths.mean(),
                    'median_gene_length': gene_lengths.median(),
                    'min_gene_length': gene_lengths.min(),
                    'max_gene_length': gene_lengths.max()
                }

                logger.info(f"📐 Gene length stats: mean={gene_lengths.mean():.0f}bp, "
                           f"median={gene_lengths.median():.0f}bp")

        return report

    def save_integrated_data(self, output_file):
        """Save integrated metadata to file"""
        logger.info(f"Saving integrated data to {output_file}")

        try:
            self.integrated_data.to_csv(output_file, index=False)
            logger.info(f"✅ Saved {len(self.integrated_data)} records to {output_file}")
            return True

        except Exception as e:
            logger.error(f"❌ Failed to save integrated data: {e}")
            return False

    def save_validation_report(self, report, report_file):
        """Save validation report to file"""
        logger.info(f"Saving validation report to {report_file}")

        try:
            with open(report_file, 'w') as f:
                f.write("NCBI COORDINATE INTEGRATION VALIDATION REPORT\n")
                f.write("=" * 60 + "\n\n")

                f.write(f"SUMMARY STATISTICS\n")
                f.write("-" * 20 + "\n")
                f.write(f"Total sequences: {report['total_sequences']}\n")
                f.write(f"Coordinates found: {report['coordinates_found']}\n")
                f.write(f"Coordinates missing: {report['coordinates_missing']}\n")
                f.write(f"Success rate: {report['success_rate']:.1f}%\n\n")

                if report['species_comparison']:
                    f.write(f"SPECIES NAME COMPARISON\n")
                    f.write("-" * 25 + "\n")
                    sc = report['species_comparison']
                    f.write(f"Sequences compared: {sc['total_compared']}\n")
                    f.write(f"Species matches: {sc['matches']}\n")
                    f.write(f"Match rate: {sc['match_rate']:.1f}%\n\n")

                if report['taxonomy_coverage']:
                    f.write(f"TAXONOMY COVERAGE\n")
                    f.write("-" * 18 + "\n")
                    tc = report['taxonomy_coverage']
                    f.write(f"Unique taxonomy IDs: {tc['unique_taxonomy_ids']}\n")
                    f.write(f"Unique organisms: {tc['unique_organisms']}\n")
                    f.write(f"Unique assemblies: {tc['unique_assemblies']}\n\n")

                if report['genomic_coverage']:
                    f.write(f"GENOMIC COORDINATES\n")
                    f.write("-" * 20 + "\n")
                    gc = report['genomic_coverage']
                    f.write(f"Valid coordinates: {gc['valid_coordinates']}\n")
                    f.write(f"Mean gene length: {gc['mean_gene_length']:.0f} bp\n")
                    f.write(f"Median gene length: {gc['median_gene_length']:.0f} bp\n")
                    f.write(f"Range: {gc['min_gene_length']:.0f} - {gc['max_gene_length']:.0f} bp\n\n")

                f.write(f"Generated: {pd.Timestamp.now().strftime('%Y-%m-%d %H:%M:%S')}\n")

            logger.info(f"✅ Validation report saved to {report_file}")
            return True

        except Exception as e:
            logger.error(f"❌ Failed to save validation report: {e}")
            return False

def main():
    parser = argparse.ArgumentParser(description='Integrate NCBI coordinates with CHS pipeline metadata')
    parser.add_argument('coordinate_file', help='NCBI coordinate mapping TSV file')
    parser.add_argument('metadata_file', help='CHS pipeline metadata CSV file')
    parser.add_argument('-o', '--output', default='enhanced_master_metadata.csv',
                        help='Output enhanced metadata file (default: enhanced_master_metadata.csv)')
    parser.add_argument('--accession_column', default='seq_id',
                        help='Column name containing protein accessions (default: seq_id)')
    parser.add_argument('--validation_report', default='integration_validation_report.txt',
                        help='Validation report file (default: integration_validation_report.txt)')

    args = parser.parse_args()

    # Check input files
    for file_path in [args.coordinate_file, args.metadata_file]:
        if not Path(file_path).exists():
            logger.error(f"❌ Input file not found: {file_path}")
            return False

    # Initialize integrator
    integrator = NCBIMetadataIntegrator()

    # Load data
    if not integrator.load_coordinate_data(args.coordinate_file):
        return False

    if not integrator.load_pipeline_metadata(args.metadata_file):
        return False

    # Prepare and integrate
    integrator.prepare_coordinate_data_for_merge()

    if not integrator.integrate_data(args.accession_column):
        return False

    # Generate validation
    report = integrator.generate_validation_report()

    # Save results
    if not integrator.save_integrated_data(args.output):
        return False

    if not integrator.save_validation_report(report, args.validation_report):
        return False

    print(f"\n✅ Integration completed successfully!")
    print(f"   Enhanced metadata: {args.output}")
    print(f"   Validation report: {args.validation_report}")
    print(f"   Success rate: {report['success_rate']:.1f}%")

    return True

if __name__ == "__main__":
    success = main()
    exit(0 if success else 1)