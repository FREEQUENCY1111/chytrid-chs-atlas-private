#!/usr/bin/env python3
"""
NCBI Protein IPG Mapper
Maps protein sequences to genomic coordinates using NCBI's IPG database
"""

import argparse
import os
import sys
import time
import requests
import xml.etree.ElementTree as ET
from pathlib import Path
from Bio import SeqIO
import pandas as pd
from urllib.parse import quote
import logging

# Set up logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

class NCBIProteinIPGMapper:
    def __init__(self, email, delay=0.5):
        self.email = email
        self.delay = delay  # Delay between requests to be respectful
        self.base_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
        self.session = requests.Session()

        # Set user agent
        self.session.headers.update({
            'User-Agent': f'NCBI-IPG-Mapper/1.0 (email: {email})'
        })

    def extract_accessions_from_fasta(self, fasta_file):
        """Extract protein accessions from FASTA headers"""
        accessions = []
        descriptions = {}

        logger.info(f"Reading sequences from {fasta_file}")

        for record in SeqIO.parse(fasta_file, 'fasta'):
            # Extract accession from sequence ID
            seq_id = record.id
            accession = seq_id.split('.')[0] if '.' in seq_id else seq_id
            accessions.append(accession)
            descriptions[accession] = record.description

        logger.info(f"Extracted {len(accessions)} protein accessions")
        return accessions, descriptions

    def get_ipg_data(self, protein_accession):
        """Get IPG data for a protein accession"""
        try:
            # Use IPG search
            url = f"{self.base_url}esearch.fcgi"
            params = {
                'db': 'ipg',
                'term': f'{protein_accession}[accession]',
                'retmax': '1',
                'email': self.email
            }

            response = self.session.get(url, params=params)
            response.raise_for_status()

            # Parse search results
            root = ET.fromstring(response.text)
            id_list = root.find('.//IdList')

            if id_list is None or len(id_list) == 0:
                return None

            ipg_id = id_list.find('Id').text

            # Get IPG summary
            url = f"{self.base_url}efetch.fcgi"
            params = {
                'db': 'ipg',
                'id': ipg_id,
                'rettype': 'ipg',
                'retmode': 'xml',
                'email': self.email
            }

            response = self.session.get(url, params=params)
            response.raise_for_status()

            return self.parse_ipg_xml(response.text)

        except Exception as e:
            logger.error(f"Error fetching IPG data for {protein_accession}: {e}")
            return None

    def parse_ipg_xml(self, xml_text):
        """Parse IPG XML response to extract genomic coordinates"""
        try:
            root = ET.fromstring(xml_text)

            results = []

            for ipg in root.findall('.//IPGReport'):
                protein = ipg.find('.//Product')
                if protein is None:
                    continue

                protein_acc = protein.get('accver', '')
                protein_name = protein.get('name', '')
                organism = protein.get('org', '')
                taxonomy_id = protein.get('taxid', '')

                # Find genomic sequences
                for product_set in ipg.findall('.//ProteinList/Protein/CDSList/CDS'):
                    nucleotide_acc = product_set.get('accver', '')
                    start = product_set.get('start', '')
                    stop = product_set.get('stop', '')
                    strand = product_set.get('strand', '')
                    assembly = product_set.get('assembly', '')

                    results.append({
                        'protein_accession': protein_acc,
                        'protein_name': protein_name,
                        'organism_name': organism,
                        'taxonomy_id': taxonomy_id,
                        'nucleotide_accession': nucleotide_acc,
                        'cds_start': start,
                        'cds_stop': stop,
                        'strand': strand,
                        'assembly_accession': assembly
                    })

            return results if results else None

        except Exception as e:
            logger.error(f"Error parsing IPG XML: {e}")
            return None

    def map_proteins_to_coordinates(self, accessions, output_file, summary_file):
        """Map protein accessions to genomic coordinates"""

        logger.info(f"Starting coordinate mapping for {len(accessions)} proteins")

        results = []
        failed_mappings = []

        for i, accession in enumerate(accessions, 1):
            logger.info(f"Processing {accession} ({i}/{len(accessions)})")

            ipg_data = self.get_ipg_data(accession)

            if ipg_data:
                for record in ipg_data:
                    results.append(record)
                logger.info(f"✅ Found {len(ipg_data)} coordinate records for {accession}")
            else:
                failed_mappings.append(accession)
                logger.warning(f"❌ No coordinates found for {accession}")

            # Rate limiting
            time.sleep(self.delay)

            # Progress update every 50 sequences
            if i % 50 == 0:
                success_rate = ((i - len(failed_mappings)) / i) * 100
                logger.info(f"Progress: {i}/{len(accessions)} ({success_rate:.1f}% success rate)")

        # Save results
        if results:
            df = pd.DataFrame(results)
            df.to_csv(output_file, sep='\t', index=False)
            logger.info(f"✅ Saved {len(results)} coordinate records to {output_file}")
        else:
            logger.error("❌ No successful mappings found")

        # Save summary
        self.generate_summary(len(accessions), len(results), failed_mappings, summary_file)

        return results, failed_mappings

    def generate_summary(self, total_proteins, total_coordinates, failed_mappings, summary_file):
        """Generate summary statistics"""

        success_rate = ((total_proteins - len(failed_mappings)) / total_proteins) * 100 if total_proteins > 0 else 0

        summary = f"""NCBI Protein Coordinate Mapping Summary
{'='*50}

Input Statistics:
- Total protein accessions: {total_proteins}

Mapping Results:
- Successful mappings: {total_proteins - len(failed_mappings)}
- Failed mappings: {len(failed_mappings)}
- Success rate: {success_rate:.1f}%
- Total coordinate records: {total_coordinates}

Failed Mappings:
{chr(10).join(failed_mappings[:20])}
{f'... and {len(failed_mappings) - 20} more' if len(failed_mappings) > 20 else ''}

Generated: {time.strftime('%Y-%m-%d %H:%M:%S')}
"""

        with open(summary_file, 'w') as f:
            f.write(summary)

        logger.info(f"📊 Summary saved to {summary_file}")
        print(f"\n📊 MAPPING SUMMARY:")
        print(f"   Success rate: {success_rate:.1f}% ({total_proteins - len(failed_mappings)}/{total_proteins})")
        print(f"   Coordinate records: {total_coordinates}")

def main():
    parser = argparse.ArgumentParser(description='Map protein sequences to genomic coordinates using NCBI IPG')
    parser.add_argument('fasta_file', help='Input FASTA file with protein sequences')
    parser.add_argument('-o', '--output', default='protein_coordinates.tsv',
                        help='Output TSV file (default: protein_coordinates.tsv)')
    parser.add_argument('--summary', default='mapping_summary.txt',
                        help='Summary file (default: mapping_summary.txt)')
    parser.add_argument('--email', help='Email address for NCBI API (can also use NCBI_EMAIL env var)')
    parser.add_argument('--delay', type=float, default=0.5,
                        help='Delay between API requests in seconds (default: 0.5)')

    args = parser.parse_args()

    # Get email from args or environment
    email = args.email or os.environ.get('NCBI_EMAIL')
    if not email:
        print("❌ Error: Email required for NCBI API. Use --email or set NCBI_EMAIL environment variable.")
        sys.exit(1)

    # Check input file
    if not Path(args.fasta_file).exists():
        print(f"❌ Error: Input file not found: {args.fasta_file}")
        sys.exit(1)

    # Initialize mapper
    mapper = NCBIProteinIPGMapper(email, delay=args.delay)

    # Extract accessions
    accessions, descriptions = mapper.extract_accessions_from_fasta(args.fasta_file)

    if not accessions:
        print("❌ Error: No protein accessions found in FASTA file")
        sys.exit(1)

    # Run mapping
    results, failed = mapper.map_proteins_to_coordinates(accessions, args.output, args.summary)

    if results:
        print(f"✅ Mapping completed successfully!")
        print(f"   Results: {args.output}")
        print(f"   Summary: {args.summary}")
    else:
        print(f"❌ Mapping failed - no results obtained")
        sys.exit(1)

if __name__ == "__main__":
    main()