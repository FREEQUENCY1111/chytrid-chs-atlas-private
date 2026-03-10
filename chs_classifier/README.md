# CHS Classifier

A standalone tool for classifying and contextualizing chitin synthase sequences from chytrid species. This tool automatically identifies chitin synthase genes from protein sequences, classifies them based on domain architecture, and places them in phylogenetic context using a comprehensive reference dataset.

## What it does

CHS Classifier takes a FASTA file of protein sequences from your target chytrid organism and performs a complete chitin synthase analysis pipeline. It filters sequences by length and domain content, classifies them into established chitin synthase classes (I/II/III, IV, V/VII, V/VII-like, VI) based on domain architecture, builds phylogenetic trees for evolutionary context, and generates a comprehensive report suitable for research publications. The tool includes a curated reference dataset of 69 chytrid species representing the full diversity of known chitin synthase classes.

## Dependencies and Installation

### Using Conda (Recommended)

Create a new conda environment with all dependencies:

```bash
# Create environment
conda create -n chs_classifier python=3.8

# Activate environment
conda activate chs_classifier

# Install bioinformatics tools
conda install -c bioconda hmmer mafft fasttree

# Install R and ggtree for phylogenetic visualization
conda install -c conda-forge r-base
Rscript -e 'install.packages("BiocManager"); BiocManager::install(c("ggtree", "treeio", "ggplot2", "dplyr"))'

# Install Python dependencies
pip install -r requirements.txt
```

### Manual Installation

If you prefer manual installation, ensure you have:

- **Python 3.7+** with BioPython
- **HMMER 3.0+** (hmmscan)
- **MAFFT** (multiple sequence alignment)
- **FastTree** (phylogenetic tree construction)
- **R 4.0+** with ggtree package (for visualization)

## Usage Examples

### Basic Usage

Classify chitin synthase sequences from your organism:

```bash
python classify.py my_protein_sequences.fasta
```

### Advanced Usage

Specify output directory and skip phylogenetic analysis:

```bash
python classify.py sequences.fasta --output-dir my_analysis --skip-tree
```

### List Reference Species

See all 69 reference species in the dataset:

```bash
python classify.py --list-reference-species
```

## Input Requirements

- **Input file**: FASTA format protein sequences
- **Minimum length**: 200 amino acids (shorter sequences are filtered out)
- **Content**: Any protein sequences from your organism (tool will identify chitin synthases)

## Output Files

The tool creates an output directory with the following files:

### Classification Results
- `species_report.txt` - Comprehensive analysis report
- `cs2_sequences.fasta` - Identified chitin synthase sequences

### Domain Analysis
- `cytb5_hits.txt` - Cytochrome b5 domain predictions
- `dek_hits.txt` - DEK domain predictions

### Phylogenetic Analysis (if not skipped)
- `div1_tree.nwk` - Division 1 phylogenetic tree (Newick format)
- `div2_tree.nwk` - Division 2 phylogenetic tree
- `div3_tree.nwk` - Division 3 phylogenetic tree
- `div*_combined.fasta` - Combined sequences used for tree building
- `div*_aligned.fasta` - Multiple sequence alignments

### Visualization (planned)
- `div*_tree.png` - Tree visualizations with highlighted input sequences

## Classification Framework

The tool classifies chitin synthases into established classes based on domain architecture:

| Class | Domain Architecture | Division | Typical Function |
|-------|-------------------|----------|-----------------|
| I/II/III | CS1N + CS2 | 1 | Cell wall synthesis |
| IV | Cyt-b5 + CS2 | 2 | Specialized membrane functions |
| V/VII | MMD + DEK + Cyt-b5 + CS2 | 2 | Complex regulation |
| V/VII-like | Partial V/VII domains + CS2 | 2 | Modified V/VII function |
| VI | CS2 only | 3 | Core chitin synthesis |

### Domain Abbreviations
- **CS1N**: Chitin synthase 1 N-terminal domain
- **CS2**: Chitin synthase 2 catalytic domain
- **Cyt-b5**: Cytochrome b5-like domain
- **MMD**: Myosin motor domain
- **DEK**: DEK C-terminal domain

## Reference Dataset

The tool includes a curated reference dataset of:
- **69 chytrid species** representing major taxonomic groups
- **58 chitin synthase sequences** across all known classes
- **Phylogenetic trees** for each division rooted and validated
- **HMM profiles** optimized for chytrid-specific domain detection

Key reference species include model organisms like *Batrachochytrium dendrobatidis*, *Spizellomyces punctatus*, and representatives from Chytridiomycota, Neocallimastigomycota, and basal fungal lineages.

## Interpreting Results

### Species Report

The `species_report.txt` file contains:

1. **Input Summary**: Total sequences analyzed and filtering statistics
2. **Class Breakdown**: Number of sequences in each chitin synthase class
3. **Domain Architecture**: Detailed domain composition for each sequence
4. **Phylogenetic Context**: Nearest reference species and monophyly analysis
5. **Research Summary**: Plain-English paragraph suitable for publications

### Phylogenetic Analysis

Trees place your sequences in evolutionary context:
- **Reference sequences** are colored by class (blue, green, orange, purple)
- **Your sequences** are highlighted in red with distinctive markers
- **Branch support** values indicate confidence in relationships

## Citation

If you use CHS Classifier in your research, please cite:

```
CHS Classifier: A tool for chitin synthase classification and phylogenetic placement in chytrid fungi.
[Citation to be added upon publication]
```

## Troubleshooting

### Common Issues

**"Missing required tools"**: Install dependencies using conda as described above.

**"No sequences with CS2 domain"**: Your input may not contain chitin synthases, or sequences may be too short (minimum 200 aa).

**"HMMER search failed"**: Check that input sequences are in valid FASTA format with protein sequences.

### Getting Help

For questions or issues:
1. Check that all dependencies are installed correctly
2. Verify input FASTA format is valid
3. Try running with `--skip-tree` to isolate phylogenetic issues

## License

[License information to be added]

## Version History

- v1.0.0 - Initial release with full classification and phylogenetic analysis pipeline