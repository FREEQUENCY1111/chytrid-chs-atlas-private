#!/usr/bin/env Rscript
#
# Comprehensive Chytrid CHS Analysis - ENHANCED VISUALIZATION VERSION
# Publication-quality phylogenetic tree visualizations with ggtree
#

# Parse command line arguments
args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0) {
  working_dir <- getwd()
} else {
  working_dir <- args[1]
}

# Check for help request
if ("--help" %in% args || "-h" %in% args) {
  cat("🌳 COMPREHENSIVE CHYTRID CHS ANALYSIS - ENHANCED VISUALIZATION\n")
  cat("============================================================\n")
  cat("Usage: Rscript comprehensive_chs_analysis_enhanced_viz.R [working_directory]\n")
  cat("Creates publication-quality phylogenetic tree visualizations\n")
  quit("no", status = 0)
}

# Set working directory
setwd(working_dir)
cat("🌳 COMPREHENSIVE CHYTRID CHS ANALYSIS - ENHANCED VISUALIZATION\n")
cat(paste(rep("=", 65), collapse = ""), "\n")
cat("Working directory:", getwd(), "\n")
cat("Analysis started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")

# Install and load packages with enhanced error handling
cat("📦 PACKAGE MANAGEMENT\n")
cat(paste(rep("=", 25), collapse = ""), "\n")

# Enhanced package installer
install_if_missing <- function(package, source = "CRAN") {
  if (!requireNamespace(package, quietly = TRUE)) {
    cat(sprintf("📦 Installing %s...\n", package))
    tryCatch({
      if (source == "Bioconductor") {
        if (!requireNamespace("BiocManager", quietly = TRUE)) {
          install.packages("BiocManager", repos = "https://cran.r-project.org")
        }
        BiocManager::install(package, ask = FALSE, update = FALSE)
      } else {
        install.packages(package, repos = "https://cran.r-project.org", dependencies = TRUE)
      }
      cat(sprintf("✅ %s installed successfully\n", package))
      return(TRUE)
    }, error = function(e) {
      cat(sprintf("❌ Failed to install %s: %s\n", package, e$message))
      return(FALSE)
    })
  } else {
    cat(sprintf("✅ %s already available\n", package))
    return(TRUE)
  }
}

# Install required packages
essential_packages <- list(
  list(name = "ggtree", source = "Bioconductor"),
  list(name = "treeio", source = "Bioconductor"),
  list(name = "ggplot2", source = "CRAN"),
  list(name = "dplyr", source = "CRAN"),
  list(name = "readr", source = "CRAN"),
  list(name = "stringr", source = "CRAN"),
  list(name = "ape", source = "CRAN"),
  list(name = "phangorn", source = "CRAN"),
  list(name = "RColorBrewer", source = "CRAN"),
  list(name = "scales", source = "CRAN"),
  list(name = "ggrepel", source = "CRAN")
)

for (pkg in essential_packages) {
  install_if_missing(pkg$name, pkg$source)
}

# Load packages
cat("\n📚 LOADING PACKAGES\n")
cat(paste(rep("=", 25), collapse = ""), "\n")

load_package <- function(pkg) {
  tryCatch({
    suppressPackageStartupMessages(library(pkg, character.only = TRUE))
    cat(sprintf("✅ %s loaded\n", pkg))
    return(TRUE)
  }, error = function(e) {
    cat(sprintf("⚠️ %s not available: %s\n", pkg, e$message))
    return(FALSE)
  })
}

# Load essential packages
essential <- c("readr", "dplyr", "stringr", "ape", "ggplot2")
for (pkg in essential) {
  if (!load_package(pkg)) {
    cat(sprintf("❌ Cannot continue without %s\n", pkg))
    quit("no", status = 1)
  }
}

# Load visualization packages
viz_packages <- c("ggtree", "treeio", "RColorBrewer", "scales", "ggrepel", "phangorn")
ggtree_available <- TRUE
for (pkg in viz_packages) {
  if (!load_package(pkg)) {
    if (pkg %in% c("ggtree", "treeio")) {
      ggtree_available <- FALSE
    }
  }
}

cat("✅ Package loading completed\n\n")

# ============================================================================
# ENHANCED VISUALIZATION FUNCTIONS
# ============================================================================

# Function to extract species from sequence names
extract_species <- function(seq_names) {
  species_list <- c()
  for (name in seq_names) {
    # Try different patterns to extract species names
    if (grepl("\\[.*\\]", name)) {
      # Extract text between brackets
      species <- str_extract(name, "\\[(.*?)\\]")
      species <- gsub("\\[|\\]", "", species)
    } else if (grepl("_", name)) {
      # Use text before underscore
      species <- str_split(name, "_")[[1]][1]
    } else {
      # Use first two words
      words <- str_split(name, "\\s+")[[1]]
      if (length(words) >= 2) {
        species <- paste(words[1:2], collapse = " ")
      } else {
        species <- words[1]
      }
    }
    species_list <- c(species_list, species)
  }
  return(species_list)
}

# Function to generate species color palette
generate_species_colors <- function(species_list) {
  unique_species <- unique(species_list)
  n_species <- length(unique_species)

  if (n_species <= 8) {
    colors <- RColorBrewer::brewer.pal(max(3, n_species), "Set1")
  } else if (n_species <= 12) {
    colors <- RColorBrewer::brewer.pal(n_species, "Set3")
  } else {
    # For many species, use a more diverse palette
    colors <- rainbow(n_species, s = 0.7, v = 0.8)
  }

  names(colors) <- unique_species
  return(colors)
}

# Function to read FASTA file
read_fasta_simple <- function(filepath) {
  if (!file.exists(filepath)) {
    cat(sprintf("❌ FASTA file not found: %s\n", filepath))
    return(NULL)
  }

  tryCatch({
    lines <- readLines(filepath)
    header_indices <- which(grepl("^>", lines))

    if (length(header_indices) == 0) {
      cat("❌ No sequences found in FASTA file\n")
      return(NULL)
    }

    sequences <- list()
    for (i in 1:length(header_indices)) {
      header <- lines[header_indices[i]]
      seq_id <- gsub("^>", "", strsplit(header, "\\s+")[[1]][1])

      start_line <- header_indices[i] + 1
      end_line <- if (i < length(header_indices)) {
        header_indices[i + 1] - 1
      } else {
        length(lines)
      }

      if (start_line <= end_line) {
        seq_lines <- lines[start_line:end_line]
        sequence <- paste(seq_lines, collapse = "")
        sequences[[seq_id]] <- sequence
      }
    }

    cat(sprintf("✅ Read %d sequences from %s\n", length(sequences), basename(filepath)))
    return(sequences)

  }, error = function(e) {
    cat(sprintf("❌ Error reading FASTA file %s: %s\n", filepath, e$message))
    return(NULL)
  })
}

# Function to create distance matrix
create_distance_matrix <- function(sequences) {
  n <- length(sequences)
  dist_mat <- matrix(0, n, n)
  seq_names <- names(sequences)

  cat(sprintf("   📏 Computing pairwise distances for %d sequences...\n", n))

  for (i in 1:(n-1)) {
    for (j in (i+1):n) {
      seq1 <- sequences[[i]]
      seq2 <- sequences[[j]]

      max_len <- max(nchar(seq1), nchar(seq2))
      seq1 <- sprintf("%-*s", max_len, seq1)
      seq2 <- sprintf("%-*s", max_len, seq2)

      chars1 <- strsplit(seq1, "")[[1]]
      chars2 <- strsplit(seq2, "")[[1]]
      differences <- sum(chars1 != chars2, na.rm = TRUE)

      distance <- differences / max_len
      dist_mat[i, j] <- distance
      dist_mat[j, i] <- distance
    }
  }

  rownames(dist_mat) <- seq_names
  colnames(dist_mat) <- seq_names
  return(as.dist(dist_mat))
}

# Enhanced tree visualization function
create_enhanced_tree_visualization <- function(tree, sequences, data, title, output_prefix, division) {
  if (!ggtree_available) {
    cat("⚠️ ggtree not available - skipping enhanced visualizations\n")
    return(FALSE)
  }

  cat(sprintf("🎨 Creating enhanced visualizations for %s\n", title))

  n_seqs <- length(tree$tip.label)
  cat(sprintf("   📊 Tree size: %d sequences\n", n_seqs))

  tryCatch({
    # Extract species information
    tip_species <- extract_species(tree$tip.label)
    species_colors <- generate_species_colors(tip_species)

    # Create a data frame for tip information
    tip_data <- data.frame(
      label = tree$tip.label,
      species = tip_species,
      stringsAsFactors = FALSE
    )

    # Determine layout based on tree size
    if (n_seqs <= 15) {
      # Small trees: detailed rectangular layout
      layout_type <- "rectangular"
      width <- 14
      height <- max(8, n_seqs * 0.5)
      tip_size <- 3
      label_offset <- 0.02

    } else if (n_seqs <= 100) {
      # Medium trees: compact rectangular layout
      layout_type <- "rectangular"
      width <- 16
      height <- max(10, n_seqs * 0.25)
      tip_size <- 2.5
      label_offset <- 0.01

    } else {
      # Large trees: circular layout
      layout_type <- "circular"
      width <- 20
      height <- 20
      tip_size <- 1.5
      label_offset <- 0.005
    }

    cat(sprintf("   🎯 Using %s layout (%d x %d)\n", layout_type, width, height))

    # Create base tree plot
    if (layout_type == "circular") {
      p <- ggtree(tree, layout = "circular") +
        geom_tiplab(size = tip_size, hjust = 0.5) +
        theme_void()
    } else {
      p <- ggtree(tree) +
        geom_tiplab(size = tip_size, hjust = -0.1) +
        theme_tree2()
    }

    # Add title and styling
    p <- p +
      ggtitle(title) +
      theme(
        plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
        plot.margin = margin(20, 20, 20, 20)
      )

    # Add species coloring if not too many species
    n_species <- length(unique(tip_species))
    if (n_species <= 20 && n_seqs <= 100) {
      cat(sprintf("   🌈 Adding species coloring (%d species)\n", n_species))

      # Create a mapping for tip colors
      tip_colors <- species_colors[tip_species]
      names(tip_colors) <- tree$tip.label

      p <- p + geom_tippoint(aes(color = I(tip_colors[label])), size = 2)

      # Add legend for species
      legend_df <- data.frame(
        species = names(species_colors),
        color = species_colors,
        stringsAsFactors = FALSE
      )

      # Add manual legend
      p <- p +
        scale_color_manual(values = species_colors, name = "Species") +
        guides(color = guide_legend(override.aes = list(size = 3)))
    }

    # Save high-resolution PNG
    png_file <- paste0(output_prefix, "_enhanced.png")
    cat(sprintf("   💾 Saving PNG: %s\n", png_file))

    ggsave(png_file, p, width = width, height = height,
           dpi = 300, bg = "white", limitsize = FALSE)

    # Save PDF version
    pdf_file <- paste0(output_prefix, "_enhanced.pdf")
    cat(sprintf("   📄 Saving PDF: %s\n", pdf_file))

    ggsave(pdf_file, p, width = width, height = height,
           device = "pdf", bg = "white")

    # Create simplified version for very large trees
    if (n_seqs > 200) {
      cat("   🔄 Creating simplified version for large tree...\n")

      # Simplified tree without tip labels
      p_simple <- ggtree(tree, layout = "circular") +
        geom_tippoint(size = 0.5, alpha = 0.7) +
        ggtitle(paste(title, "(Simplified)")) +
        theme_void() +
        theme(
          plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
          plot.margin = margin(20, 20, 20, 20)
        )

      # Save simplified version
      simple_file <- paste0(output_prefix, "_simplified.png")
      cat(sprintf("   💾 Saving simplified PNG: %s\n", simple_file))

      ggsave(simple_file, p_simple, width = 16, height = 16,
             dpi = 300, bg = "white", limitsize = FALSE)
    }

    # Create species summary plot if multiple species
    if (n_species > 1 && n_species <= 20) {
      cat("   📊 Creating species distribution summary...\n")

      species_counts <- table(tip_species)
      species_df <- data.frame(
        species = names(species_counts),
        count = as.numeric(species_counts),
        stringsAsFactors = FALSE
      )

      # Create species barplot
      p_species <- ggplot(species_df, aes(x = reorder(species, count), y = count)) +
        geom_bar(stat = "identity", fill = "steelblue", alpha = 0.7) +
        coord_flip() +
        labs(
          title = paste("Species Distribution -", title),
          x = "Species",
          y = "Number of Sequences"
        ) +
        theme_minimal() +
        theme(
          plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
          axis.text.y = element_text(size = 10)
        )

      # Save species distribution plot
      species_file <- paste0(output_prefix, "_species_dist.png")
      ggsave(species_file, p_species, width = 12, height = 8,
             dpi = 300, bg = "white")

      cat(sprintf("   📊 Species distribution saved: %s\n", species_file))
    }

    cat(sprintf("✅ Enhanced visualizations completed for Division %s\n", division))
    return(TRUE)

  }, error = function(e) {
    cat(sprintf("❌ Error creating enhanced visualizations: %s\n", e$message))
    return(FALSE)
  })
}

# Function to extract division sequences
extract_division_sequences <- function(data, division) {
  cat(sprintf("🔍 Extracting Division %s sequences...\n", division))

  div_data <- data[data$division == division, ]

  if (nrow(div_data) == 0) {
    cat(sprintf("⚠️ No sequences found for Division %s\n", division))
    return(NULL)
  }

  cat(sprintf("✅ Found %d sequences for Division %s\n", nrow(div_data), division))
  return(div_data)
}

# Enhanced phylogenetic analysis function
create_enhanced_phylo_analysis <- function(sequences, data, title, output_prefix, division) {
  cat(sprintf("🌳 Creating enhanced analysis for %s (%d sequences)\n", title, length(sequences)))

  if (length(sequences) < 3) {
    cat("⚠️ Too few sequences for tree construction (minimum 3)\n")
    return(NULL)
  }

  tryCatch({
    # Clean sequence names
    names(sequences) <- gsub("[^A-Za-z0-9_.-]", "_", names(sequences))

    # Create distance matrix
    dist_matrix <- create_distance_matrix(sequences)

    # Create neighbor-joining tree
    cat("   🌿 Building NJ tree...\n")
    tree <- nj(dist_matrix)

    # Root tree at midpoint if possible
    if (requireNamespace("phangorn", quietly = TRUE)) {
      tree <- phangorn::midpoint(tree)
    }

    # Save Newick tree
    tree_file <- paste0(output_prefix, "_tree.nwk")
    write.tree(tree, file = tree_file)
    cat(sprintf("💾 Tree saved: %s\n", tree_file))

    # Create enhanced visualizations
    viz_success <- create_enhanced_tree_visualization(tree, sequences, data, title, output_prefix, division)

    if (viz_success) {
      cat(sprintf("🎨 Enhanced visualizations completed for %s\n", title))
    }

    return(tree)

  }, error = function(e) {
    cat(sprintf("❌ Error in enhanced phylogenetic analysis: %s\n", e$message))
    return(NULL)
  })
}

# ============================================================================
# MAIN ANALYSIS
# ============================================================================

cat("📊 DATA INPUT\n")
cat(paste(rep("=", 15), collapse = ""), "\n")

# Define file paths
file_paths <- list(
  fasta = "phase1_qc/cs2_positive.fasta",
  metadata = "phase2_isoforms/master_metadata_table.csv",
  domains = "phase3_domains/comprehensive_domain_table.csv"
)

# Check for required files
missing_files <- c()
for (name in names(file_paths)) {
  if (!file.exists(file_paths[[name]])) {
    missing_files <- c(missing_files, file_paths[[name]])
  }
}

if (length(missing_files) > 0) {
  cat("❌ Missing required files:\n")
  for (file in missing_files) {
    cat(sprintf("   • %s\n", file))
  }
  cat("Please ensure the Python pipeline has been run successfully.\n")
  quit("no", status = 1)
}

# Read pipeline output files
cat("📂 Reading pipeline output files...\n")

metadata <- tryCatch({
  read_csv(file_paths$metadata, show_col_types = FALSE)
}, error = function(e) {
  cat(sprintf("❌ Error reading metadata: %s\n", e$message))
  quit("no", status = 1)
})

domain_data <- tryCatch({
  read_csv(file_paths$domains, show_col_types = FALSE)
}, error = function(e) {
  cat(sprintf("❌ Error reading domain data: %s\n", e$message))
  quit("no", status = 1)
})

sequences <- read_fasta_simple(file_paths$fasta)
if (is.null(sequences)) {
  quit("no", status = 1)
}

cat(sprintf("✅ Data loading complete: %d sequences\n", length(sequences)))

# Merge data
data <- domain_data %>%
  left_join(metadata, by = "seq_id")

cat(sprintf("✅ Merged dataset: %d records\n", nrow(data)))

cat("\n🌳 ENHANCED PHYLOGENETIC ANALYSIS\n")
cat(paste(rep("=", 35), collapse = ""), "\n")

# Process each division
divisions <- unique(data$division)
divisions <- divisions[!is.na(divisions) & divisions != ""]

cat(sprintf("Found %d divisions: %s\n\n", length(divisions), paste(divisions, collapse = ", ")))

# Create trees for each division
tree_count <- 0
viz_count <- 0

for (division in divisions) {
  cat(paste(rep("-", 60), collapse = ""), "\n")
  cat(sprintf("🔍 PROCESSING DIVISION %s\n", division))
  cat(paste(rep("-", 60), collapse = ""), "\n")

  # Extract division sequences
  div_data <- extract_division_sequences(data, division)

  if (is.null(div_data) || nrow(div_data) == 0) {
    cat(sprintf("⚠️ Skipping Division %s (no sequences)\n\n", division))
    next
  }

  if (nrow(div_data) < 3) {
    cat(sprintf("⚠️ Skipping Division %s (too few sequences: %d)\n\n", division, nrow(div_data)))
    next
  }

  # Get sequences for this division
  div_sequence_ids <- div_data$seq_id
  div_sequences <- sequences[names(sequences) %in% div_sequence_ids]

  if (length(div_sequences) < 3) {
    cat(sprintf("⚠️ Warning: Found %d sequences in data but only %d in FASTA\n",
                nrow(div_data), length(div_sequences)))
    if (length(div_sequences) < 3) {
      cat("⚠️ Too few sequences for tree construction\n\n")
      next
    }
  }

  # Create enhanced tree analysis
  title <- sprintf("Division %s Phylogenetic Tree (%d sequences)", division, length(div_sequences))
  output_prefix <- sprintf("division_%s", division)

  tree <- create_enhanced_phylo_analysis(div_sequences, div_data, title, output_prefix, division)

  if (!is.null(tree)) {
    cat(sprintf("✅ Division %s analysis completed successfully\n", division))
    tree_count <- tree_count + 1
    if (ggtree_available) {
      viz_count <- viz_count + 1
    }
  } else {
    cat(sprintf("❌ Failed to complete Division %s analysis\n", division))
  }

  cat("\n")
}

# Final summary
cat(paste(rep("=", 65), collapse = ""), "\n")
cat("🎯 ENHANCED ANALYSIS COMPLETE\n")
cat(paste(rep("=", 65), collapse = ""), "\n")
cat("📊 Summary:\n")
cat(sprintf("   • Total sequences processed: %d\n", length(sequences)))
cat(sprintf("   • Divisions analyzed: %s\n", paste(divisions, collapse = ", ")))
cat(sprintf("   • Trees generated: %d\n", tree_count))
cat(sprintf("   • Enhanced visualizations: %d\n", viz_count))
cat("   • Output files:\n")
cat("     - *.nwk (Newick trees)\n")
cat("     - *_enhanced.png (high-res visualizations)\n")
cat("     - *_enhanced.pdf (vector graphics)\n")
cat("     - *_species_dist.png (species distribution)\n")
cat("     - *_simplified.png (for large trees)\n")

if (ggtree_available) {
  cat("\n🎉 Enhanced phylogenetic visualization analysis completed successfully!\n")
  cat("📊 Publication-quality figures ready for use!\n")
} else {
  cat("\n⚠️ ggtree not available - basic tree files generated without enhanced visualizations\n")
}
