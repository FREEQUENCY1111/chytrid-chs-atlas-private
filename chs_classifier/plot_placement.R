#!/usr/bin/env Rscript
# Phylogenetic placement visualization for CHS classifier
# Usage: Rscript plot_placement.R <tree_file> <input_seq_ids_file> <division_number> <output_dir>

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 4) {
  cat("Usage: Rscript plot_placement.R <tree_file> <input_seq_ids_file> <division_number> <output_dir>\\n")
  quit(status = 1)
}

tree_file <- args[1]
input_ids_file <- args[2]
division <- as.numeric(args[3])
output_dir <- args[4]

# Load required libraries
suppressMessages({
  library(ggtree)
  library(treeio)
  library(ggplot2)
  library(dplyr)
})

# Define class colors (same as reference)
class_colors <- c(
  "I/II/III" = "#2196F3",
  "IV" = "#4CAF50",
  "V/VII" = "#FF9800",
  "V/VII-like" = "#FFB74D",
  "VI" = "#9C27B0"
)

# Function to extract organism and class from tip labels
extract_tip_info <- function(tip_label) {
  # Format: Organism_name__CLASS__ACCESSION.VERSION
  if (grepl("__", tip_label)) {
    parts <- strsplit(tip_label, "__")[[1]]
    if (length(parts) >= 3) {
      organism <- gsub("_", " ", parts[1])
      class <- parts[2]
      return(list(organism = organism, class = class))
    }
  }
  # Fallback for input sequences (just accession)
  return(list(organism = gsub("_", " ", tip_label), class = "Unknown"))
}

cat(sprintf("Processing Division %d phylogenetic placement...\\n", division))

# Read tree
tree <- read.newick(tree_file)
cat(sprintf("Tree loaded: %d tips\\n", length(tree$tip.label)))

# Read input sequence IDs
input_ids <- readLines(input_ids_file)
input_ids <- trimws(input_ids[input_ids != ""])
cat(sprintf("Input sequences: %d\\n", length(input_ids)))

# Create tip data
tip_data <- data.frame(
  label = tree$tip.label,
  stringsAsFactors = FALSE
)

# Extract organism names and classes
for (i in 1:nrow(tip_data)) {
  tip_info <- extract_tip_info(tip_data$label[i])
  tip_data$organism[i] <- tip_info$organism
  tip_data$class[i] <- tip_info$class
}

# Mark input sequences - match by accession number
tip_data$is_input <- FALSE
for (i in 1:nrow(tip_data)) {
  # Extract accession from tip label (format: Organism__CLASS__ACCESSION)
  if (grepl("__", tip_data$label[i])) {
    parts <- strsplit(tip_data$label[i], "__")[[1]]
    if (length(parts) >= 3) {
      accession <- parts[3]
      tip_data$is_input[i] <- accession %in% input_ids
    }
  } else {
    # Direct match for simple labels
    tip_data$is_input[i] <- tip_data$label[i] %in% input_ids
  }
}

# For input sequences, override class to highlight them
tip_data$display_class <- tip_data$class
tip_data$display_class[tip_data$is_input] <- "input_species"

cat(sprintf("Tip data created: %d reference, %d input\\n",
           sum(!tip_data$is_input), sum(tip_data$is_input)))

# Calculate figure dimensions
n_tips <- nrow(tip_data)
fig_height <- max(10, n_tips * 0.25)
fig_width <- 12

# Create base plot
p <- ggtree(tree) %<+% tip_data +
  theme_tree2() +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA)
  )

# Add tip labels
p <- p + geom_tiplab(
  aes(label = organism,
      color = display_class,
      fontface = ifelse(is_input, "bold", "italic"),
      size = ifelse(is_input, 5, 3.5)),
  hjust = 0,
  offset = max(tree$edge.length) * 0.02
) + scale_size_identity()

# Add tip points for input sequences (triangles)
p <- p + geom_tippoint(
  aes(color = display_class,
      shape = ifelse(is_input, "triangle", "circle"),
      size = ifelse(is_input, 3, 1.5)),
  alpha = 0.8
)

# Color scale including input highlighting
all_colors <- c(class_colors, "input_species" = "#FF0000")
p <- p + scale_color_manual(
  values = all_colors,
  name = "CHS Class",
  na.value = "black",
  labels = c(names(class_colors), "Query species")
)

# Scale for shapes with legend
p <- p + scale_shape_manual(
  values = c("triangle" = 17, "circle" = 16),
  name = "Sequence Type",
  labels = c("● Reference", "▲ Query"),
  guide = guide_legend(override.aes = list(size = 3))
)

# Add support values if present
if (!is.null(tree$node.label)) {
  support_values <- suppressWarnings(as.numeric(tree$node.label))
  high_supports <- !is.na(support_values) & support_values >= 0.7

  if (sum(high_supports) > 0) {
    p <- p + geom_nodelab(
      aes(label = ifelse(!is.na(as.numeric(label)) & as.numeric(label) >= 0.7,
                        sprintf("%.2f", as.numeric(label)), "")),
      size = 2.5,
      hjust = -0.1,
      vjust = 0.5,
      color = "#555555"
    )
    cat(sprintf("Added %d support values (≥0.7)\\n", sum(high_supports)))
  }
}

# Add horizontal space and scale bar
p <- p + hexpand(0.5) +
  geom_treescale(x = 0, y = 1, fontsize = 3, linesize = 1)

# Add title
title_map <- c(
  "1" = "Division 1: Class I/II/III",
  "2" = "Division 2: Classes IV, V/VII, V/VII-like",
  "3" = "Division 3: Class VI"
)
plot_title <- title_map[as.character(division)]

p <- p + ggtitle(plot_title) +
  theme(plot.title = element_text(size = 12, hjust = 0.5))

# Configure legends
p <- p + theme(
  legend.position = c(0.85, 0.2),
  legend.box = "vertical",
  legend.spacing.y = unit(0.5, "cm"),
  legend.key.size = unit(0.5, "cm")
)

# Save plot
output_file <- file.path(output_dir, sprintf("div%d_placement.png", division))
ggsave(output_file, plot = p, width = fig_width, height = fig_height, dpi = 300)

cat(sprintf("✅ Placement visualization saved: %s\\n", output_file))

# Summary
ref_count <- sum(!tip_data$is_input)
input_count <- sum(tip_data$is_input)
cat(sprintf("Summary: %d reference sequences, %d input sequences\\n", ref_count, input_count))