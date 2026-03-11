#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(ape))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) {
  stop("Usage: prepare_iqtree_start_tree.R <alignment_fasta> <source_tree> <output_tree>")
}

alignment_fasta <- args[[1]]
source_tree <- args[[2]]
output_tree <- args[[3]]

seqs <- read.FASTA(alignment_fasta, type = "AA")
keep_ids <- names(seqs)[!duplicated(unname(seqs))]

tree <- read.tree(source_tree)
extra_tips <- setdiff(tree$tip.label, keep_ids)
if (length(extra_tips) > 0) {
  tree <- drop.tip(tree, extra_tips)
}

missing_tips <- setdiff(keep_ids, tree$tip.label)
if (length(missing_tips) > 0) {
  stop(
    "Starting tree still missing alignment tips after pruning: ",
    paste(missing_tips, collapse = ", ")
  )
}

tree <- keep.tip(tree, keep_ids)
write.tree(tree, file = output_tree)
