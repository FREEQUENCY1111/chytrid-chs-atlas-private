#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ape)
  library(ggplot2)
  library(ggtree)
  library(grid)
  library(phangorn)
})

repo_root <- normalizePath(getwd(), mustWork = TRUE)
trees_qc_dir <- file.path(repo_root, "trees_qc")
figures_dir <- file.path(repo_root, "figures_clean")
morning_dir <- file.path(repo_root, "morning_review_package")
atlas_tip_dir <- "/tmp/chs_atlas_build_hmm_v6_final/atlas_phylogeny_run_20260309T150144Z_5c0319db/tip_metadata"
classifier_delta_path <- file.path(
  repo_root,
  "chytrid-chs-atlas-private",
  "output",
  "classifier_validation_20260310",
  "classifier_delta_report.tsv"
)

dir.create(figures_dir, showWarnings = FALSE, recursive = TRUE)

read_tsv <- function(path) {
  read.delim(
    path,
    sep = "\t",
    header = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    quote = "",
    comment.char = ""
  )
}

write_tsv <- function(df, path) {
  write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}

blank_to_na <- function(x) {
  x[x %in% c("", "NA")] <- NA_character_
  x
}

first_non_missing <- function(...) {
  values <- list(...)
  out <- values[[1]]
  if (length(values) == 1) {
    return(out)
  }
  for (idx in 2:length(values)) {
    repl <- values[[idx]]
    use_repl <- is.na(out) | out == ""
    out[use_repl] <- repl[use_repl]
  }
  out
}

parse_support_label <- function(labels) {
  labels <- as.character(labels)
  if (length(labels) == 0) {
    return(data.frame(
      sh_alrt = numeric(),
      ufboot = numeric(),
      support_label = character(),
      stringsAsFactors = FALSE
    ))
  }
  parse_one <- function(label) {
    if (is.na(label) || label == "" || label == "NA") {
      return(c(NA_real_, NA_real_, NA_character_))
    }
    parts <- strsplit(label, "/", fixed = TRUE)[[1]]
    if (length(parts) == 1) {
      sh <- suppressWarnings(as.numeric(parts[1]))
      return(c(sh, NA_real_, label))
    }
    sh <- suppressWarnings(as.numeric(parts[1]))
    uf <- suppressWarnings(as.numeric(parts[2]))
    c(sh, uf, paste0(parts[1], "/", parts[2]))
  }
  parsed <- t(vapply(labels, parse_one, FUN.VALUE = c(NA_real_, NA_real_, NA_character_)))
  data.frame(
    sh_alrt = suppressWarnings(as.numeric(parsed[, 1])),
    ufboot = suppressWarnings(as.numeric(parsed[, 2])),
    support_label = parsed[, 3],
    stringsAsFactors = FALSE
  )
}

read_alignment_stats <- function(path) {
  lines <- readLines(path, warn = FALSE)
  if (length(lines) == 0) {
    return(data.frame())
  }
  header_idx <- grep("^>", lines)
  if (length(header_idx) == 0) {
    return(data.frame())
  }
  seq_names <- sub("^>", "", lines[header_idx])
  seq_names <- sub(" .*", "", seq_names)
  seq_starts <- header_idx + 1
  seq_ends <- c(header_idx[-1] - 1, length(lines))
  seqs <- mapply(
    function(start, end) {
      if (start > end) {
        return("")
      }
      paste(lines[start:end], collapse = "")
    },
    seq_starts,
    seq_ends,
    USE.NAMES = FALSE
  )
  if (length(seqs) == 0) {
    return(data.frame())
  }
  aln_length <- nchar(seqs[[1]])
  gap_fraction <- vapply(
    seqs,
    function(seq) {
      chars <- strsplit(seq, "", fixed = TRUE)[[1]]
      sum(chars %in% c("-", ".")) / length(chars)
    },
    numeric(1)
  )
  ungapped_length <- vapply(
    seqs,
    function(seq) nchar(gsub("[-.]", "", seq)),
    integer(1)
  )
  data.frame(
    sequence_id = seq_names,
    alignment_length = rep(aln_length, length(seq_names)),
    ungapped_length = ungapped_length,
    gap_fraction = gap_fraction,
    stringsAsFactors = FALSE
  )
}

display_state <- function(canonical_class, internal_class, fallback_class = NA_character_) {
  canonical_class <- blank_to_na(canonical_class)
  internal_class <- blank_to_na(internal_class)
  fallback_class <- blank_to_na(fallback_class)
  out <- canonical_class
  use_internal <- is.na(out)
  out[use_internal] <- internal_class[use_internal]
  use_fallback <- is.na(out)
  out[use_fallback] <- fallback_class[use_fallback]
  out
}

safe_midpoint <- function(tree) {
  rooted <- tryCatch(midpoint(tree), error = function(e) tree)
  ladderize(rooted, right = FALSE)
}

build_tip_metadata <- function() {
  master <- read_tsv(file.path(morning_dir, "TABLES", "ENDOBIOTICUM_MASTER_TABLE.tsv"))
  reps <- read_tsv(file.path(morning_dir, "TABLES", "ENDOBIOTICUM_REPRESENTATIVES.tsv"))
  delta <- read_tsv(classifier_delta_path)

  div1_meta <- read_tsv(file.path(atlas_tip_dir, "i_ii_iii_cs2.tip_metadata.tsv"))
  div2_meta <- rbind(
    read_tsv(file.path(atlas_tip_dir, "iv_cs2.tip_metadata.tsv")),
    read_tsv(file.path(atlas_tip_dir, "v_vii_cs2.tip_metadata.tsv")),
    read_tsv(file.path(atlas_tip_dir, "v_vii_like_cs2.tip_metadata.tsv"))
  )
  div3_meta <- read_tsv(file.path(atlas_tip_dir, "vi_cs2.tip_metadata.tsv"))

  master_small <- master[, c(
    "sequence_id",
    "canonical_class",
    "internal_provisional_class",
    "confidence",
    "motif_profile",
    "notes"
  )]
  names(master_small) <- c(
    "sequence_id",
    "canonical_class_master",
    "internal_master",
    "confidence_master",
    "motif_profile_master",
    "notes_master"
  )

  reps_small <- reps[, c("sequence_id", "representative_role")]
  delta_small <- delta[, c(
    "sequence_id",
    "new_canonical_class",
    "new_internal_provisional_class",
    "new_confidence",
    "motif_profile",
    "phylogenetic_consistency_flag",
    "notes"
  )]

  combine_meta <- function(df, division_name) {
    out <- merge(df, delta_small, by = "sequence_id", all.x = TRUE, sort = FALSE)
    out <- merge(out, master_small, by = "sequence_id", all.x = TRUE, sort = FALSE)
    out <- merge(out, reps_small, by = "sequence_id", all.x = TRUE, sort = FALSE)
    out$is_endobioticum <- out$sequence_id %in% master$sequence_id
    out$species[out$is_endobioticum] <- "Synchytrium endobioticum"
    out$canonical_class <- first_non_missing(
      blank_to_na(out$canonical_class_master),
      blank_to_na(out$new_canonical_class),
      blank_to_na(ifelse(out$chs_class %in% c("I/II/III", "V/VII", "VI"), out$chs_class, NA_character_))
    )
    out$internal_provisional_class <- first_non_missing(
      blank_to_na(out$internal_master),
      blank_to_na(out$new_internal_provisional_class)
    )
    out$confidence <- first_non_missing(blank_to_na(out$confidence_master), blank_to_na(out$new_confidence), blank_to_na(out$class_call_confidence))
    out$motif_profile_current <- first_non_missing(blank_to_na(out$motif_profile_master), blank_to_na(out$motif_profile))
    out$notes_current <- first_non_missing(blank_to_na(out$notes_master), blank_to_na(out$notes))
    out$current_state <- display_state(out$canonical_class, out$internal_provisional_class, out$chs_class)
    out$division <- division_name
    out$label <- out$sequence_id
    out$is_representative <- !is.na(out$representative_role)
    out
  }

  endo_only <- merge(master, reps_small, by = "sequence_id", all.x = TRUE, sort = FALSE)
  endo_only$species <- "Synchytrium endobioticum"
  endo_only$current_state <- display_state(endo_only$canonical_class, endo_only$internal_provisional_class, NA_character_)
  endo_only$label <- endo_only$sequence_id
  endo_only$is_endobioticum <- TRUE
  endo_only$is_representative <- !is.na(endo_only$representative_role)
  endo_only$motif_profile_current <- endo_only$motif_profile
  endo_only$notes_current <- endo_only$notes
  endo_only$phylogenetic_consistency_flag <- endo_only$phylogenetic_consistency_flag
  endo_only$division <- "Endobioticum only"

  list(
    master = master,
    reps = reps,
    div1 = combine_meta(div1_meta, "Division 1"),
    div2 = combine_meta(div2_meta, "Division 2"),
    div3 = combine_meta(div3_meta, "Division 3"),
    endo = endo_only
  )
}

build_tree_bundle <- function(tree_path, alignment_path, tip_meta, tree_name) {
  tree <- read.tree(tree_path)
  tree <- safe_midpoint(tree)
  support <- parse_support_label(tree$node.label)
  if (nrow(support) == 0) {
    support$node <- integer()
  } else {
    support$node <- seq_len(tree$Nnode) + length(tree$tip.label)
  }
  alignment_stats <- read_alignment_stats(alignment_path)
  edge_df <- data.frame(
    parent = tree$edge[, 1],
    child = tree$edge[, 2],
    branch_length = tree$edge.length,
    stringsAsFactors = FALSE
  )
  tip_edges <- merge(
    data.frame(child = seq_len(length(tree$tip.label)), sequence_id = tree$tip.label, stringsAsFactors = FALSE),
    edge_df,
    by = "child",
    all.x = TRUE,
    sort = FALSE
  )
  tip_edges <- merge(tip_edges, support[, c("node", "support_label", "sh_alrt", "ufboot")], by.x = "parent", by.y = "node", all.x = TRUE, sort = FALSE)
  tip_edges <- merge(tip_edges, alignment_stats, by = "sequence_id", all.x = TRUE, sort = FALSE)
  tip_edges <- merge(tip_edges, tip_meta, by = "sequence_id", all.x = TRUE, sort = FALSE)
  tip_edges$tree_name <- tree_name
  list(tree = tree, support = support, tip_edges = tip_edges, alignment_stats = alignment_stats, tip_meta = tip_meta)
}

long_branch_reason <- function(df, median_ungapped) {
  reason <- rep("divergent sequence", nrow(df))
  keep <- rep("keep", nrow(df))
  justification <- rep("Retained in the full and presentation trees.", nrow(df))

  trunc_like <- !is.na(df$gap_fraction) & df$gap_fraction >= 0.45
  short_like <- !is.na(df$ungapped_length) & df$ungapped_length < (median_ungapped * 0.6)
  weak_support <- !is.na(df$ufboot) & df$ufboot < 95
  comparator <- !is.na(df$representative_role) & df$representative_role == "external_vi"
  representative <- !is.na(df$representative_role) & df$representative_role != "external_vi"
  endobioticum <- !is.na(df$is_endobioticum) & df$is_endobioticum

  reason[trunc_like | short_like] <- "truncation or poor alignment overlap"
  reason[!trunc_like & !short_like & weak_support] <- "divergent sequence with weak local support"
  reason[comparator] <- "intentional external comparator"
  reason[representative] <- "selected representative sequence"
  reason[endobioticum & !representative] <- "endobioticum focal tip retained for biological context"

  removable <- !comparator & !representative & !endobioticum & (trunc_like | short_like)
  keep[removable] <- "remove_from_presentation_only"
  justification[removable] <- "Removed only from the pruned presentation tree because the long terminal branch is paired with high gap content or a short aligned span, which compresses the rest of the tree without adding focal biological context."
  justification[comparator] <- "Retained because ABK35072.1 is the intentional external Division 3 comparator."
  justification[representative] <- "Retained because the tip is a selected representative used in the supervisor-facing narrative."
  justification[endobioticum & !representative] <- "Retained because all endobioticum tips remain part of the focal species story."

  list(reason = reason, keep = keep, justification = justification)
}

audit_long_branches <- function(bundle) {
  empty_audit <- data.frame(
    sequence_id = character(),
    tree_name = character(),
    branch_length = numeric(),
    terminal_or_internal = character(),
    alignment_length = numeric(),
    gap_fraction = numeric(),
    support_label = character(),
    class_state = character(),
    motif_profile_current = character(),
    representative_or_comparator_status = character(),
    likely_reason = character(),
    keep_remove_decision = character(),
    decision_justification = character(),
    stringsAsFactors = FALSE
  )
  tips <- bundle$tip_edges
  if (nrow(tips) == 0) {
    return(empty_audit)
  }
  q1 <- unname(quantile(tips$branch_length, 0.25, na.rm = TRUE))
  q3 <- unname(quantile(tips$branch_length, 0.75, na.rm = TRUE))
  threshold <- q3 + 3 * (q3 - q1)
  outliers <- tips[tips$branch_length > threshold, , drop = FALSE]
  if (bundle$tip_edges$tree_name[1] == "division3" && "ABK35072.1" %in% tips$sequence_id) {
    abk <- tips[tips$sequence_id == "ABK35072.1", , drop = FALSE]
    outliers <- unique(rbind(outliers, abk))
  }
  if (nrow(outliers) == 0) {
    return(empty_audit)
  }
  median_ungapped <- median(tips$ungapped_length, na.rm = TRUE)
  decisions <- long_branch_reason(outliers, median_ungapped)
  outliers$terminal_or_internal <- "terminal"
  outliers$class_state <- outliers$current_state
  outliers$representative_or_comparator_status <- ifelse(
    is.na(outliers$representative_role),
    "none",
    outliers$representative_role
  )
  outliers$likely_reason <- decisions$reason
  outliers$keep_remove_decision <- decisions$keep
  outliers$decision_justification <- decisions$justification
  outliers <- outliers[order(-outliers$branch_length), ]
  outliers[, c(
    "sequence_id",
    "tree_name",
    "branch_length",
    "terminal_or_internal",
    "alignment_length",
    "gap_fraction",
    "support_label",
    "class_state",
    "motif_profile_current",
    "representative_or_comparator_status",
    "likely_reason",
    "keep_remove_decision",
    "decision_justification"
  )]
}

label_sizes <- function(n_tips, qc = FALSE, endo_only = FALSE) {
  if (endo_only) {
    return(list(non = 2.9, endo = 3.1, rep = 3.4, support = if (qc) 2.3 else 2.6, point = 2.2))
  }
  if (n_tips >= 600) {
    return(list(non = 1.1, endo = 1.35, rep = 1.5, support = if (qc) 1.0 else 1.2, point = 1.0))
  }
  if (n_tips >= 400) {
    return(list(non = 1.3, endo = 1.55, rep = 1.7, support = if (qc) 1.1 else 1.3, point = 1.1))
  }
  if (n_tips >= 150) {
    return(list(non = 1.7, endo = 2.0, rep = 2.2, support = if (qc) 1.5 else 1.7, point = 1.4))
  }
  list(non = 2.7, endo = 3.0, rep = 3.2, support = if (qc) 2.0 else 2.4, point = 2.0)
}

plot_dimensions <- function(n_tips, endo_only = FALSE) {
  if (endo_only) {
    return(list(width = 11, height = 8))
  }
  height <- if (n_tips >= 600) 44 else if (n_tips >= 400) 34 else if (n_tips >= 150) 20 else 10
  width <- if (n_tips >= 400) 22 else if (n_tips >= 150) 18 else 12
  list(width = width, height = height)
}

add_endo_brackets <- function(plot_obj, plot_data) {
  display_map <- c(
    "I/II/III" = "I/II/III",
    "INTERNAL_PROVISIONAL:IV-like" = "IV-like",
    "V/VII" = "V/VII",
    "INTERNAL_PROVISIONAL:V/VII-like" = "V/VII-like"
  )
  tip_rows <- plot_data[plot_data$isTip, , drop = FALSE]
  max_x <- max(plot_data$x, na.rm = TRUE)
  bracket_x <- max_x * 1.10
  tick_x <- max_x * 1.13
  text_x <- max_x * 1.16
  for (state in names(display_map)) {
    y_vals <- tip_rows$y[tip_rows$current_state == state]
    if (length(y_vals) == 0) {
      next
    }
    y_low <- min(y_vals)
    y_high <- max(y_vals)
    y_mid <- mean(c(y_low, y_high))
    plot_obj <- plot_obj +
      annotate("segment", x = bracket_x, xend = bracket_x, y = y_low, yend = y_high, linewidth = 0.35, color = "#333333") +
      annotate("segment", x = bracket_x, xend = tick_x, y = y_low, yend = y_low, linewidth = 0.35, color = "#333333") +
      annotate("segment", x = bracket_x, xend = tick_x, y = y_high, yend = y_high, linewidth = 0.35, color = "#333333") +
      annotate("text", x = text_x, y = y_mid, label = display_map[[state]], hjust = 0, fontface = "bold", size = 3.2, color = "#222222")
  }
  plot_obj
}

render_tree <- function(bundle, title, output_prefix, qc = FALSE, prune_ids = character(), endo_only = FALSE) {
  tree <- bundle$tree
  if (length(prune_ids) > 0) {
    tree <- drop.tip(tree, prune_ids)
  }
  tree <- safe_midpoint(tree)
  support <- parse_support_label(tree$node.label)
  if (nrow(support) == 0) {
    support$node <- integer()
  } else {
    support$node <- seq_len(tree$Nnode) + length(tree$tip.label)
  }

  meta <- bundle$tip_meta[bundle$tip_meta$sequence_id %in% tree$tip.label, , drop = FALSE]
  meta <- meta[match(tree$tip.label, meta$sequence_id), , drop = FALSE]
  meta$label <- meta$sequence_id
  meta$is_endobioticum <- ifelse(is.na(meta$is_endobioticum), FALSE, meta$is_endobioticum)
  meta$is_representative <- ifelse(is.na(meta$is_representative), FALSE, meta$is_representative)

  sizes <- label_sizes(length(tree$tip.label), qc = qc, endo_only = endo_only)
  dims <- plot_dimensions(length(tree$tip.label), endo_only = endo_only)
  tip_offset <- max(tree$edge.length, na.rm = TRUE) * if (endo_only) 0.04 else 0.015

  plot_meta <- meta[, c("label", "is_endobioticum", "is_representative", "representative_role", "current_state")]
  p <- ggtree(tree, size = if (length(tree$tip.label) >= 400) 0.2 else 0.28) %<+% plot_meta
  support_idx <- match(p$data$node, support$node)
  p$data$sh_alrt <- support$sh_alrt[support_idx]
  p$data$ufboot <- support$ufboot[support_idx]
  p$data$support_label <- support$support_label[support_idx]

  support_keep <- rep(FALSE, nrow(p$data))
  support_labels <- p$data$support_label
  if (qc) {
    support_keep <- !p$data$isTip & !is.na(p$data$support_label)
  } else {
    support_keep <- !p$data$isTip & !is.na(p$data$support_label) &
      (( !is.na(p$data$sh_alrt) & p$data$sh_alrt >= 80) | (!is.na(p$data$ufboot) & p$data$ufboot >= 95))
  }

  p <- p +
    ggtitle(title) +
    geom_tree(linewidth = if (length(tree$tip.label) >= 400) 0.18 else 0.25, color = "#444444") +
    geom_tiplab(
      aes(subset = isTip & !is_endobioticum, label = label),
      size = sizes$non,
      color = "#333333",
      hjust = 0,
      offset = tip_offset,
      align = TRUE,
      linesize = 0
    ) +
    geom_tiplab(
      aes(subset = isTip & is_endobioticum & !is_representative, label = label),
      geom = "label",
      size = sizes$endo,
      color = "#0b5d1e",
      fill = adjustcolor("white", alpha.f = 0.88),
      label.padding = unit(0.08, "lines"),
      fontface = "plain",
      hjust = 0,
      offset = tip_offset,
      align = TRUE
    ) +
    geom_tiplab(
      aes(subset = isTip & is_representative, label = label),
      geom = "label",
      size = sizes$rep,
      color = "#0b5d1e",
      fill = adjustcolor("#f3fff4", alpha.f = 0.96),
      label.padding = unit(0.10, "lines"),
      fontface = "bold",
      hjust = 0,
      offset = tip_offset,
      align = TRUE
    ) +
    geom_tippoint(
      aes(subset = isTip & is_endobioticum),
      color = "#0b5d1e",
      size = sizes$point
    ) +
    geom_text2(
      aes(subset = support_keep, label = support_label),
      size = sizes$support,
      color = "#555555",
      hjust = -0.15,
      vjust = -0.25
    ) +
    geom_treescale(linesize = 0.35, fontsize = 2.6, x = 0, y = 1) +
    theme_tree() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = if (endo_only) 14 else 13),
      plot.margin = margin(10, 40, 10, 10),
      legend.position = "none"
    ) +
    coord_cartesian(clip = "off")

  max_x <- max(p$data$x, na.rm = TRUE)
  if (endo_only) {
    p <- add_endo_brackets(p, p$data)
  }
  p <- p + xlim(0, max_x * if (endo_only) 1.35 else 1.20)

  ggsave(paste0(output_prefix, ".pdf"), plot = p, width = dims$width, height = dims$height, units = "in", device = "pdf", limitsize = FALSE)
  ggsave(paste0(output_prefix, ".png"), plot = p, width = dims$width, height = dims$height, units = "in", dpi = 300, limitsize = FALSE, bg = "white")
}

meta_bundle <- build_tip_metadata()
bundles <- list(
  division1 = build_tree_bundle(
    file.path(trees_qc_dir, "division1_iqtree.treefile"),
    file.path(trees_qc_dir, "inputs", "division1.aligned.fasta"),
    meta_bundle$div1,
    "division1"
  ),
  division2 = build_tree_bundle(
    file.path(trees_qc_dir, "division2_iqtree.treefile"),
    file.path(trees_qc_dir, "inputs", "division2.aligned.fasta"),
    meta_bundle$div2,
    "division2"
  ),
  division3 = build_tree_bundle(
    file.path(trees_qc_dir, "division3_iqtree.treefile"),
    file.path(trees_qc_dir, "inputs", "division3.aligned.fasta"),
    meta_bundle$div3,
    "division3"
  ),
  endobioticum_only = build_tree_bundle(
    file.path(trees_qc_dir, "endobioticum_only_iqtree.treefile"),
    file.path(trees_qc_dir, "inputs", "endobioticum_only.aligned.fasta"),
    meta_bundle$endo,
    "endobioticum_only"
  )
)

audit_rows <- do.call(rbind, lapply(bundles, audit_long_branches))
if (is.null(audit_rows)) {
  audit_rows <- data.frame()
}
if (nrow(audit_rows) > 0) {
  audit_rows <- audit_rows[order(audit_rows$tree_name, -audit_rows$branch_length), ]
}
write_tsv(audit_rows, file.path(trees_qc_dir, "long_branch_audit.tsv"))

decision_rows <- audit_rows[, c("sequence_id", "tree_name", "keep_remove_decision", "decision_justification")]
write_tsv(decision_rows, file.path(trees_qc_dir, "long_branch_decisions.tsv"))

prune_ids <- split(
  audit_rows$sequence_id[audit_rows$keep_remove_decision == "remove_from_presentation_only"],
  audit_rows$tree_name[audit_rows$keep_remove_decision == "remove_from_presentation_only"]
)

render_tree(bundles$division1, "Division 1 CHS Tree", file.path(figures_dir, "division1_full_qc"), qc = TRUE)
render_tree(bundles$division1, "Division 1 CHS Tree", file.path(figures_dir, "division1_presentation"), qc = FALSE)
if (!is.null(prune_ids$division1) && length(prune_ids$division1) > 0) {
  render_tree(bundles$division1, "Division 1 CHS Tree", file.path(figures_dir, "division1_presentation_pruned"), qc = FALSE, prune_ids = prune_ids$division1)
}

render_tree(bundles$division2, "Division 2 CHS Tree", file.path(figures_dir, "division2_full_qc"), qc = TRUE)
render_tree(bundles$division2, "Division 2 CHS Tree", file.path(figures_dir, "division2_presentation"), qc = FALSE)
if (!is.null(prune_ids$division2) && length(prune_ids$division2) > 0) {
  render_tree(bundles$division2, "Division 2 CHS Tree", file.path(figures_dir, "division2_presentation_pruned"), qc = FALSE, prune_ids = prune_ids$division2)
}

render_tree(bundles$division3, "Division 3 CHS Tree", file.path(figures_dir, "division3_full_qc"), qc = TRUE)
render_tree(bundles$division3, "Division 3 CHS Tree", file.path(figures_dir, "division3_presentation"), qc = FALSE)
if (!is.null(prune_ids$division3) && length(prune_ids$division3) > 0) {
  render_tree(bundles$division3, "Division 3 CHS Tree", file.path(figures_dir, "division3_presentation_pruned"), qc = FALSE, prune_ids = prune_ids$division3)
}

render_tree(bundles$endobioticum_only, "Endobioticum CHS Tree", file.path(figures_dir, "endobioticum_only_full_qc"), qc = TRUE, endo_only = TRUE)
render_tree(bundles$endobioticum_only, "Endobioticum CHS Tree", file.path(figures_dir, "endobioticum_only_presentation"), qc = FALSE, endo_only = TRUE)
if (!is.null(prune_ids$endobioticum_only) && length(prune_ids$endobioticum_only) > 0) {
  render_tree(bundles$endobioticum_only, "Endobioticum CHS Tree", file.path(figures_dir, "endobioticum_only_presentation_pruned"), qc = FALSE, prune_ids = prune_ids$endobioticum_only, endo_only = TRUE)
}
