# R/07_cluster_k_sweep.R
# Purpose:
#   1) Build logFC matrix, scale rows, run hierarchical clustering (Ward.D2)
#   2) Sweep k = 2:5 — compute silhouette + within-cluster SSE (elbow)
#   3) Auto-generate trajectory plots for each k (spaghetti+mean AND mean±95% CI)
#   4) Bootstrap stability assessment for the chosen k (config$clustering$k)
#      using conditional pairwise co-clustering frequencies.
#
# IMPORTANT BOOTSTRAP NOTE:
#   Probes are resampled with replacement. Therefore, a probe pair should only
#   be evaluated in replicates where BOTH probes are represented. Stability is
#   calculated as:
#
#       # replicates where both probes appear AND co-cluster
#       --------------------------------------------------
#       # replicates where both probes appear
#
#   Duplicate copies of the same probe within a bootstrap replicate are reduced
#   to one probe-level cluster assignment using the unique modal cluster. If a
#   probe has a tied modal assignment, it is excluded from that replicate.
#
# Reads:
#   - intermediate/config.rds
#   - intermediate/results_all.rds
#   - intermediate/contrasts.rds
#   - intermediate/gene_sets.rds
#
# Writes:
#   - intermediate/clustering_inputs.rds
#   - results/tables/k_sweep_metrics.csv
#   - intermediate/k_sweep_assignments.rds
#   - results/figures/k_sweep/
#   - intermediate/bootstrap_co_matrix_k4.rds
#   - intermediate/bootstrap_pair_presence_k4.rds
#   - intermediate/cluster_stability_k4.rds
#   - results/tables/cluster_stability_k4.csv
#   - results/tables/bootstrap_pair_presence_summary_k4.csv
#   - results/figures/k_sweep/bootstrap_stability_heatmap_k4.png

# -----------------------------
# 0) Libraries
# -----------------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(purrr)
  library(cluster)   # silhouette()
})

# -----------------------------
# 1) Load artifacts
# -----------------------------
config <- readRDS(file.path("intermediate", "config.rds"))
paths             <- config$paths
time_levels_hours <- config$time_levels_hours
k_range           <- 2:5

results_all   <- readRDS(file.path(paths$intermediate_dir, "results_all.rds"))
contrasts_obj <- readRDS(file.path(paths$intermediate_dir, "contrasts.rds"))
gene_sets     <- readRDS(file.path(paths$intermediate_dir, "gene_sets.rds"))

dir.create(paths$figures_dir,      showWarnings = FALSE, recursive = TRUE)
dir.create(paths$tables_dir,       showWarnings = FALSE, recursive = TRUE)
dir.create(paths$intermediate_dir, showWarnings = FALSE, recursive = TRUE)
out_dir <- file.path(paths$figures_dir, "k_sweep")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# -----------------------------
# 2) Build logFC matrix and scaled matrix from scratch
# -----------------------------
# The clustering universe is the union of probes significant in at least one
# Diet × Time contrast. Once a probe enters this universe, its ACTUAL limma
# logFC estimate is retained for every contrast regardless of significance in
# that individual contrast.

deg_probes <- gene_sets$all_deg_probes
message("DEP universe for sweep: ", length(deg_probes), " probes")

lfc_long <- results_all %>%
  dplyr::select(ProbeName, contrast, logFC) %>%
  dplyr::filter(ProbeName %in% deg_probes) %>%
  dplyr::group_by(ProbeName, contrast) %>%
  dplyr::summarise(logFC = dplyr::first(logFC), .groups = "drop")

lfc_wide <- lfc_long %>%
  tidyr::pivot_wider(names_from = contrast, values_from = logFC)

logFC_mat <- lfc_wide %>%
  tibble::column_to_rownames("ProbeName") %>%
  as.matrix()

# Handle genuinely missing estimates only.
na_count <- sum(is.na(logFC_mat))
message("Missing logFC values before imputation: ", na_count)
if (na_count > 0) {
  message("Imputing ", na_count, " NA values in logFC matrix to 0.")
  logFC_mat[is.na(logFC_mat)] <- 0
}

# Row-wise scaling emphasizes trajectory shape rather than response magnitude.
scaled_mat <- t(scale(t(logFC_mat)))
n_zero_var <- sum(is.na(rowSums(scaled_mat)))
if (n_zero_var > 0) {
  message(n_zero_var, " probes have zero variance — set to 0 after scaling.")
  scaled_mat[is.na(scaled_mat)] <- 0
}

message("logFC matrix: ", nrow(logFC_mat), " probes x ", ncol(logFC_mat), " contrasts")

# -----------------------------
# 3) Contrast metadata for ordering and plotting
# -----------------------------
contrast_key <- contrasts_obj$contrast_key %>%
  dplyr::filter(is_estimable) %>%
  dplyr::select(diet, time_h, contrast_name) %>%
  dplyr::mutate(
    diet   = factor(diet,   levels = c("low", "high")),
    time_h = factor(time_h, levels = time_levels_hours, ordered = TRUE)
  )

# Diet color palette and labels
diet_colors <- c("high" = "#D55E00", "low" = "#0072B2")
diet_labels <- c("high" = "High resource", "low" = "Low resource")

# Ensure columns are ordered by time then diet.
ordered_contrasts <- contrast_key %>%
  dplyr::arrange(time_h, diet) %>%
  dplyr::pull(contrast_name)
ordered_contrasts <- ordered_contrasts[ordered_contrasts %in% colnames(logFC_mat)]

if (length(ordered_contrasts) >= 2) {
  logFC_mat  <- logFC_mat[,  ordered_contrasts, drop = FALSE]
  scaled_mat <- scaled_mat[, ordered_contrasts, drop = FALSE]
}

# -----------------------------
# 4) Build hierarchical clustering
# -----------------------------
message("Building hierarchical clustering (Ward.D2, Euclidean)...")
dmat <- dist(scaled_mat, method = "euclidean")
hc   <- hclust(dmat, method = "ward.D2")

# -----------------------------
# 5) Metric helpers + cluster-label stabilisation
# -----------------------------
# Anchor labels to mean logFC at the strongest contrast so labels remain
# consistent across k values and re-runs.
stabilise_cluster_labels <- function(clusters, logFC_mat,
                                     anchor_contrast = "high.1h.virus_vs_ctrl") {
  if (!anchor_contrast %in% colnames(logFC_mat)) {
    warning("Anchor contrast '", anchor_contrast,
            "' not found — cluster labels left as-is.")
    return(as.integer(clusters))
  }

  anchor_means <- tapply(logFC_mat[, anchor_contrast],
                         clusters, mean, na.rm = TRUE)
  new_order <- rank(anchor_means, ties.method = "first")
  as.integer(new_order[as.character(clusters)])
}

within_sse <- function(mat, clusters) {
  cl  <- as.integer(clusters)
  sse <- 0

  for (ki in sort(unique(cl))) {
    idx <- which(cl == ki)
    if (length(idx) <= 1) next

    sub <- mat[idx, , drop = FALSE]
    cen <- colMeans(sub)

    sse <- sse + sum(rowSums(
      (sub - matrix(cen,
                    nrow = nrow(sub),
                    ncol = ncol(sub),
                    byrow = TRUE))^2
    ))
  }

  sse
}

mean_sil <- function(clusters, d) {
  sil <- cluster::silhouette(as.integer(clusters), d)
  mean(sil[, 3])
}

# -----------------------------
# 6) Prepare base long table for plotting
# -----------------------------
plot_df_base <- results_all %>%
  dplyr::filter(ProbeName %in% deg_probes) %>%
  dplyr::select(ProbeName, contrast, logFC) %>%
  dplyr::left_join(
    contrast_key,
    by = c("contrast" = "contrast_name")
  ) %>%
  dplyr::filter(!is.na(diet), !is.na(time_h)) %>%
  dplyr::mutate(
    diet   = factor(diet,   levels = c("low", "high")),
    time_h = factor(time_h, levels = time_levels_hours, ordered = TRUE)
  )

# -----------------------------
# 7) Sweep k
# -----------------------------
metrics     <- list()
assignments <- list()

for (k in k_range) {
  message("Processing k = ", k)

  clusters <- as.integer(cutree(hc, k = k))
  clusters <- stabilise_cluster_labels(clusters, logFC_mat)

  cl_df <- tibble::tibble(
    ProbeName = rownames(scaled_mat),
    cluster   = factor(clusters, levels = sort(unique(clusters)))
  )
  assignments[[paste0("k", k)]] <- cl_df

  # Metrics
  sse <- within_sse(scaled_mat, clusters)
  sil <- mean_sil(clusters, dmat)

  metrics[[paste0("k", k)]] <- tibble::tibble(
    k               = k,
    n_clusters      = length(unique(clusters)),
    within_sse      = sse,
    mean_silhouette = sil
  )

  message("  SSE = ", round(sse, 1),
          "  |  Mean silhouette = ", round(sil, 4))
  message("  Cluster sizes: ", paste(table(clusters), collapse = " / "))

  # Join assignments for plotting.
  plot_df <- plot_df_base %>%
    dplyr::left_join(cl_df, by = "ProbeName") %>%
    dplyr::filter(!is.na(cluster))

  cluster_summary <- plot_df %>%
    dplyr::group_by(cluster, diet, time_h) %>%
    dplyr::summarise(
      n_probes   = dplyr::n_distinct(ProbeName),
      mean_logFC = mean(logFC, na.rm = TRUE),
      sd_logFC   = sd(logFC, na.rm = TRUE),
      se         = sd_logFC / sqrt(n_probes),
      ci95       = 1.96 * se,
      .groups    = "drop"
    )

  # Plot 1: spaghetti + mean (raw logFC)
  p_spaghetti <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(x = time_h, y = logFC)
  ) +
    ggplot2::geom_line(
      ggplot2::aes(group = ProbeName, color = diet),
      alpha = 0.06, linewidth = 0.35
    ) +
    ggplot2::geom_line(
      data = cluster_summary,
      ggplot2::aes(y = mean_logFC, group = diet, color = diet),
      linewidth = 1.1
    ) +
    ggplot2::geom_point(
      data = cluster_summary,
      ggplot2::aes(y = mean_logFC, color = diet),
      size = 1.6
    ) +
    ggplot2::facet_wrap(~ cluster, ncol = 2, scales = "free_y") +
    ggplot2::scale_color_manual(values = diet_colors, labels = diet_labels) +
    ggplot2::theme_minimal(base_size = 16) +
    ggplot2::labs(
      title = paste0("Spaghetti + mean trajectories (raw logFC) — k = ", k),
      x     = "Time after infection (hours)",
      y     = "logFC",
      color = "Diet"
    )

  ggplot2::ggsave(
    filename = file.path(out_dir, paste0("k", k, "_spaghetti_mean_rawlogFC.png")),
    plot     = p_spaghetti,
    width = 14, height = 8, dpi = 300
  )

  # Plot 2: mean ± 95% CI (raw logFC)
  p_ci <- ggplot2::ggplot(
    cluster_summary,
    ggplot2::aes(x = time_h, y = mean_logFC,
                 group = diet, color = diet, fill = diet)
  ) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = mean_logFC - ci95,
                   ymax = mean_logFC + ci95),
      alpha = 0.18, color = NA
    ) +
    ggplot2::geom_line(linewidth = 1.1) +
    ggplot2::geom_point(size = 1.6) +
    ggplot2::facet_wrap(~ cluster, ncol = 2, scales = "free_y") +
    ggplot2::scale_color_manual(values = diet_colors, labels = diet_labels) +
    ggplot2::scale_fill_manual(values = diet_colors, labels = diet_labels) +
    ggplot2::theme_classic(base_size = 16) +
    ggplot2::labs(
      title = paste0("Cluster mean trajectories ± 95% CI (raw logFC) — k = ", k),
      x     = "Time after infection (hours)",
      y     = "Mean logFC",
      color = "Diet",
      fill  = "Diet"
    )

  ggplot2::ggsave(
    filename = file.path(out_dir, paste0("k", k, "_mean_CI_rawlogFC.png")),
    plot     = p_ci,
    width = 14, height = 8, dpi = 300
  )
}

# -----------------------------
# 8) Save metrics and assignments
# -----------------------------
metrics_df <- dplyr::bind_rows(metrics)

readr::write_csv(
  metrics_df,
  file.path(paths$tables_dir, "k_sweep_metrics.csv")
)

saveRDS(
  assignments,
  file.path(paths$intermediate_dir, "k_sweep_assignments.rds")
)

message("Saved metrics to:     ",
        file.path(paths$tables_dir, "k_sweep_metrics.csv"))
message("Saved assignments to: ",
        file.path(paths$intermediate_dir, "k_sweep_assignments.rds"))

message("k-sweep metrics:")
print(metrics_df)

# -----------------------------
# 9) Silhouette and elbow plots
# -----------------------------
p_sil <- ggplot2::ggplot(
  metrics_df,
  ggplot2::aes(x = k, y = mean_silhouette)
) +
  ggplot2::geom_line() +
  ggplot2::geom_point(size = 2) +
  ggplot2::theme_minimal(base_size = 16) +
  ggplot2::labs(
    title = "Mean silhouette width vs k",
    x     = "k (number of clusters)",
    y     = "Mean silhouette width"
  )

ggplot2::ggsave(
  file.path(out_dir, "k_sweep_mean_silhouette.png"),
  plot = p_sil, width = 8, height = 5, dpi = 300
)

p_elbow <- ggplot2::ggplot(
  metrics_df,
  ggplot2::aes(x = k, y = within_sse)
) +
  ggplot2::geom_line() +
  ggplot2::geom_point(size = 2) +
  ggplot2::theme_minimal(base_size = 16) +
  ggplot2::labs(
    title = "Elbow plot (within-cluster SSE) vs k",
    x     = "k (number of clusters)",
    y     = "Within-cluster SSE (scaled profiles)"
  )

ggplot2::ggsave(
  file.path(out_dir, "k_sweep_elbow_withinSSE.png"),
  plot = p_elbow, width = 8, height = 5, dpi = 300
)

message("Saved k-sweep figures to: ", out_dir)

# =============================================================================
# 10) Bootstrap stability for chosen k
# =============================================================================
# Stability is calculated conditionally on pairwise presence:
#   P(co-cluster | both probes represented in bootstrap replicate)
#
# This avoids treating unsampled probe pairs as clustering failures.

set.seed(123)

k_chosen <- config$clustering$k
n_boot   <- 1000
n_genes  <- nrow(scaled_mat)
gene_ids <- rownames(scaled_mat)

message("\nRunning bootstrap stability (k = ", k_chosen,
        ", n_boot = ", n_boot,
        ", n_probes = ", n_genes, ")...")

# Original full-data cluster assignments.
original_clusters <- as.integer(cutree(hc, k = k_chosen))
original_clusters <- stabilise_cluster_labels(original_clusters, logFC_mat)

original_cluster_df <- tibble::tibble(
  ProbeName = gene_ids,
  cluster   = original_clusters
)

# Save final clustering inputs for downstream scripts.
clustering_inputs_final <- list(
  logFC_mat  = logFC_mat,
  scaled_mat = scaled_mat,
  hc         = hc,
  cluster_df = original_cluster_df
)

saveRDS(
  clustering_inputs_final,
  file.path(paths$intermediate_dir, "clustering_inputs.rds")
)

message("Updated clustering_inputs.rds with final k = ",
        k_chosen, " cluster assignments.")

# pair_same[i,j]    = number of replicates where probes i and j were both
#                     represented and assigned to the same bootstrap cluster.
# pair_present[i,j] = number of replicates where probes i and j were both
#                     represented with an unambiguous probe-level assignment.
pair_same <- matrix(
  0L, n_genes, n_genes,
  dimnames = list(gene_ids, gene_ids)
)

pair_present <- matrix(
  0L, n_genes, n_genes,
  dimnames = list(gene_ids, gene_ids)
)

for (b in seq_len(n_boot)) {
  if (b %% 25 == 0) {
    message("  Bootstrap replicate ", b, " / ", n_boot)
  }

  # Resample probes with replacement.
  boot_idx <- sample(n_genes, replace = TRUE)
  boot_mat <- scaled_mat[boot_idx, , drop = FALSE]

  boot_hc <- hclust(
    dist(boot_mat, method = "euclidean"),
    method = "ward.D2"
  )

  boot_cl       <- cutree(boot_hc, k = k_chosen)
  boot_gene_ids <- gene_ids[boot_idx]

  # Multiple bootstrap copies of the same original probe can occasionally
  # receive different cluster assignments. Collapse to one probe-level
  # assignment using the unique modal cluster. Ties are excluded for this
  # replicate rather than broken arbitrarily.
  boot_assign <- tibble::tibble(
    ProbeName = boot_gene_ids,
    cluster   = as.integer(boot_cl)
  ) %>%
    dplyr::count(ProbeName, cluster, name = "n_copies") %>%
    dplyr::group_by(ProbeName) %>%
    dplyr::mutate(
      max_n   = max(n_copies),
      n_modes = sum(n_copies == max_n)
    ) %>%
    dplyr::filter(
      n_copies == max_n,
      n_modes == 1
    ) %>%
    dplyr::ungroup() %>%
    dplyr::select(ProbeName, cluster)

  present <- boot_assign$ProbeName

  # Count this replicate in the denominator for every pair of probes that
  # received an unambiguous assignment.
  pair_present[present, present] <-
    pair_present[present, present] + 1L

  # Count same-cluster pairs in the numerator.
  for (cl in sort(unique(boot_assign$cluster))) {
    members <- boot_assign$ProbeName[boot_assign$cluster == cl]

    pair_same[members, members] <-
      pair_same[members, members] + 1L
  }
}

# -----------------------------
# 11) Conditional co-clustering frequencies
# -----------------------------
co_matrix_freq <- matrix(
  NA_real_, n_genes, n_genes,
  dimnames = list(gene_ids, gene_ids)
)

observed_pairs <- pair_present > 0
co_matrix_freq[observed_pairs] <-
  pair_same[observed_pairs] / pair_present[observed_pairs]

# Save both numerator-derived frequencies and denominator counts for audit.
saveRDS(
  co_matrix_freq,
  file.path(paths$intermediate_dir, "bootstrap_co_matrix_k4.rds")
)

saveRDS(
  pair_present,
  file.path(paths$intermediate_dir, "bootstrap_pair_presence_k4.rds")
)

message("Saved conditional co-clustering matrix to: ",
        file.path(paths$intermediate_dir, "bootstrap_co_matrix_k4.rds"))
message("Saved pair-presence denominator matrix to: ",
        file.path(paths$intermediate_dir, "bootstrap_pair_presence_k4.rds"))

# Pair-presence QA summary (exclude diagonal self-pairs).
presence_vals <- pair_present[upper.tri(pair_present)]

presence_summary <- tibble::tibble(
  statistic = c("min", "q25", "median", "mean", "q75", "max"),
  n_replicates = c(
    min(presence_vals),
    unname(stats::quantile(presence_vals, 0.25)),
    stats::median(presence_vals),
    mean(presence_vals),
    unname(stats::quantile(presence_vals, 0.75)),
    max(presence_vals)
  )
)

message("\nPair-presence denominator summary:")
print(presence_summary)

readr::write_csv(
  presence_summary,
  file.path(paths$tables_dir,
            "bootstrap_pair_presence_summary_k4.csv")
)

# -----------------------------
# 12) Cluster-wise stability scores
# -----------------------------
# For each original cluster, average conditional co-clustering frequencies
# across unique probe pairs belonging to that cluster.
stability_scores <- purrr::map_dfr(
  sort(unique(original_cluster_df$cluster)),
  function(cl) {
    members <- original_cluster_df$ProbeName[
      original_cluster_df$cluster == cl
    ]

    submat <- co_matrix_freq[members, members, drop = FALSE]
    vals   <- submat[upper.tri(submat)]

    tibble::tibble(
      cluster        = cl,
      mean_stability = mean(vals, na.rm = TRUE),
      median_stability = median(vals, na.rm = TRUE),
      size           = length(members),
      n_pairs        = sum(!is.na(vals))
    )
  }
)

message("\nCluster stability scores (k = ", k_chosen, "):")
print(stability_scores)

saveRDS(
  stability_scores,
  file.path(paths$intermediate_dir, "cluster_stability_k4.rds")
)

readr::write_csv(
  stability_scores,
  file.path(paths$tables_dir, "cluster_stability_k4.csv")
)

# -----------------------------
# 13) Cluster-level stability summary heatmap
# -----------------------------
# Off-diagonal cells: mean conditional co-clustering for all cross-cluster
# probe pairs. Diagonal cells: mean conditional co-clustering among DISTINCT
# probe pairs within the same original cluster (self-pairs excluded).

k_labels <- sort(unique(original_cluster_df$cluster))

mean_co <- matrix(
  NA_real_, length(k_labels), length(k_labels),
  dimnames = list(paste0("C", k_labels), paste0("C", k_labels))
)

for (i in seq_along(k_labels)) {
  for (j in seq_along(k_labels)) {

    mi <- original_cluster_df$ProbeName[
      original_cluster_df$cluster == k_labels[i]
    ]
    mj <- original_cluster_df$ProbeName[
      original_cluster_df$cluster == k_labels[j]
    ]

    submat <- co_matrix_freq[mi, mj, drop = FALSE]

    if (i == j) {
      vals <- submat[upper.tri(submat)]
    } else {
      vals <- as.vector(submat)
    }

    mean_co[i, j] <- mean(vals, na.rm = TRUE)
  }
}

mean_co_long <- as.data.frame(as.table(mean_co)) %>%
  dplyr::rename(
    Cluster_i   = Var1,
    Cluster_j   = Var2,
    mean_co_freq = Freq
  )

p_stability <- ggplot2::ggplot(
  mean_co_long,
  ggplot2::aes(x = Cluster_i, y = Cluster_j, fill = mean_co_freq)
) +
  ggplot2::geom_tile(colour = "white", linewidth = 0.5) +
  ggplot2::geom_text(
    ggplot2::aes(label = sprintf("%.2f", mean_co_freq)),
    size = 5, colour = "white", fontface = "bold"
  ) +
  ggplot2::scale_fill_viridis_c(
    name   = "Conditional co-clustering\nfrequency",
    limits = c(0, 1),
    option = "D"
  ) +
  ggplot2::theme_minimal(base_size = 14) +
  ggplot2::labs(
    title = paste0(
      "Bootstrap stability of trajectory clusters (k = ", k_chosen,
      ", n = ", n_boot, ")"
    ),
    subtitle = paste0(
      "Conditional on both probes being sampled; ",
      "diagonal excludes self-pairs"
    ),
    x = NULL,
    y = NULL
  )

out_stability <- file.path(
  out_dir,
  "bootstrap_stability_heatmap_k4.png"
)

ggplot2::ggsave(
  out_stability,
  plot = p_stability,
  width = 6.5,
  height = 5.5,
  dpi = 300
)

message("Saved stability heatmap to: ", out_stability)

# -----------------------------
# 14) Final console summary
# -----------------------------
message("\nDONE.")
message("Check these outputs before proceeding:")
message("  1) ", file.path(paths$tables_dir, "k_sweep_metrics.csv"))
message("  2) ", file.path(paths$tables_dir, "cluster_stability_k4.csv"))
message("  3) ", file.path(paths$tables_dir,
                            "bootstrap_pair_presence_summary_k4.csv"))
message("  4) ", out_stability)