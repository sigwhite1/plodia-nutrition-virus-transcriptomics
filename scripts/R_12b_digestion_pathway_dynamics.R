# R/12b_digestion_pathway_dynamics.R
# Purpose: Visualize digestion-annotated gene expression across diet x time,
#          mirroring R_12's immune gene heatmap structure exactly. Addresses
#          Referee 2, comment 3.
#
# Reads:
#   - intermediate/config.rds
#   - intermediate/digestion_plot_df.rds  (from R_11b, pre-reduction:
#     one row per probe x diet x time_h contrast, not yet collapsed to one
#     representative probe per FBgn)
#
# Writes:
#   - results/figures/digestion_heatmap_fullrange.png
#   - results/figures/digestion_heatmap_contrast_robust.png

library(tidyverse)

config <- readRDS(file.path("intermediate", "config.rds"))
paths  <- config$paths
paths$intermediate_dir <- "intermediate"
paths$figures_dir      <- file.path("results", "figures")
paths$tables_dir       <- file.path("results", "tables")
dir.create(paths$figures_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(paths$tables_dir,  showWarnings = FALSE, recursive = TRUE)

# canonical timepoint ordering — matches sig_df2 / the rest of the pipeline.
# If config$time_levels_hours exists, prefer that over this hardcoded copy.
time_levels_hours <- config$time_levels_hours
if (is.null(time_levels_hours)) {
  time_levels_hours <- c(0.5, 1, 2, 4, 8, 16, 24, 48, 72, 96, 120, 144, 168)
}

digestion_results <- readRDS(file.path(paths$intermediate_dir, "digestion_plot_df.rds"))

req_cols <- c("category", "FBgn", "ProbeName", "diet", "time_h", "logFC", "adj.P.Val")
missing_cols <- setdiff(req_cols, colnames(digestion_results))
if (length(missing_cols) > 0) {
  stop("digestion_results missing columns: ", paste(missing_cols, collapse = ", "))
}

# -----------------------------
# Representative probe per FBgn per category
# (probe with lowest median adj.P.Val across contrasts, same rule as R_12)
# -----------------------------
fbgn_rep <- digestion_results %>%
  dplyr::group_by(category, FBgn, ProbeName) %>%
  dplyr::summarise(med_adjP = median(adj.P.Val, na.rm = TRUE), .groups = "drop") %>%
  dplyr::arrange(category, FBgn, med_adjP) %>%
  dplyr::group_by(category, FBgn) %>%
  dplyr::slice_head(n = 1) %>%
  dplyr::ungroup()

digestion_plot_df <- digestion_results %>%
  dplyr::inner_join(fbgn_rep %>% dplyr::select(category, FBgn, ProbeName),
                     by = c("category", "FBgn", "ProbeName")) %>%
  dplyr::distinct(category, FBgn, ProbeName, diet, time_h, logFC, adj.P.Val)

# Order genes within each category by mean |logFC| (most responsive first)
gene_order <- digestion_plot_df %>%
  dplyr::group_by(category, FBgn) %>%
  dplyr::summarise(mean_abs = mean(abs(logFC), na.rm = TRUE), .groups = "drop") %>%
  dplyr::arrange(category, dplyr::desc(mean_abs))

digestion_plot_df <- digestion_plot_df %>%
  dplyr::left_join(gene_order, by = c("category", "FBgn")) %>%
  dplyr::group_by(category) %>%
  dplyr::mutate(
    FBgn = factor(FBgn, levels = unique(FBgn[order(mean_abs, decreasing = TRUE)]))
  ) %>%
  dplyr::ungroup()

digestion_plot_df <- digestion_plot_df %>%
  dplyr::mutate(
    time_h = factor(time_h, levels = time_levels_hours, ordered = TRUE),
    diet   = factor(diet, levels = c("low", "high"),
                     labels = c("Low resource", "High resource"))
  )

message("digestion_plot_df (post-reduction): ", nrow(digestion_plot_df), " rows | ",
        dplyr::n_distinct(digestion_plot_df$FBgn), " genes | ",
        dplyr::n_distinct(digestion_plot_df$category), " categories")

# -----------------------------
# Heatmap plots
# -----------------------------
categories_with_data <- digestion_plot_df %>%
  dplyr::count(category) %>%
  dplyr::filter(n > 0) %>%
  dplyr::pull(category)

plot_df <- digestion_plot_df %>%
  dplyr::filter(category %in% categories_with_data)

if (nrow(plot_df) == 0) {
  warning("No digestion probes to plot. Check GO term coverage.")
} else {

  base_heat <- function(df, lim, title, subtitle, show_gene_labels = TRUE) {
    p <- ggplot2::ggplot(df, ggplot2::aes(x = time_h, y = FBgn, fill = logFC)) +
      ggplot2::geom_tile() +
      ggplot2::facet_grid(category ~ diet, scales = "free_y", space = "free_y") +
      ggplot2::scale_fill_gradient2(
        low      = scales::muted("steelblue"),
        mid      = "white",
        high     = scales::muted("firebrick"),
        midpoint = 0,
        limits   = c(-lim, lim),
        oob      = scales::squish,
        name     = "logFC"
      ) +
      ggplot2::labs(
        title    = title,
        subtitle = stringr::str_wrap(subtitle, width = 100),
        x        = "Time after infection (hours)",
        y        = "FlyBase gene ID (Dmel ortholog)"
      ) +
      ggplot2::theme_bw(base_size = 13) +
      ggplot2::theme(
        panel.grid       = ggplot2::element_blank(),
        axis.text.x      = ggplot2::element_text(angle = 45, hjust = 1),
        strip.background = ggplot2::element_rect(fill = "grey85", color = "grey30"),
        strip.text.y     = ggplot2::element_text(face = "bold", size = 9, angle = 0),
        strip.text.x     = ggplot2::element_text(face = "bold"),
        plot.subtitle    = ggplot2::element_text(size = 9)
      )

    if (!show_gene_labels) {
      # too many genes for a legible per-row label — drop the axis text
      # entirely rather than let it render as an unreadable smear
      p <- p + ggplot2::theme(axis.text.y = ggplot2::element_blank(),
                               axis.ticks.y = ggplot2::element_blank())
    } else {
      p <- p + ggplot2::theme(axis.text.y = ggplot2::element_text(size = 8))
    }
    p
  }

  # --- Figure A: Digestion + Lipid digestion (small, readable at gene level) ---
  df_small <- plot_df %>% dplyr::filter(category != "Proteolysis")
  if (nrow(df_small) > 0) {
    lim_small <- max(
      as.numeric(quantile(abs(df_small$logFC), 0.95, na.rm = TRUE)), 0.5
    )
    p_small <- base_heat(
      df_small, lim_small,
      "Digestion-annotated genes (GO:BP) across diet \u00d7 time",
      "Digestion and lipid digestion categories only (Proteolysis shown separately). Representative probe per Dmel ortholog.",
      show_gene_labels = TRUE
    )
    print(p_small)
    ggsave(file.path(paths$figures_dir, "digestion_heatmap_small_categories.png"),
           p_small, width = 12, height = max(6, dplyr::n_distinct(df_small$FBgn) * 0.3 + 2), dpi = 300)
  }

  # --- Figure B: Proteolysis (large — no per-gene labels, robust color scale) ---
  df_proteo <- plot_df %>% dplyr::filter(category == "Proteolysis")
  if (nrow(df_proteo) > 0) {
    lim_proteo <- max(
      as.numeric(quantile(abs(df_proteo$logFC), 0.95, na.rm = TRUE)), 0.5
    )
    p_proteo <- base_heat(
      df_proteo, lim_proteo,
      "Proteolysis-annotated genes (GO:BP) across diet \u00d7 time",
      paste0("n = ", dplyr::n_distinct(df_proteo$FBgn), " Dmel orthologs. ",
             "Individual gene labels omitted (too many to render legibly); ",
             "dominance of proteolysis reflects known Lepidopteran midgut ",
             "physiology (serine protease-driven digestion)."),
      show_gene_labels = FALSE
    )
    print(p_proteo)
    ggsave(file.path(paths$figures_dir, "digestion_heatmap_proteolysis.png"),
           p_proteo, width = 12, height = 8, dpi = 300)
  }

  message("Saved: digestion_heatmap_small_categories.png (", nrow(df_small), " rows)")
  message("Saved: digestion_heatmap_proteolysis.png (", dplyr::n_distinct(df_proteo$FBgn), " genes)")
}

# -----------------------------
# Statistical tests: is the digestion response diet-dependent?
# Mirrors R_12's structure exactly (interaction, phase, diet-main, variance).
# -----------------------------
library(car)

# manuscript-standard palette (R_12 currently uses ggplot defaults instead —
# worth updating R_12 to match this at some point)
diet_colors <- c("low" = "#0072B2", "high" = "#E69F00")
diet_labels <- c("low" = "Low resource", "high" = "High resource")

# -----------------------------
# 1) Collapse probe-level -> gene-level (mean logFC per FBgn x diet x time_h)
# -----------------------------
gene_level_df <- digestion_results %>%
  dplyr::group_by(category, FBgn, diet, time_h) %>%
  dplyr::summarise(
    logFC_gene = mean(logFC,    na.rm = TRUE),
    adjP_gene  = min(adj.P.Val, na.rm = TRUE),
    n_probes   = dplyr::n_distinct(ProbeName),
    .groups    = "drop"
  ) %>%
  dplyr::mutate(
    time_h   = factor(time_h, levels = time_levels_hours, ordered = TRUE),
    diet     = factor(diet,   levels = c("low", "high")),
    category = factor(category)
  )

message("gene_level_df: ", nrow(gene_level_df), " rows | ",
        dplyr::n_distinct(gene_level_df$FBgn), " genes | ",
        dplyr::n_distinct(gene_level_df$category), " categories")

# -----------------------------
# 2) Category-level mean timeseries
# -----------------------------
category_mean <- gene_level_df %>%
  dplyr::group_by(category, diet, time_h) %>%
  dplyr::summarise(
    mean_logFC = mean(logFC_gene, na.rm = TRUE),
    sd_logFC   = sd(logFC_gene,   na.rm = TRUE),
    n_genes    = dplyr::n_distinct(FBgn),
    se_logFC   = sd_logFC / sqrt(pmax(n_genes, 1)),
    .groups    = "drop"
  )

p_category <- ggplot2::ggplot(
  category_mean,
  ggplot2::aes(x = time_h, y = mean_logFC, color = diet, group = diet)
) +
  ggplot2::geom_hline(yintercept = 0, linewidth = 0.4, colour = "grey50") +
  ggplot2::geom_line(linewidth = 1) +
  ggplot2::geom_point(size = 2) +
  ggplot2::geom_errorbar(
    ggplot2::aes(ymin = mean_logFC - se_logFC, ymax = mean_logFC + se_logFC),
    width = 0.15
  ) +
  ggplot2::facet_wrap(~ category, ncol = 3, scales = "free_y") +
  ggplot2::scale_color_manual(values = diet_colors, labels = diet_labels) +
  ggplot2::labs(
    title    = "Digestion GO category mean response across diet \u00d7 time",
    subtitle = "Mean gene-level logFC within each digestion category (\u00b1 SE across genes)",
    x        = "Time after infection (hours)",
    y        = "Mean gene logFC",
    color    = "Diet"
  ) +
  ggplot2::theme_bw(base_size = 13) +
  ggplot2::theme(
    panel.grid       = ggplot2::element_blank(),
    legend.position  = "top",
    strip.background = ggplot2::element_rect(fill = "grey85", color = "grey30"),
    strip.text       = ggplot2::element_text(face = "bold"),
    axis.text.x      = ggplot2::element_text(angle = 45, hjust = 1)
  )

print(p_category)
out_ts <- file.path(paths$figures_dir, "digestion_category_mean_timeseries.png")
ggplot2::ggsave(out_ts, p_category, width = 12, height = 6, dpi = 300)
message("Saved: ", out_ts)

# -----------------------------
# Coverage check: which categories have both diets represented with
# enough genes to support a blocked model (FBgn needs >1 level).
# JNK ran fine in the immune analysis with only 2 genes, so 2 is used
# as the floor here too — Lipid digestion (2 genes) sits right at it.
# -----------------------------
category_coverage <- gene_level_df %>%
  dplyr::group_by(category) %>%
  dplyr::summarise(
    n_diets = dplyr::n_distinct(diet),
    n_times = dplyr::n_distinct(time_h),
    n_genes = dplyr::n_distinct(FBgn),
    n_obs   = dplyr::n(),
    .groups = "drop"
  )

message("\nCategory coverage:")
print(category_coverage)

cats_ok <- category_coverage %>%
  dplyr::filter(n_diets == 2, n_genes >= 2) %>%
  dplyr::pull(category)

cats_skipped <- setdiff(category_coverage$category, cats_ok)
if (length(cats_skipped) > 0) {
  message("Skipping (insufficient coverage for a blocked model): ",
          paste(cats_skipped, collapse = ", "))
}

# -----------------------------
# 3) Diet x Time interaction test per category (gene-blocked model)
#    logFC_gene ~ Diet * Time + FBgn
# -----------------------------
interaction_tests <- gene_level_df %>%
  dplyr::filter(category %in% cats_ok) %>%
  dplyr::group_by(category) %>%
  dplyr::group_modify(~ {
    df  <- .x
    fit <- tryCatch(lm(logFC_gene ~ diet * time_h + FBgn, data = df),
                     error = function(e) NULL)
    if (is.null(fit)) {
      message("  Model failed for category ", unique(df$category))
      return(tibble::tibble(n_genes = dplyr::n_distinct(df$FBgn),
                             n_obs = nrow(df), p_interaction = NA_real_))
    }
    a    <- anova(fit)
    term <- "diet:time_h"
    if (!term %in% rownames(a)) {
      term <- grep("diet.*time_h|time_h.*diet", rownames(a), value = TRUE)[1]
    }
    p_int <- if (!is.na(term) && term %in% rownames(a)) a[term, "Pr(>F)"] else NA_real_
    tibble::tibble(
      n_genes       = dplyr::n_distinct(df$FBgn),
      n_obs         = nrow(df),
      p_interaction = p_int
    )
  }) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(fdr_interaction = p.adjust(p_interaction, method = "BH")) %>%
  dplyr::arrange(fdr_interaction)

message("\nDiet x Time interaction tests (gene-blocked):")
print(interaction_tests)
readr::write_csv(interaction_tests,
                  file.path(paths$tables_dir, "digestion_interaction_tests.csv"))

# -----------------------------
# 4) Early vs Late phase analysis (Early: <=24h | Late: >=96h)
# -----------------------------
gene_phase_df <- gene_level_df %>%
  dplyr::mutate(
    Phase = dplyr::case_when(
      as.numeric(as.character(time_h)) <= 24 ~ "Early",
      as.numeric(as.character(time_h)) >= 96 ~ "Late",
      TRUE ~ NA_character_
    )
  ) %>%
  dplyr::filter(!is.na(Phase)) %>%
  dplyr::mutate(Phase = factor(Phase, levels = c("Early", "Late")))

phase_tests <- gene_phase_df %>%
  dplyr::filter(category %in% cats_ok) %>%
  dplyr::group_by(category) %>%
  dplyr::group_modify(~ {
    df  <- .x
    fit <- tryCatch(lm(logFC_gene ~ diet * Phase + FBgn, data = df),
                     error = function(e) NULL)
    if (is.null(fit)) {
      return(tibble::tibble(n_genes = dplyr::n_distinct(df$FBgn),
                             n_obs = nrow(df), p_diet_phase = NA_real_))
    }
    a    <- anova(fit)
    term <- "diet:Phase"
    if (!term %in% rownames(a)) {
      term <- grep("diet.*Phase|Phase.*diet", rownames(a), value = TRUE)[1]
    }
    p_dp <- if (!is.na(term) && term %in% rownames(a)) a[term, "Pr(>F)"] else NA_real_
    tibble::tibble(
      n_genes      = dplyr::n_distinct(df$FBgn),
      n_obs        = nrow(df),
      p_diet_phase = p_dp
    )
  }) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(fdr_diet_phase = p.adjust(p_diet_phase, method = "BH")) %>%
  dplyr::arrange(fdr_diet_phase)

message("\nDiet x Phase interaction tests:")
print(phase_tests)
readr::write_csv(phase_tests,
                  file.path(paths$tables_dir, "digestion_phase_tests.csv"))

# -----------------------------
# 5) Diet main effect (controlling for time + gene identity)
# -----------------------------
diet_main_tests <- gene_level_df %>%
  dplyr::filter(category %in% cats_ok) %>%
  dplyr::group_by(category) %>%
  dplyr::group_modify(~ {
    df  <- .x
    fit <- lm(logFC_gene ~ diet + time_h + FBgn, data = df)
    a   <- anova(fit)
    p_diet <- if ("diet" %in% rownames(a)) a["diet", "Pr(>F)"] else NA_real_
    tibble::tibble(
      n_genes     = dplyr::n_distinct(df$FBgn),
      n_obs       = nrow(df),
      p_diet_main = p_diet
    )
  }) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(fdr_diet_main = p.adjust(p_diet_main, method = "BH")) %>%
  dplyr::arrange(fdr_diet_main)

message("\nDiet main effect tests:")
print(diet_main_tests)
readr::write_csv(diet_main_tests,
                  file.path(paths$tables_dir, "digestion_diet_main_tests.csv"))

# -----------------------------
# 6) Diet variance differences (Levene test within each category)
# -----------------------------
variance_tests <- gene_level_df %>%
  dplyr::filter(category %in% cats_ok) %>%
  dplyr::group_by(category) %>%
  dplyr::group_modify(~ {
    df <- .x
    lv <- tryCatch(car::leveneTest(logFC_gene ~ diet, data = df), error = function(e) NULL)
    p_var <- if (!is.null(lv)) lv[1, "Pr(>F)"] else NA_real_

    var_tbl <- df %>%
      dplyr::group_by(diet) %>%
      dplyr::summarise(var_logFC = var(logFC_gene, na.rm = TRUE), .groups = "drop")

    diets_present <- as.character(var_tbl$diet)
    var_low  <- var_tbl$var_logFC[diets_present == "low"]
    var_high <- var_tbl$var_logFC[diets_present == "high"]

    tibble::tibble(
      p_variance = p_var,
      var_low    = if (length(var_low)  == 1) var_low  else NA_real_,
      var_high   = if (length(var_high) == 1) var_high else NA_real_
    )
  }) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(fdr_variance = p.adjust(p_variance, method = "BH")) %>%
  dplyr::arrange(fdr_variance)

message("\nVariance tests (Levene, diet):")
print(variance_tests)
readr::write_csv(variance_tests,
                  file.path(paths$tables_dir, "digestion_variance_tests.csv"))