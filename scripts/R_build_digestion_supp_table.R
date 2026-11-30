# R_build_digestion_supp_table.R
# Purpose: Assemble the full digestion supplementary table (Table S7,
# pending confirmation of numbering against existing S-figures/tables),
# mirroring immune Table S5's structure: one row per probe, all digestion
# categories together, with the trypsin/Jonah classification folded in
# for the Proteolysis category only (the other categories are already
# digestion-specific by GO term definition, so classification doesn't
# apply to them).

library(tidyverse)

config <- readRDS(file.path("intermediate", "config.rds"))
paths  <- config$paths
paths$intermediate_dir <- "intermediate"
paths$tables_dir       <- file.path("results", "tables")

# -----------------------------
# Probe-level category assignments, all 3 digestion categories
# -----------------------------
digestion_probes <- readRDS(file.path(paths$intermediate_dir, "digestion_plot_df.rds")) %>%
  dplyr::distinct(ProbeName, FBgn, category)

message("Total probe-level rows across all digestion categories: ", nrow(digestion_probes))
print(digestion_probes %>% dplyr::count(category))

# -----------------------------
# Trypsin/Jonah classification (Proteolysis category only)
# Re-derives the classification here with the corrected regex
# (Try$ not ^Try — Drosophila trypsin genes are named e.g. "kappaTry",
# the Greek-letter prefix comes BEFORE "Try", not after).
# -----------------------------
gene_id_check <- readr::read_csv(
  file.path(paths$tables_dir, "proteolysis_gene_identity_check.csv"),
  show_col_types = FALSE
) %>%
  dplyr::mutate(
    symbol_flag = stringr::str_detect(symbol, "Try$|^Jon"),
    desc_flag   = stringr::str_detect(
      tolower(dplyr::coalesce(description, "")),
      "trypsin|chymotrypsin|serine protease|serine-type endopeptidase|serine-type peptidase"
    ),
    is_digestive_protease = symbol_flag | desc_flag
  ) %>%
  dplyr::select(FBgn, symbol, description, is_digestive_protease)

n_fixed <- sum(gene_id_check$is_digestive_protease, na.rm = TRUE)
message("\nCorrected trypsin/Jonah-family count: ", n_fixed, " of ", nrow(gene_id_check),
        " (", round(100 * n_fixed / nrow(gene_id_check), 1), "%)")

# -----------------------------
# Combine: full probe table + classification (NA for non-Proteolysis rows,
# since the classification question doesn't apply to categories that are
# already digestion-specific by GO term definition)
# -----------------------------
digestion_supp_table <- digestion_probes %>%
  dplyr::left_join(gene_id_check, by = "FBgn") %>%
  dplyr::arrange(category, FBgn, ProbeName)

message("\nFinal supplementary table: ", nrow(digestion_supp_table), " probe-level rows, ",
        dplyr::n_distinct(digestion_supp_table$FBgn), " unique genes")

readr::write_csv(digestion_supp_table,
                  file.path(paths$tables_dir, "digestion_supp_table_probes.csv"))
message("Saved: ", file.path(paths$tables_dir, "digestion_supp_table_probes.csv"))