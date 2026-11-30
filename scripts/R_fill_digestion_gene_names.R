# R_fill_digestion_gene_names.R
# Purpose: The Digestion and Lipid digestion category rows in
# digestion_supp_table_probes.csv have blank symbol/description, since the
# earlier gene-identity lookup only queried Proteolysis-category genes.
# This fills in the missing 10 gene names so every row in the final
# supplementary table has a real gene symbol, not just a bare FBgn ID.

library(tidyverse)

paths <- list()
paths$tables_dir <- file.path("results", "tables")

supp_table <- readr::read_csv(
  file.path(paths$tables_dir, "digestion_supp_table_probes.csv"),
  show_col_types = FALSE
)

missing_fbgn <- supp_table %>%
  dplyr::filter(is.na(symbol)) %>%
  dplyr::distinct(FBgn) %>%
  dplyr::pull(FBgn)

message("FBgn IDs missing gene names: ", length(missing_fbgn))

old_timeout <- getOption("timeout")
options(timeout = max(old_timeout, 120))

fill_info <- gprofiler2::gconvert(
  query     = missing_fbgn,
  organism  = "dmelanogaster",
  target    = "ENSG",
  filter_na = TRUE
)

options(timeout = old_timeout)

fill_info <- fill_info %>%
  dplyr::transmute(
    FBgn            = as.character(input),
    symbol_fill      = name,
    description_fill = description
  ) %>%
  dplyr::distinct(FBgn, .keep_all = TRUE)

message("Gene names retrieved for: ", nrow(fill_info), " of ", length(missing_fbgn))

supp_table_filled <- supp_table %>%
  dplyr::left_join(fill_info, by = "FBgn") %>%
  dplyr::mutate(
    symbol      = dplyr::coalesce(symbol, symbol_fill),
    description = dplyr::coalesce(description, description_fill)
  ) %>%
  dplyr::select(-symbol_fill, -description_fill)

n_still_missing <- sum(is.na(supp_table_filled$symbol))
if (n_still_missing > 0) {
  message("WARNING: ", n_still_missing, " rows still missing a symbol after fill — check manually")
}

readr::write_csv(supp_table_filled,
                  file.path(paths$tables_dir, "digestion_supp_table_probes.csv"))
message("Overwrote: ", file.path(paths$tables_dir, "digestion_supp_table_probes.csv"))