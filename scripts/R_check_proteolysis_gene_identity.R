# R_check_proteolysis_gene_identity.R
# Purpose: The "Proteolysis" GO:BP category (GO:0006508) is broad and not
# specific to digestive serine proteases. This checks how many of the 123
# proteolysis-annotated FBgn IDs are actually trypsin/chymotrypsin-family
# genes (the digestive protease families referenced in Yao et al. 2012),
# vs. other proteolytic genes (proteasome, caspases, unrelated proteases).

library(tidyverse)

config <- readRDS(file.path("intermediate", "config.rds"))
paths  <- config$paths
paths$intermediate_dir <- "intermediate"
paths$tables_dir       <- file.path("results", "tables")

# -----------------------------
# Pull unique FBgn IDs in the Proteolysis category
# -----------------------------
digestion_plot_df <- readRDS(file.path(paths$intermediate_dir, "digestion_plot_df.rds"))

proteolysis_fbgn <- digestion_plot_df %>%
  dplyr::filter(category == "Proteolysis") %>%
  dplyr::distinct(FBgn) %>%
  dplyr::pull(FBgn)

message("Unique FBgn IDs in Proteolysis category: ", length(proteolysis_fbgn))

# -----------------------------
# Get gene symbol + description for each FBgn via gconvert
# gconvert's 'name' and 'description' columns are populated regardless of
# the requested target ID space, so target choice here doesn't matter much.
# -----------------------------
old_timeout <- getOption("timeout")
options(timeout = max(old_timeout, 120))

gene_info <- tryCatch(
  gprofiler2::gconvert(
    query     = proteolysis_fbgn,
    organism  = "dmelanogaster",
    target    = "ENSG",
    filter_na = TRUE
  ),
  error = function(e) { message("gconvert failed: ", conditionMessage(e)); NULL }
)

options(timeout = old_timeout)

if (is.null(gene_info) || nrow(gene_info) == 0) {
  stop("gconvert returned no results. Check internet connection.")
}

gene_info <- gene_info %>%
  dplyr::transmute(
    FBgn        = as.character(input),
    symbol      = name,
    description = description
  ) %>%
  dplyr::distinct(FBgn, .keep_all = TRUE)

message("Gene symbols/descriptions retrieved for: ", nrow(gene_info), " of ",
        length(proteolysis_fbgn), " queried FBgn IDs")

# -----------------------------
# Classify: trypsin/chymotrypsin-family (Drosophila digestive serine
# proteases) vs. other proteolytic genes
# -----------------------------
# Symbol prefixes: "Try" (trypsin family: alphaTry, betaTry, ... etc.) and
# "Jon" (Jonah family — the major Drosophila larval gut serine protease
# family, functionally the fly equivalent of lepidopteran digestive
# trypsins/chymotrypsins). CG-numbered genes are checked via description
# text instead, since the symbol alone carries no information.
digestive_pattern <- "trypsin|chymotrypsin|serine protease|serine-type endopeptidase|serine-type peptidase"

gene_info <- gene_info %>%
  dplyr::mutate(
    symbol_flag = stringr::str_detect(symbol, "Try$|^Jon"),
    desc_flag   = stringr::str_detect(tolower(coalesce(description, "")), digestive_pattern),
    is_digestive_protease = symbol_flag | desc_flag
  )

sum(gene_info$is_digestive_protease, na.rm = TRUE)

n_digestive <- sum(gene_info$is_digestive_protease, na.rm = TRUE)
n_total     <- nrow(gene_info)

message("\n--- Result ---")
message(n_digestive, " of ", n_total, " (",
        round(100 * n_digestive / n_total, 1),
        "%) proteolysis-annotated genes are trypsin/chymotrypsin/serine-protease family")

message("\nNon-digestive-protease genes (for manual inspection):")
print(gene_info %>%
        dplyr::filter(!is_digestive_protease) %>%
        dplyr::select(FBgn, symbol, description))

readr::write_csv(gene_info,
                  file.path(paths$tables_dir, "proteolysis_gene_identity_check.csv"))
message("\nSaved: ", file.path(paths$tables_dir, "proteolysis_gene_identity_check.csv"))