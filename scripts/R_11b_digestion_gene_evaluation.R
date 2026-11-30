# R/11b_digestion_gene_evaluation.R
# Purpose: Map digestion-related genes onto Plodia microarray probes using
#          GO:BP-based grouping, mirroring the approach used for the immune
#          gene set in R_11. Addresses Referee 2, comment 3 (digestion-
#          related gene patterns, framed alongside the immune analysis to
#          support the nutrition-immunity trade-off discussion).
#
# PIPELINE (identical structure to R_11):
#   ProbeName -> Dmel_protein (DIAMOND hit) -> UniProt accession
#   -> FlyBase gene ID (FBgn) -> gost() GO:BP annotations
#   -> filter to digestion-related terms -> most-specific category per probe
#   -> join to results_all -> digestion_plot_df
#
# Reads:
#   - intermediate/config.rds
#   - intermediate/cluster_annot_all_raw.rds
#   - intermediate/results_all.rds
#
# Writes:
#   - intermediate/digestion_go_probe_tbl.rds
#   - results/tables/digestion_go_probe_summary.csv
#   - intermediate/digestion_plot_df.rds  (for a companion R_12b plotting script)

library(tidyverse)

config <- readRDS(file.path("intermediate", "config.rds"))
paths  <- config$paths

# --- path sanity check ---
# paths$intermediate_dir is whatever was baked into config.rds when it was
# built. If it's a bare relative string like "intermediate" rather than a
# full path, every file.path(paths$intermediate_dir, ...) call below only
# works when the R session's working directory happens to match. Force it
# to the known absolute location instead of trusting config.rds blindly.
paths$intermediate_dir <- "intermediate"
paths$tables_dir       <- file.path("results", "tables")

if (!dir.exists(paths$intermediate_dir)) {
  stop("intermediate_dir does not exist: ", paths$intermediate_dir,
       "\ngetwd() is currently: ", getwd())
}
dir.create(paths$tables_dir, showWarnings = FALSE, recursive = TRUE)

# same header-parsing helper as R_11 / R_09
# "tr|Q9VFH5|Q9VFH5_DROME" -> "Q9VFH5"
extract_uniprot_one <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  out <- sub("^[^|]+\\|([^|]+)\\|.*$", "\\1", x)
  out[out == x] <- ""
  out
}

# -----------------------------
# A) Define digestion GO categories
# -----------------------------
# CANDIDATE LIST — verify against actual gost() output before trusting this
# table. Term IDs below are recalled from memory, not looked up live; a
# mistyped or renamed GO ID will simply return zero matches rather than an
# error, so the QC check in section D (which term IDs got zero hits) is not
# optional. Adjust/add/remove terms based on what step C actually returns.
#
# proteolysis (GO:0006508) is intentionally broad and will likely overlap
# with the immune gene set (some proteases are immune-annotated, e.g.
# involved in AMP processing or melanization cascades). Section D checks
# this overlap explicitly rather than assuming it away.
digestion_go_terms <- tibble::tibble(
  term_id   = c("GO:0044245", "GO:0044241",
                "GO:0007586", "GO:0022600",
                "GO:0006508"),
  term_name = c("Polysaccharide digestion",
                "Lipid digestion",
                "Digestion",
                "Digestive system process",
                "Proteolysis"),
  # Specificity rank: 1 = most specific, 5 = broadest
  specificity = c(1L, 1L, 2L, 3L, 4L)
)

message("Candidate digestion GO categories defined: ", nrow(digestion_go_terms))
print(digestion_go_terms)

# -----------------------------
# B) Load probe -> Dmel FBgn mapping
# -----------------------------
# Reuses the same annotation source as R_11. If probe_fbgn_map.rds already
# exists on disk from running R_11, that mapping can be read directly
# instead of rebuilding it here — swap in readRDS(.../probe_fbgn_map.rds)
# if so, to avoid a duplicate gconvert() call.
annot_raw <- readRDS(file.path(paths$intermediate_dir,
                                "cluster_annot_all_raw.rds")) %>%
  tibble::as_tibble()

probe_uniprot <- annot_raw %>%
  dplyr::filter(!is.na(Dmel_protein)) %>%
  dplyr::transmute(
    ProbeName = as.character(ProbeName),
    uniprot   = extract_uniprot_one(Dmel_protein)
  ) %>%
  dplyr::filter(uniprot != "", !is.na(uniprot)) %>%
  dplyr::distinct()

message("Probes with Dmel UniProt hit: ",
        dplyr::n_distinct(probe_uniprot$ProbeName))

old_timeout <- getOption("timeout")
options(timeout = max(old_timeout, 120))

fbgn_conv <- tryCatch(
  gprofiler2::gconvert(
    query     = unique(probe_uniprot$uniprot),
    organism  = "dmelanogaster",
    target    = "FLYBASE_GENE_ID",
    filter_na = TRUE
  ),
  error = function(e) { message("gconvert failed: ", conditionMessage(e)); NULL }
)

options(timeout = old_timeout)

if (is.null(fbgn_conv) || nrow(fbgn_conv) == 0) {
  stop("UniProt -> FBgn conversion failed. Check internet connection.")
}

uniprot_to_fbgn <- fbgn_conv %>%
  dplyr::transmute(uniprot = as.character(input),
                    FBgn    = as.character(target)) %>%
  dplyr::distinct()

probe_fbgn <- probe_uniprot %>%
  dplyr::left_join(uniprot_to_fbgn, by = "uniprot",
                    relationship = "many-to-many") %>%
  dplyr::filter(!is.na(FBgn), FBgn != "") %>%
  dplyr::distinct(ProbeName, FBgn)

message("Probe -> FBgn pairs: ", nrow(probe_fbgn),
        " (", dplyr::n_distinct(probe_fbgn$ProbeName), " probes, ",
        dplyr::n_distinct(probe_fbgn$FBgn), " FBgn IDs)")

fbgn_ids <- unique(probe_fbgn$FBgn)

# -----------------------------
# C) Get GO:BP annotations for all Dmel orthologs
# -----------------------------
message("Running gost to retrieve GO:BP annotations (significant=FALSE, evcodes=TRUE)...")

go_result <- tryCatch(
  gprofiler2::gost(
    query       = fbgn_ids,
    organism    = "dmelanogaster",
    sources     = "GO:BP",
    evcodes     = TRUE,
    significant = FALSE
  ),
  error = function(e) { message("gost failed: ", conditionMessage(e)); NULL }
)

if (is.null(go_result) || is.null(go_result$result)) {
  stop("gost returned no results. Check internet connection and FBgn IDs.")
}

message("GO:BP terms retrieved: ", nrow(go_result$result))

# -----------------------------
# D) Filter for digestion GO terms -> probe -> category table
# -----------------------------

# QC: flag any candidate term IDs that returned zero hits — likely a typo'd
# or non-existent GO ID rather than a real biological absence, given these
# genomes are well-annotated. Check these before trusting the results below.
found_terms   <- unique(go_result$result$term_id)
missing_terms <- digestion_go_terms %>% dplyr::filter(!term_id %in% found_terms)
if (nrow(missing_terms) > 0) {
  message("\nWARNING: these candidate GO terms returned ZERO hits — verify the ID:")
  print(missing_terms)
}

digestion_go_results <- go_result$result %>%
  dplyr::select(-term_name) %>%
  dplyr::filter(term_id %in% digestion_go_terms$term_id) %>%
  dplyr::left_join(digestion_go_terms, by = "term_id") %>%
  dplyr::select(term_id, term_name, specificity, intersection_size, intersection)

message("\nDigestion GO terms recovered:")
print(digestion_go_results %>%
        dplyr::arrange(specificity) %>%
        dplyr::select(term_id, term_name, intersection_size))

probe_go_long <- digestion_go_results %>%
  dplyr::mutate(
    FBgn = purrr::map(intersection, ~ stringr::str_trim(strsplit(.x, ",")[[1]]))
  ) %>%
  tidyr::unnest(FBgn) %>%
  dplyr::select(FBgn, term_id, term_name, specificity) %>%
  dplyr::distinct()

message("FBgn IDs with at least one digestion GO annotation: ",
        dplyr::n_distinct(probe_go_long$FBgn))

probe_digestion <- probe_fbgn %>%
  dplyr::inner_join(probe_go_long, by = "FBgn",
                     relationship = "many-to-many") %>%
  dplyr::distinct(ProbeName, FBgn, term_id, term_name, specificity)

message("Probe-GO term pairs: ", nrow(probe_digestion))
message("Unique probes with digestion annotation: ",
        dplyr::n_distinct(probe_digestion$ProbeName))

# Assign most specific category per probe x FBgn
probe_category_digestion <- probe_digestion %>%
  dplyr::group_by(ProbeName, FBgn) %>%
  dplyr::slice_min(specificity, n = 1, with_ties = FALSE) %>%
  dplyr::ungroup() %>%
  dplyr::select(ProbeName, FBgn,
                category    = term_name,
                category_go = term_id,
                specificity)

message("\nProbes per digestion category (most specific assignment):")
print(probe_category_digestion %>% dplyr::count(category, sort = TRUE))

# QC: overlap with the immune probe set. Run R_11 first so this file exists;
# if not, this check is skipped rather than failing the whole script.
immune_probe_path <- file.path(paths$intermediate_dir, "immune_go_probe_tbl.rds")
if (file.exists(immune_probe_path)) {
  immune_probes <- readRDS(immune_probe_path) %>% dplyr::pull(ProbeName) %>% unique()
  n_overlap <- dplyr::n_distinct(intersect(probe_category_digestion$ProbeName, immune_probes))
  message("\nProbes shared between digestion and immune categories: ", n_overlap,
          " (out of ", dplyr::n_distinct(probe_category_digestion$ProbeName),
          " digestion probes) — check whether proteolysis is driving this")
} else {
  message("\nimmune_go_probe_tbl.rds not found — run R_11 first to enable overlap check")
}

saveRDS(probe_digestion,
        file.path(paths$intermediate_dir, "digestion_go_probe_tbl.rds"))
readr::write_csv(
  probe_category_digestion %>% dplyr::count(category, category_go, name = "n_probes"),
  file.path(paths$tables_dir, "digestion_go_probe_summary.csv")
)

# -----------------------------
# E) Load results_all and build digestion_plot_df
# -----------------------------
results_all <- readRDS(file.path(paths$intermediate_dir, "results_all.rds")) %>%
  tibble::as_tibble() %>%
  dplyr::mutate(ProbeName = as.character(ProbeName))

req_cols <- c("ProbeName", "logFC", "adj.P.Val", "diet", "time_h")
missing_cols <- setdiff(req_cols, colnames(results_all))
if (length(missing_cols) > 0) {
  stop("results_all missing columns: ", paste(missing_cols, collapse = ", "))
}

digestion_plot_df <- probe_category_digestion %>%
  dplyr::inner_join(results_all, by = "ProbeName", relationship = "many-to-many")

saveRDS(digestion_plot_df,
        file.path(paths$intermediate_dir, "digestion_plot_df.rds"))

digestion_plot_df

message("\ndigestion_plot_df: ", nrow(digestion_plot_df), " rows | ",
        dplyr::n_distinct(digestion_plot_df$ProbeName), " probes | ",
        dplyr::n_distinct(digestion_plot_df$category), " categories")

# NEXT STEP: a companion R_12b_digestion_pathway_dynamics.R, mirroring R_12,
# to plot digestion_plot_df the same way immune_plot_df is plotted (heatmap
# or line plot by category x diet x time_h). Hold off writing that until
# this script's output confirms the candidate GO terms above actually
# resolved to a reasonable number of probes.