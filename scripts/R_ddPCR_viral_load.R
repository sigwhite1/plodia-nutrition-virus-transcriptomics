# R_ddPCR_viral_load.R
# Viral load validation figure: per-larva normalized ddPCR signal alongside
# DEP counts per timepoint, both diets, shared time axis.

library(tidyverse)
library(patchwork)

# ---- paths ----
ddpcr_path <- file.path("data", "processed", "ddpcr_data.csv")
deg_path   <- file.path("intermediate", "sig_df2.rds")
figures_dir <- file.path("results", "figures")
dir.create(figures_dir, showWarnings = FALSE, recursive = TRUE)

# ---- palette (consistent with main manuscript figures) ----
pal <- c(High = "#E69F00", Low = "#0072B2")

# ---- load and prepare ddPCR data ----
ddpcr <- read_csv(ddpcr_path) %>%
  rename(qubit = `Qubit.ng_ul.`) %>%
  arrange(food, time) %>%
  mutate(
    # positives normalized by DNA input concentration (Qubit, ng/uL)
    virus_count = Positives / qubit,

    # additional per-larva normalization (NA when Num_of_larva == 0)
    virus_count_per_larva = if_else(Num_of_larva > 0,
                                     virus_count / Num_of_larva,
                                     NA_real_),

    # saturated well: no negative droplets, so the Poisson-corrected
    # Concentration / CopiesPer20uLWell field is capped at 1e6 and invalid.
    # Positives-based virus_count is unaffected and remains a floor estimate.
    saturated = Negatives == 0,

    # near-zero / undetected well.
    # NOTE: not all near-zero points carry the same interpretation.
    # The two 0.5h points (both diets) have valid Qubit readings and
    # likely reflect the assay's detection limit at this very early
    # stage of infection. VHF_24 (high-resource, 24h) additionally has
    # a missing Qubit reading — per Sean, likely below the broad-range
    # assay's detection floor for a single-larva pool — and should be
    # treated as unreliable rather than a confirmed biological result.
    near_zero = Positives < 10,

    # non-biological sample: 0 larvae pooled, no Qubit reading.
    # Confirmed with Sean (VLF_125) — likely used as an extraction
    # control rather than a real pooled larva sample. Safe to exclude.
    likely_invalid = Num_of_larva == 0 & is.na(qubit)
  )

# ---- summary table for QC ----
ddpcr %>%
  select(SampleType, food, time, Num_of_larva, Positives, Negatives,
         AcceptedDroplets, qubit, virus_count, virus_count_per_larva,
         saturated, near_zero, likely_invalid) %>%
  print(n = Inf)

# ---- figure: per-larva normalized viral load ----
plot_df <- ddpcr %>%
  filter(!likely_invalid) %>%
  mutate(
    status = case_when(
      near_zero  ~ "Near-zero / undetected",
      saturated  ~ "Saturated well (floor estimate)",
      TRUE       ~ "Detected"
    ),
    status = factor(status, levels = c("Detected", "Saturated well (floor estimate)", "Near-zero / undetected")),
    # near-zero points plotted explicitly at y = 0
    y_plot = if_else(near_zero, 0, virus_count_per_larva)
  )

# timepoints where DEP counts spike, used as a visual guide across both panels
deg_peak_times <- c(1, 4, 48, 72)

p_viral_load <- ggplot(plot_df, aes(x = time, y = y_plot, color = food, shape = status)) +
  geom_vline(xintercept = deg_peak_times, linetype = "dashed",
             color = "grey70", linewidth = 0.4) +
  geom_point(size = 3, stroke = 1.1) +
  scale_color_manual(values = pal, name = "Diet") +
  scale_shape_manual(
    values = c("Detected" = 16, "Saturated well (floor estimate)" = 5, "Near-zero / undetected" = 4),
    name = "Detection status"
  ) +
  labs(
    x = "Hours post-infection",
    y = "Viral load per larva\n(normalized ddPCR signal)"
  ) +
  theme_classic(base_size = 12) +
  theme(legend.position = "top", legend.box = "vertical")

p_viral_load

ggsave(file.path(figures_dir, "viral_load_per_larva.pdf"), p_viral_load, width = 6, height = 4.5)

# ---- DEP counts per timepoint ----
deg_counts <- readRDS(deg_path) %>%
  mutate(
    time_h = as.numeric(as.character(time_h)),
    food = if_else(diet == "high", "High", "Low")
  )

# line + point rather than bars: timepoints are unevenly spaced (0.5-168h)
# and don't align 1:1 across the two datasets (e.g. 120h vs 125h), so bars
# would need an arbitrary dodge width. Line+point reads cleanly at any
# spacing and stays visually consistent with the viral load panel above.
p_deg <- ggplot(deg_counts, aes(x = time_h, y = DEGs, color = food)) +
  geom_vline(xintercept = deg_peak_times, linetype = "dashed",
             color = "grey70", linewidth = 0.4) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 2.6) +
  scale_color_manual(values = pal, guide = "none") +
  labs(x = "Hours post-infection", y = "Significant DEPs\n(FDR < 0.05)") +
  theme_classic(base_size = 12)

# stack: viral load on top, DEP counts below, x-axis shared/aligned but
# each panel keeps its own timepoints rather than being forced to match
p_combined <- (p_viral_load + theme(axis.title.x = element_blank(),
                                     axis.text.x = element_blank(),
                                     axis.ticks.x = element_blank())) /
  p_deg +
  plot_layout(heights = c(1, 1))

p_combined

ggsave(file.path(figures_dir, "viral_load_and_DEP_supplementary.pdf"), p_combined, width = 6.5, height = 7)
ggsave(file.path(figures_dir, "viral_load_and_DEP_supplementary.png"), p_combined, width = 6.5, height = 7, dpi = 300)

# ---- figure legend (Figure S10) ----
# Figure S10. Viral load and transcriptional response over the course of
# PiGV infection under high- and low-resource diets.
#
# (A) Viral load per larva, quantified by ddPCR on pooled frozen larvae
# (1-12 larvae per pool) and normalized to DNA input concentration (Qubit)
# and pool size. Filled circles show detected viral DNA. Open diamonds
# mark wells where all droplets were positive; true viral load in these
# wells exceeds the plotted value (floor estimate). Crosses mark wells
# with no detectable virus, plotted at zero. Because larvae sampled for
# ddPCR were, by definition, still alive at collection, the near-zero
# values at 0.5 hours in both diets likely reflect the assay's detection
# limit at this very early stage of infection rather than a lack of
# successful challenge. One additional sample (high-resource, 24h) also
# showed no detectable viral DNA but lacked a valid DNA concentration
# reading; this point is flagged as unreliable and is not interpreted as
# evidence of infection status.
#
# (B) Number of significantly differentially expressed probes (DEPs;
# BH-FDR < 0.05) per diet x timepoint contrast from microarray analysis
# of the same infection time course.
#
# Dashed vertical lines in both panels mark the timepoints of peak DEP
# counts in each diet (1 h and 48 h post-infection, high-resource; 4 h
# and 72 h post-infection, low-resource), to allow visual comparison of
# transcriptional bursts against viral load at nearby timepoints. Note
# that ddPCR and microarray samples were not collected at identical
# timepoints throughout. Diet: orange = high-resource, blue = low-resource.
