library(tidyverse)
library(lmerTest)
library(emmeans)
library(dplyr)
library(tidyr)
library(lme4)
library(patchwork)

base_dir <- "~/haifa/cayman/P.astreoides_physiology/microCT/"
out_dir <- file.path(base_dir, "Ranalysis", "output")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
voxel_um <- 15
top_exclude <- 150
treat_levels <- c("SS", "SD", "DD", "DS")

treat_cols <- c(DD = "#66C2A5", DS = "#FC8D62", SD = "#8DA0CB", SS = "#E78AC3")
profile_levels <- c("DD", "DS", "SD", "SS")
profile_max_um <- 4000
profile_uncertainty <- "SE" 
profile_show_errorbars <- FALSE  
profile_errorbar_spacing_um <- 300
stopifnot(profile_uncertainty %in% c("SE", "SD"))

# Parent colony pairings and scan-to-fragment IDs 
meta <- tribble(
  ~fragment, ~colony_id, ~Treatment,
  "27_DD", "D1", "DD", "29_DD", "D2", "DD", "30_DD", "D3", "DD",
  "40_SD", "S1", "SD", "46_SD", "S2", "SD", "48_SD", "S3", "SD",
  "50_DS", "D3", "DS", "52_DS", "D1", "DS", "54_DS", "D2", "DS",
  "61_SS", "S3", "SS", "63_SS", "S2", "SS", "65_SS", "S1", "SS"
) %>% mutate(Treatment = factor(Treatment, levels = treat_levels),
             Origin = factor(substr(as.character(Treatment), 1, 1), levels = c("S", "D")),
             Transplant = factor(substr(as.character(Treatment), 2, 2), levels = c("S", "D")),
             colony_id = factor(colony_id))

growth <- read.csv(file.path(base_dir, "growth.csv")) %>%
  filter(site == "MF") %>% mutate(fragment = paste(sample, condition, sep = "_"))
stopifnot(!anyDuplicated(growth$fragment))
# Stain boundaries are based on measured skeletal extension 
# Add 54 mean calculation
meta <- meta %>% left_join(select(growth, fragment, size), by = "fragment") %>%
  mutate(stain_um = size * 1000,
         stain_source = if_else(is.finite(stain_um), "growth.csv", "missing"))
if (!is.finite(meta$stain_um[meta$fragment == "54_DS"])) {
  ds_mean_um <- read.csv(file.path(base_dir, "growth.csv")) %>%
    filter(condition == "DS", is.finite(size)) %>%
    summarise(mean_mm = mean(size)) %>% pull(mean_mm)
  meta$stain_um[meta$fragment == "54_DS"] <- round(ds_mean_um, 3) * 1000
  meta$stain_source[meta$fragment == "54_DS"] <- "DS treatment mean (imputed)"
}
stopifnot(all(is.finite(meta$stain_um)), all(meta$stain_um > top_exclude))
print(meta)

# The first two digits identify the fragment, e.g. 271_DD is a second scan of 27_DD.
thick <- read.csv(file.path(base_dir, "Meam_thickness_2025_Python_um.csv"), check.names = FALSE) %>%
  pivot_longer(-slice, names_to = "scan", values_to = "Thickness") %>%
  filter(is.finite(Thickness)) %>%
  mutate(fragment = paste0(substr(sub("_.*", "", scan), 1, 2), "_", sub(".*_", "", scan)),
         um = slice * voxel_um) %>%
  left_join(meta, by = "fragment") %>% mutate(rel_um = um - stain_um)
stopifnot(!anyNA(thick$colony_id), !anyNA(thick$stain_um))

# First average slices per scan, then average technical scans within fragment.
# Only the specified new-growth region is tested.
new_frag <- thick %>% filter(um > top_exclude, um <= stain_um) %>%
  group_by(scan, fragment, colony_id, Treatment, Origin, Transplant, stain_source) %>%
  summarise(Thickness = mean(Thickness), n_slices = n(), .groups = "drop") %>%
  group_by(fragment, colony_id, Treatment, Origin, Transplant, stain_source) %>%
  summarise(Thickness = mean(Thickness), n_scans = n(), .groups = "drop")
stopifnot(nrow(new_frag) == nrow(meta), !anyDuplicated(new_frag$fragment))

# Porosity: whole-VOI percentages 
poros_scan <- read.csv(file.path(base_dir, "Porosity_python_2025.csv")) %>%
  transmute(scan = as.character(sample), Porosity = total_porosity_perc)
porosity_label <- "Total porosity of scanned volume (%)"
stopifnot(all(is.finite(poros_scan$Porosity)),
          all(poros_scan$Porosity >= 0 & poros_scan$Porosity <= 100))
# Equal weight for technical scans of the same fragment, then fit colony LMM.
poros <- poros_scan %>%
  mutate(fragment = paste0(substr(sub("_.*", "", scan), 1, 2), "_", sub(".*_", "", scan))) %>%
  group_by(fragment) %>% summarise(Porosity = mean(Porosity), n_scans = n(), .groups = "drop") %>%
  left_join(select(meta, fragment, colony_id, Treatment, Origin, Transplant), by = "fragment")
stopifnot(nrow(poros) == nrow(meta), !anyNA(poros$colony_id), all(is.finite(poros$Porosity)))

summarise_trait <- function(d, trait) {
  d %>% group_by(Treatment) %>% summarise(n = n(), mean = mean(.data[[trait]]),
    SE = sd(.data[[trait]]) / sqrt(n()), min = min(.data[[trait]]), max = max(.data[[trait]]), .groups = "drop")
}
new_summary <- summarise_trait(new_frag, "Thickness")
poros_summary <- summarise_trait(poros, "Porosity")

# Same factorial model and Satterthwaite tests as the original split-plot model.
fit_trait <- function(d, trait) {
  fit <- lmer(as.formula(paste(trait, "~ Origin * Transplant + (1 | colony_id)")), data = droplevels(d), REML = TRUE)
  print(anova(fit, type = 2, ddf = "Satterthwaite"))
  print(VarCorr(fit)); cat("Singular fit:", lme4::isSingular(fit), "\n")
  # Two planned within-origin contrasts, with one Holm correction across both.
  em <- emmeans(fit, ~ Transplant | Origin, lmer.df = "satterthwaite")
  print(summary(pairs(em), by = NULL, adjust = "holm", infer = c(TRUE, TRUE)))
  invisible(fit)
}

run_stats <- function() {
  cat("\nNew-growth thickness: fragment summary\n"); print(new_summary)
  cat("\nThickness model\n"); fit_new <- fit_trait(new_frag, "Thickness")
  cat("\nWhole-VOI porosity: fragment summary\n"); print(poros_summary)
  cat("\nPorosity model\n"); fit_por <- fit_trait(poros, "Porosity")
  invisible(list(thickness = fit_new, porosity = fit_por))
}
sink(file.path(out_dir, "skeletal_new_growth_statistics.txt"), split = TRUE)
fits <- tryCatch(run_stats(), finally = sink())
write.csv(new_frag, file.path(out_dir, "thickness_new_growth_fragments.csv"), row.names = FALSE)
write.csv(new_summary, file.path(out_dir, "thickness_new_growth_summary.csv"), row.names = FALSE)
write.csv(poros_scan, file.path(out_dir, "porosity_whole_VOI_scans.csv"), row.names = FALSE)
write.csv(poros, file.path(out_dir, "porosity_whole_VOI_fragments.csv"), row.names = FALSE)
write.csv(poros_summary, file.path(out_dir, "porosity_whole_VOI_summary.csv"), row.names = FALSE)
write.csv(meta, file.path(out_dir, "microCT_fragment_metadata.csv"), row.names = FALSE)

# Fragment-level plots: points are biological fragments, lines link paired halves.
plot_trait <- function(d, trait, ylabel) {
  ggplot(d, aes(Treatment, .data[[trait]], colour = Treatment)) +
    geom_line(aes(group = colony_id), colour = "grey65", linewidth = 0.4) +
    geom_point(size = 2.5) +
    stat_summary(fun = mean, geom = "crossbar", width = 0.45, linewidth = 0.4) +
    scale_colour_manual(values = treat_cols) + theme_bw() + labs(x = NULL, y = ylabel)
}
p_new <- plot_trait(new_frag, "Thickness", "Mean new-growth skeletal thickness (µm)")
p_por <- plot_trait(poros, "Porosity", porosity_label)
print(p_new); print(p_por)
ggsave(file.path(out_dir, "skeletal_thickness_new_growth.pdf"), p_new, width = 5, height = 4)
ggsave(file.path(out_dir, "skeletal_porosity_whole_VOI.pdf"), p_por, width = 5, height = 4)

# Combined two-panel paired plot, with independent y scales and identical
# treatment order/colors. No extra plotting package is needed.
thickness_label <- "Mean new-growth skeletal thickness (µm)"
paired_data <- bind_rows(
  new_frag %>% transmute(fragment, colony_id, Treatment,
                         Trait = thickness_label, Value = Thickness),
  poros %>% transmute(fragment, colony_id, Treatment,
                       Trait = porosity_label, Value = Porosity)
) %>% mutate(Trait = factor(Trait, levels = c(thickness_label, porosity_label)))

# plot

# Common plotting theme
paired_theme <- theme_bw(base_size = 12) +
  theme(
    legend.position = "none",
    axis.title.x = element_blank(),
    axis.title.y = element_text(size = 12, colour = "black"),
    axis.text = element_text(size = 10, colour = "black"),
    panel.grid.major = element_line(colour = "grey90"),
    panel.grid.minor = element_line(colour = "grey95"),
    panel.border = element_rect(colour = "grey40", linewidth = 0.5),
    plot.tag = element_text(face = "bold", size = 12),
    plot.margin = margin(5, 10, 5, 5)
  )

# A. Mean skeletal thickness
p_thickness <- ggplot(new_frag,
                      aes(Treatment, Thickness, colour = Treatment)) +
  geom_line(aes(group = colony_id),
            colour = "grey65", linewidth = 0.45) +
  geom_point(size = 2.6) +
  stat_summary(fun = mean,
               fun.min = mean,
               fun.max = mean,
               geom = "crossbar",
               width = 0.45,
               linewidth = 0.5) +
  scale_colour_manual(values = treat_cols) +
  labs(y = "Mean skeletal thickness (µm)") +
  paired_theme

# B. Total skeletal porosity
p_porosity <- ggplot(poros,
                     aes(Treatment, Porosity, colour = Treatment)) +
  geom_line(aes(group = colony_id),
            colour = "grey65", linewidth = 0.45) +
  geom_point(size = 2.6) +
  stat_summary(fun = mean,
               fun.min = mean,
               fun.max = mean,
               geom = "crossbar",
               width = 0.45,
               linewidth = 0.5) +
  scale_colour_manual(values = treat_cols) +
  labs(y = "Total porosity (%)") +
  paired_theme

# Combine panels
p_paired <- (p_thickness | p_porosity) +
  plot_annotation(tag_levels = "A")

print(p_paired)

# Save figure
paired_name <- "skeletal_thickness_porosity_paired_whole_VOI"

ggsave(
  file.path(out_dir, paste0(paired_name, ".pdf")),
  p_paired,
  width = 18, height = 8.5, units = "cm"
)

ggsave(
  file.path(out_dir, paste0(paired_name, ".png")),
  p_paired,
  width = 18, height = 8.5, units = "cm",
  dpi = 600, bg = "white"
)

saveRDS(p_thickness, file.path(out_dir, "p_thickness.rds"))
saveRDS(p_porosity, file.path(out_dir, "p_porosity.rds"))

# Full surface-referenced skeletal thickness profile 
# Includes all available slices from the skeletal surface to 4000 um.
# The older skeleton is shown for context, but is NOT used for any thickness
# comparison. The new-growth LMM above still uses each specimen's own stain
# boundary and excludes the first 150 um.

profile_full_frag <- thick %>%
  filter(um >= 0, um <= profile_max_um) %>%
  group_by(fragment, Treatment, um) %>%
  summarise(Thickness = mean(Thickness), n_scans = n_distinct(scan), .groups = "drop")

profile_full <- profile_full_frag %>%
  group_by(Treatment, um) %>%
  summarise(Mean = mean(Thickness),
            n = n(),
            SD = sd(Thickness),
            SE = SD / sqrt(n),
            .groups = "drop") %>%
  mutate(Treatment = factor(Treatment, levels = profile_levels),
         Error = if (profile_uncertainty == "SD") SD else SE) %>%
  arrange(Treatment, um)

# Save n and both uncertainty measures for every depth, including n = 1.
write.csv(profile_full_frag, file.path(out_dir, "skeletal_thickness_full_profile_fragments.csv"), row.names = FALSE)
write.csv(profile_full, file.path(out_dir, "skeletal_thickness_full_profile_summary.csv"), row.names = FALSE)

# Plot only depths with at least two independent fragments in a treatment.
# Break paths/ribbons at missing depth intervals rather than joining across gaps.
profile_plot <- profile_full %>%
  filter(n >= 2) %>%
  group_by(Treatment) %>%
  mutate(segment = cumsum(c(TRUE, diff(um) > voxel_um + 1e-6))) %>%
  ungroup()
stopifnot(nrow(profile_plot) > 0)

p_full <- ggplot(profile_plot, aes(x = Mean, y = um, colour = Treatment,
                                  fill = Treatment, group = interaction(Treatment, segment))) +
  geom_ribbon(aes(xmin = Mean - Error, xmax = Mean + Error),
              orientation = "y", alpha = 0.20, colour = NA) +
  geom_path(linewidth = 0.85) +
  geom_point(size = 0.75, alpha = 0.85) +
  scale_y_reverse(limits = c(profile_max_um, 0),
                  breaks = seq(0, profile_max_um, by = 1000),
                  expand = expansion(mult = c(0, 0))) +
  scale_colour_manual(values = treat_cols, breaks = profile_levels) +
  scale_fill_manual(values = treat_cols, breaks = profile_levels) +
  labs(x = "Skeletal Thickness (µm)", y = "Growth axis (µm)",
       colour = "Treatment", fill = "Treatment") +
  theme_minimal(base_size = 13) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "grey90", linewidth = 0.4),
        axis.title = element_text(colour = "black"),
        axis.text = element_text(colour = "black"),
        legend.position = "right",
        legend.key = element_blank())

# Optional sparse horizontal error bars (the ribbon already shows uncertainty).
if (profile_show_errorbars) {
  errorbar_data <- profile_plot %>%
    filter(um %% profile_errorbar_spacing_um == 0)
  p_full <- p_full +
    geom_errorbar(data = errorbar_data,
                  aes(xmin = Mean - Error, xmax = Mean + Error),
                  orientation = "y", width = 65, linewidth = 0.4,
                  show.legend = FALSE)
}

print(p_full)
ggsave(file.path(out_dir, "skeletal_thickness_full_profile.pdf"), p_full,
       width = 7.5, height = 4.5, units = "in")
ggsave(file.path(out_dir, "skeletal_thickness_full_profile.png"), p_full,
       width = 7.5, height = 4.5, units = "in", dpi = 600, bg = "white")

