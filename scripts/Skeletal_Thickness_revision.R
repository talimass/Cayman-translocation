###############################################################################
# Skeletal thickness (micro-CT, BoneJ Mean Thickness 3D) — REVISION VERSION
# Skalon et al., iScience revision (Reviewer #3, major comment 5 and
# results comment "Skeletal thickness is never statistically tested")
#
# What is new compared with the original script:
#   1. Every profile is aligned to ITS OWN alizarin stain line
#      (per-specimen extension, from growth.csv), instead of one dashed line
#      at 2000 um for all treatments.
#   2. Technical replicate scans (e.g. 27_DD and 271_DD) are averaged within
#      fragment, so SEM and all tests use the FRAGMENT as the replicate
#      (n = 3 fragments per treatment), not individual scans.
#   3. Formal tests on (a) the new-growth band (surface -> stain line),
#      (b) the pre-transplant skeleton just below the stain line and
#      (c) the within-specimen change (new - pre-transplant), which uses each
#      specimen as its own control for colony-level baseline thickness.
#      Two-way ANOVA (origin x transplant depth), Tukey post hoc, LMM with
#      fragment as random effect, and permutation tests (small n).
#   4. Profile-level GAMM with AR(1) errors as a sensitivity analysis.
#   5. Porosity and whole-volume mean thickness are tested as well.
#   6. Fixed bugs in the original script: the "-------" separator lines were
#      not commented out (R tried to apply unary minus to the ggplot and
#      stopped), and the first SEM plot used xmin/xmax on the y variable.
###############################################################################

# ---- Libraries --------------------------------------------------------------
library(tidyverse)
library(lme4)
library(lmerTest)   # Satterthwaite df for lmer
library(emmeans)
library(car)        # Anova(), leveneTest()
library(mgcv)       # GAMM sensitivity analysis

# ---- Paths ------------------------------------------------------------------
base_dir    <- "/Users/talimass/Documents/Documents - MacBook Pro/GitHub/Cayman-translocation"
thick_file  <- file.path(base_dir, "Data", "Meam_thickness_2025_Python_um.csv")
poros_file  <- file.path(base_dir, "Data", "Porosity_python_2025.csv")
output_path <- file.path(base_dir, "Ranalysis", "output")
dir.create(output_path, showWarnings = FALSE, recursive = TRUE)

# ---- Analysis settings ------------------------------------------------------
voxel_um     <- 15    # slice thickness (um)
top_exclude  <- 150   # um; first 10 slices = partial septal tips at the surface
old_window   <- 1000  # um of pre-transplant skeleton analysed below the stain line
treat_levels <- c("SS", "SD", "DD", "DS")
treat_cols   <- c(SS = "#66C2A5", SD = "#FC8D62", DD = "#8DA0CB", DS = "#E78AC3")

###############################################################################
# 1. Specimen metadata: stain-line position, site, colony
###############################################################################
# Stain line = distance from the top of the septa to the lower edge of the
# alizarin band (= "size", mm, in Data/growth.csv), i.e. the same measurement
# used for linear extension (Fig. 2C).
# All micro-CT specimens come from Martha's Finyard (MF).
# 54_DS has no extension value in growth.csv -> DS treatment mean (2.307 mm)
# is used and flagged. If the stain line was measured directly on the micro-CT
# stack (green line in Fig. 2E-H), replace ext_mm with those values.
#
# colony_id: parent colony of each fragment. The scanned SS and SD fragments
# are the two halves of the same three shallow colonies, and DD and DS the two
# halves of the same three deep colonies (pairs confirmed by T. Mass):
# S1 = 40_SD + 65_SS, S2 = 46_SD + 63_SS, S3 = 48_SD + 61_SS,
# D1 = 27_DD + 52_DS, D2 = 29_DD + 54_DS, D3 = 30_DD + 50_DS.
# With colony_id filled in, the thickness models are split-plot models (origin
# tested between colonies, transplant depth within colonies, between halves).
meta <- tribble(
  ~fragment, ~ext_mm, ~ext_source,              ~site, ~colony_id,
  "27_DD",   2.575,   "growth.csv",             "MF",  "D1",
  "29_DD",   1.487,   "growth.csv",             "MF",  "D2",
  "30_DD",   2.873,   "growth.csv",             "MF",  "D3",
  "40_SD",   2.486,   "growth.csv",             "MF",  "S1",
  "46_SD",   1.844,   "growth.csv",             "MF",  "S2",
  "48_SD",   2.148,   "growth.csv",             "MF",  "S3",
  "50_DS",   2.223,   "growth.csv",             "MF",  "D3",
  "52_DS",   3.103,   "growth.csv",             "MF",  "D1",
  "54_DS",   2.307,   "DS mean (no value)",     "MF",  "D2",
  "61_SS",   3.266,   "growth.csv",             "MF",  "S3",
  "63_SS",   3.218,   "growth.csv",             "MF",  "S2",
  "65_SS",   3.018,   "growth.csv",             "MF",  "S1"
) %>%
  mutate(stain_um  = ext_mm * 1000,
         colony_id = ifelse(is.na(colony_id), fragment, colony_id))

###############################################################################
# 2. Read and reshape thickness profiles
###############################################################################
df <- read.csv(thick_file, check.names = FALSE)

# Scan names: "27_DD" = first scan, "271_DD" = second (technical) scan of the
# same fragment -> fragment = first two digits + treatment.
data_long <- df %>%
  pivot_longer(-slice, names_to = "scan", values_to = "Thickness") %>%
  filter(!is.na(Thickness)) %>%
  mutate(
    Treatment  = factor(sub(".*_", "", scan), levels = treat_levels),
    fragment   = paste0(substr(sub("_.*", "", scan), 1, 2), "_", Treatment),
    Origin     = factor(substr(as.character(Treatment), 1, 1), levels = c("S", "D")),
    Transplant = factor(substr(as.character(Treatment), 2, 2), levels = c("S", "D")),
    um         = slice * voxel_um
  ) %>%
  left_join(meta, by = "fragment") %>%
  mutate(rel_um = um - stain_um)   # <0 = new growth (above stain), >0 = older skeleton

stopifnot(!any(is.na(data_long$stain_um)))

# Sample size table (for the Methods / figure legend)
n_table <- data_long %>%
  distinct(Treatment, fragment, scan) %>%
  group_by(Treatment) %>%
  summarise(n_fragments = n_distinct(fragment),
            n_scans     = n(),
            fragments   = paste(unique(fragment), collapse = ", "),
            .groups = "drop")
print(n_table)

# Fragment-level profiles: average technical replicate scans slice by slice
frag_prof <- data_long %>%
  group_by(fragment, colony_id, Treatment, Origin, Transplant, slice, um, stain_um, rel_um) %>%
  summarise(Thickness = mean(Thickness), n_scans = n(), .groups = "drop")

###############################################################################
# 3. Figures
###############################################################################
# ---- 3a. Original layout (depth from surface), SEM across fragments, and a
#          treatment-specific dashed stain line (mean of specimens) ------------
summary_df <- frag_prof %>%
  group_by(slice, um, Treatment) %>%
  summarise(Mean_Thickness = mean(Thickness),
            SD  = sd(Thickness),
            n   = n(),                      # number of fragments
            SEM = SD / sqrt(n),
            .groups = "drop") %>%
  filter(n >= 2)

stain_by_trt <- meta %>%
  mutate(Treatment = factor(sub(".*_", "", fragment), levels = treat_levels)) %>%
  group_by(Treatment) %>%
  summarise(stain_um = mean(stain_um), .groups = "drop")

plot_depth_sem <- ggplot(summary_df, aes(x = Mean_Thickness, y = um, colour = Treatment)) +
  geom_errorbarh(aes(xmin = Mean_Thickness - SEM, xmax = Mean_Thickness + SEM),
                 height = 0, alpha = 0.25) +
  geom_point(size = 0.8, alpha = 0.7) +
  geom_hline(data = stain_by_trt,
             aes(yintercept = stain_um, colour = Treatment),
             linetype = "dashed", linewidth = 0.8) +
  scale_y_reverse() +
  scale_colour_manual(values = treat_cols) +
  theme_minimal() +
  labs(x = "Skeletal thickness (µm)", y = "Depth from skeletal surface (µm)",
       caption = "Mean ± SEM of fragments (n = 3 per treatment); dashed lines = mean stain-line depth per treatment")
print(plot_depth_sem)

# ---- 3b. Profiles aligned to each specimen's own stain line ----------------
aligned_sum <- frag_prof %>%
  mutate(rel_bin = round(rel_um / voxel_um) * voxel_um) %>%
  group_by(Treatment, rel_bin) %>%
  summarise(Mean = mean(Thickness), SD = sd(Thickness),
            n = n_distinct(fragment), SEM = SD / sqrt(n), .groups = "drop") %>%
  filter(n >= 2) %>%
  arrange(Treatment, rel_bin)

plot_aligned <- ggplot(aligned_sum, aes(y = rel_bin)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = 0,
           fill = "grey90", alpha = 0.5) +
  geom_ribbon(aes(xmin = Mean - SEM, xmax = Mean + SEM, fill = Treatment),
              alpha = 0.2, orientation = "y") +
  geom_path(aes(x = Mean, colour = Treatment), linewidth = 0.7) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.8) +
  scale_y_reverse() +
  scale_colour_manual(values = treat_cols) +
  scale_fill_manual(values = treat_cols) +
  theme_minimal() +
  labs(x = "Skeletal thickness (µm)",
       y = "Distance from alizarin stain line (µm)",
       caption = "0 = each specimen's own stain line; shaded area = skeleton deposited during transplantation.\nMean ± SEM of fragments (n = 3 per treatment; bins with < 2 fragments omitted).")
print(plot_aligned)

ggsave(file.path(output_path, "skeletal_thickness_depth_SEM_stainlines.pdf"),
       plot_depth_sem, width = 6, height = 7)
ggsave(file.path(output_path, "skeletal_thickness_depth_SEM_stainlines.png"),
       plot_depth_sem, width = 6, height = 7, dpi = 300)
ggsave(file.path(output_path, "skeletal_thickness_aligned_to_stain.pdf"),
       plot_aligned, width = 6, height = 7)
ggsave(file.path(output_path, "skeletal_thickness_aligned_to_stain.png"),
       plot_aligned, width = 6, height = 7, dpi = 300)

###############################################################################
# 4. Zone means: new-growth band vs pre-transplant skeleton
###############################################################################
# New growth     : top_exclude < depth <= stain line
# Pre-transplant : stain line  < depth <= stain line + old_window
zone_scan <- data_long %>%
  mutate(Zone = case_when(
    um > top_exclude & um <= stain_um              ~ "New",
    um > stain_um    & um <= stain_um + old_window ~ "Pre",
    TRUE ~ NA_character_)) %>%
  filter(!is.na(Zone)) %>%
  group_by(scan, fragment, colony_id, Treatment, Origin, Transplant, Zone) %>%
  summarise(Thickness = mean(Thickness), n_slices = n(), .groups = "drop") %>%
  mutate(Zone = factor(Zone, levels = c("Pre", "New")))

# Fragment level (technical scans averaged) -> one value per fragment and zone
zone_frag <- zone_scan %>%
  group_by(fragment, colony_id, Treatment, Origin, Transplant, Zone) %>%
  summarise(Thickness = mean(Thickness), .groups = "drop")

zone_wide <- zone_frag %>%
  pivot_wider(names_from = Zone, values_from = Thickness) %>%
  mutate(Delta = New - Pre)   # within-specimen change

zone_summary <- zone_wide %>%
  group_by(Treatment) %>%
  summarise(n = n(),
            across(c(New, Pre, Delta),
                   list(mean = mean, sem = ~ sd(.x) / sqrt(length(.x)))),
            .groups = "drop")
print(zone_summary, width = Inf)
write.csv(zone_wide,    file.path(output_path, "thickness_zone_means_per_fragment.csv"), row.names = FALSE)
write.csv(zone_summary, file.path(output_path, "thickness_zone_summary_by_treatment.csv"), row.names = FALSE)

###############################################################################
# 5. Statistics
###############################################################################
stats_file <- file.path(output_path, "skeletal_thickness_statistics.txt")
sink(stats_file, split = TRUE)

cat("==== Micro-CT sample size ====\n"); print(n_table)
cat("\nStain-line source per fragment:\n"); print(meta %>% select(fragment, ext_mm, ext_source))
cat("\n==== Zone means per treatment (fragment level) ====\n"); print(as.data.frame(zone_summary))

# Helper: partial eta squared from a car::Anova table
peta2 <- function(a) {
  ss <- a[["Sum Sq"]]; res <- ss[nrow(a)]
  out <- data.frame(term = rownames(a)[-nrow(a)],
                    partial_eta2 = round(ss[-nrow(a)] / (ss[-nrow(a)] + res), 3))
  out
}

# ---- 5a. Two-way ANOVA (origin x transplant depth) on fragment means ---------
for (resp in c("New", "Pre", "Delta")) {
  cat("\n\n==== Two-way ANOVA:", resp, "~ Origin * Transplant (fragment means) ====\n")
  fit <- lm(as.formula(paste(resp, "~ Origin * Transplant")), data = zone_wide)
  a   <- Anova(fit, type = 2)
  print(a); print(peta2(a))
  cat("Shapiro-Wilk on residuals: p =", signif(shapiro.test(resid(fit))$p.value, 3), "\n")
  cat("Levene test across treatments: p =",
      signif(leveneTest(as.formula(paste(resp, "~ Treatment")), data = zone_wide)[1, "Pr(>F)"], 3), "\n")

  # one-way with Tukey post hoc (same structure as the other traits in the paper)
  fit1 <- lm(as.formula(paste(resp, "~ Treatment")), data = zone_wide)
  cat("\nOne-way ANOVA (Treatment):\n"); print(Anova(fit1, type = 2))
  print(emmeans(fit1, pairwise ~ Treatment, adjust = "tukey"))
}

# ---- 5a-bis. Split-plot model and paired halves (needs colony_id) ------------
# Origin varies between colonies; transplant depth varies within colonies
# (the two halves). Colony is therefore a random effect, and the transplant
# effect is estimated from the paired halves.
has_colony <- any(meta$colony_id != meta$fragment)
if (has_colony) {
  for (resp in c("New", "Pre", "Delta")) {
    cat("\n\n==== Split-plot LMM:", resp, "~ Origin * Transplant + (1 | colony_id) ====\n")
    fit_sp <- lmer(as.formula(paste(resp, "~ Origin * Transplant + (1 | colony_id)")),
                   data = zone_wide, REML = TRUE)
    print(anova(fit_sp, type = 2, ddf = "Satterthwaite"))
    print(summary(fit_sp)$varcor)
    cat("\nTransplant effect within each origin (paired halves):\n")
    print(emmeans(fit_sp, pairwise ~ Transplant | Origin, lmer.df = "satterthwaite"))
  }

  cat("\n\n==== Paired t-tests: halves of the same colony (S = shallow, D = deep transplant) ====\n")
  halves <- zone_wide %>%
    select(colony_id, Origin, Transplant, New, Pre, Delta) %>%
    pivot_wider(names_from = Transplant, values_from = c(New, Pre, Delta))
  print(as.data.frame(halves))
  for (o in c("S", "D")) for (v in c("New", "Pre", "Delta")) {
    h  <- filter(halves, Origin == o)
    tt <- t.test(h[[paste0(v, "_S")]], h[[paste0(v, "_D")]], paired = TRUE)
    cat(sprintf("Origin %s, %-5s: mean diff (S - D half) = %6.1f um, t(%d) = %5.2f, p = %.3f\n",
                o, v, tt$estimate, as.integer(tt$parameter), tt$statistic, tt$p.value))
  }
} else {
  cat("\n\nNOTE: colony_id not filled in -> split-plot model and paired tests skipped.\n")
}

# ---- 5b. Permutation tests (robust to n = 3 per treatment) -------------------
perm_F <- function(y, g, nperm = 9999, seed = 2025) {
  set.seed(seed)
  F0 <- anova(lm(y ~ g))[1, "F value"]
  Fp <- replicate(nperm, anova(lm(y ~ sample(g)))[1, "F value"])
  c(F_obs = F0, p_perm = (sum(Fp >= F0) + 1) / (nperm + 1))
}
cat("\n\n==== Permutation tests (Treatment, 9999 permutations) ====\n")
for (resp in c("New", "Pre", "Delta")) {
  cat(resp, ": "); print(round(perm_F(zone_wide[[resp]], zone_wide$Treatment), 4))
}
cat("Delta, Origin only: "); print(round(perm_F(zone_wide$Delta, zone_wide$Origin), 4))

# ---- 5c. Linear mixed model on scan-level zone means -------------------------
# Random intercept for fragment absorbs colony-level baseline thickness and the
# non-independence of technical replicate scans. If parent colonies are filled
# in meta$colony_id and differ from fragment, use (1 | colony_id/fragment).
re_term <- if (any(meta$colony_id != meta$fragment)) "(1 | colony_id/fragment)" else "(1 | fragment)"
cat("\n\n==== LMM: Thickness ~ Origin * Transplant * Zone +", re_term, "====\n")
lmm <- lmer(as.formula(paste("Thickness ~ Origin * Transplant * Zone +", re_term)),
            data = zone_scan, REML = TRUE)
print(anova(lmm, type = 2, ddf = "Satterthwaite"))
print(summary(lmm)$varcor)
cat("\nNew vs Pre-transplant within each treatment:\n")
lmm_t <- lmer(as.formula(paste("Thickness ~ Treatment * Zone +", re_term)),
              data = zone_scan, REML = TRUE)
print(emmeans(lmm_t, pairwise ~ Zone | Treatment))
cat("\nTreatments compared within each zone (Tukey):\n")
print(emmeans(lmm_t, pairwise ~ Treatment | Zone, adjust = "tukey"))

# ---- 5d. Sensitivity to zone definitions -------------------------------------
cat("\n\n==== Sensitivity: p-values for Treatment (one-way) under other zone limits ====\n")
sens <- expand_grid(top = c(0, 150, 300), win = c(500, 1000, 1500)) %>%
  pmap_dfr(function(top, win) {
    w <- data_long %>%
      mutate(Zone = case_when(um > top & um <= stain_um ~ "New",
                              um > stain_um & um <= stain_um + win ~ "Pre")) %>%
      filter(!is.na(Zone)) %>%
      group_by(fragment, Treatment, Origin, Zone) %>%
      summarise(Thickness = mean(Thickness), .groups = "drop") %>%
      pivot_wider(names_from = Zone, values_from = Thickness) %>%
      mutate(Delta = New - Pre)
    tibble(top_exclude = top, old_window = win,
           p_New   = anova(lm(New   ~ Treatment, w))[1, 5],
           p_Pre   = anova(lm(Pre   ~ Treatment, w))[1, 5],
           p_Delta = anova(lm(Delta ~ Treatment, w))[1, 5])
  })
print(as.data.frame(sens), digits = 3)

# Excluding 54_DS (stain line imputed)
cat("\nExcluding 54_DS (imputed stain line):\n")
zw54 <- filter(zone_wide, fragment != "54_DS")
for (resp in c("New", "Pre", "Delta")) {
  cat(resp, ": "); print(Anova(lm(as.formula(paste(resp, "~ Origin * Transplant")), data = zw54), type = 2))
}

# ---- 5e. Profile-level GAMM (sensitivity) ------------------------------------
# Thickness along the aligned axis, treatment-specific smooths, fragment random
# effect, AR(1) residuals for neighbouring-slice autocorrelation.
cat("\n\n==== GAMM on aligned profiles (rel_um from -1300 to +1000 um) ====\n")
gdat <- frag_prof %>%
  filter(rel_um >= -1300, rel_um <= 1000) %>%
  mutate(fragment = factor(fragment)) %>%
  arrange(fragment, rel_um) %>%
  group_by(fragment) %>%
  mutate(start_event = row_number() == 1) %>%
  ungroup()

g0  <- bam(Thickness ~ Treatment + s(rel_um, by = Treatment, k = 20) +
             s(fragment, bs = "re"), data = gdat, method = "fREML")
rho <- acf(resid(g0), plot = FALSE)$acf[2]
cat("AR(1) rho =", round(rho, 3), "\n")

g_full <- bam(Thickness ~ Treatment + s(rel_um, by = Treatment, k = 20) +
                s(fragment, bs = "re"),
              data = gdat, rho = rho, AR.start = gdat$start_event, method = "ML")
g_null <- bam(Thickness ~ s(rel_um, k = 20) + s(fragment, bs = "re"),
              data = gdat, rho = rho, AR.start = gdat$start_event, method = "ML")
print(summary(g_full))
cat("\nAIC, treatment-specific profiles vs one common profile:\n")
print(AIC(g_full, g_null))

# ---- 5f. Porosity and whole-volume mean thickness ----------------------------
cat("\n\n==== Porosity and whole-VOI mean thickness (fragment means) ====\n")
poros <- read.csv(poros_file) %>%
  mutate(Treatment  = factor(sub(".*_", "", sample), levels = treat_levels),
         Origin     = factor(substr(as.character(Treatment), 1, 1), levels = c("S", "D")),
         Transplant = factor(substr(as.character(Treatment), 2, 2), levels = c("S", "D"))) %>%
  group_by(sample, Treatment, Origin, Transplant) %>%     # average replicate scans
  summarise(across(c(total_porosity_perc, mean_thickness_um), mean), n_scans = n(),
            .groups = "drop")
print(poros %>% group_by(Treatment) %>%
        summarise(n = n(),
                  porosity_mean = mean(total_porosity_perc),
                  porosity_sem  = sd(total_porosity_perc) / sqrt(n()),
                  thick_mean    = mean(mean_thickness_um),
                  thick_sem     = sd(mean_thickness_um) / sqrt(n())))
poros <- poros %>% mutate(fragment = sample) %>%
  left_join(select(meta, fragment, colony_id), by = "fragment")
for (resp in c("total_porosity_perc", "mean_thickness_um")) {
  cat("\n--", resp, "--\n")
  cat("Split-plot LMM (colony random effect):\n")
  print(anova(lmer(as.formula(paste(resp, "~ Origin * Transplant + (1 | colony_id)")),
                   data = poros), type = 2, ddf = "Satterthwaite"))
  a <- Anova(lm(as.formula(paste(resp, "~ Origin * Transplant")), data = poros), type = 2)
  print(a); print(peta2(a))
  print(emmeans(lm(as.formula(paste(resp, "~ Treatment")), data = poros),
                pairwise ~ Treatment, adjust = "tukey"))
}

sink()
cat("\nAll statistics written to:", stats_file, "\n")

# ---- 6. Zone figure (for Fig. 2 or the supplement) --------------------------
plot_zones <- zone_frag %>%
  mutate(Zone = recode(Zone, Pre = "Pre-transplant", New = "New growth")) %>%
  ggplot(aes(x = Treatment, y = Thickness, colour = Treatment)) +
  geom_line(aes(group = fragment), colour = "grey70") +
  stat_summary(fun = mean, geom = "crossbar", width = 0.5, linewidth = 0.4) +
  geom_point(size = 2.5) +
  facet_wrap(~ Zone) +
  scale_colour_manual(values = treat_cols) +
  theme_bw() +
  labs(y = "Mean skeletal thickness (µm)", x = NULL,
       caption = "Points = fragments (technical scans averaged); bar = treatment mean")
print(plot_zones)
ggsave(file.path(output_path, "skeletal_thickness_zones.pdf"), plot_zones, width = 7, height = 4)
ggsave(file.path(output_path, "skeletal_thickness_zones.png"), plot_zones, width = 7, height = 4, dpi = 300)

# Delta plot (within-specimen change)
plot_delta <- ggplot(zone_wide, aes(x = Treatment, y = Delta, colour = Treatment)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  stat_summary(fun = mean, geom = "crossbar", width = 0.5, linewidth = 0.4) +
  geom_point(size = 2.5) +
  scale_colour_manual(values = treat_cols) +
  theme_bw() +
  labs(y = "Δ thickness, new growth − pre-transplant (µm)", x = NULL)
print(plot_delta)
ggsave(file.path(output_path, "skeletal_thickness_delta.pdf"), plot_delta, width = 4.5, height = 4)
ggsave(file.path(output_path, "skeletal_thickness_delta.png"), plot_delta, width = 4.5, height = 4, dpi = 300)
