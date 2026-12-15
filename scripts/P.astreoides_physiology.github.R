library(ggplot2)
library(dplyr)
library(rstatix)
library(ggpubr)
library(car)
library(cowplot)
library(gridExtra)
library(dplyr)
library(multcompView)
library(EnvStats)
library(FSA)
library(emmeans)
library(ARTool)
library(vegan)
library(pairwiseAdonis)
library(plotly)
library(rstatix)
library(tidyverse)
library(MASS)
library(patchwork)
library(goft)
library(boot)
library(ggpattern)
library(lme4)
library(lmerTest)
library(fitdistrplus)
library(nlme)
# working directory
setwd("~/haifa/cayman/P.astreoides_physiology/github3/revision/")
#save.image("physio.revision.iScience.R")
load("physio.revision.iScience.R")
##### physiology #####
# opening file, checking, replacing characters to vectors when needed
physio <- read.csv('Physiology_P.astreoides2_revision_with_ids.csv', stringsAsFactors = F)
str(physio)
#View(physio)
physio$Treatment = factor(physio$Treatment, levels = c("S", "SS", "SD", "D", "DD", "DS"))
physio$Coral = factor(physio$Coral, levels = c("MF", "CC"))
physio$Month = factor(physio$Month, levels = c("Nov", "July"))
physio$colony_id <- paste(physio$colony, physio$origin, physio$Coral, sep = "_")
physio$coral_id <- paste(physio$coral.number, physio$origin, physio$Coral, sep = "_")
physio$split_colony_id <- as.factor(physio$split_colony_id)
physio$genet_id <- as.factor(physio$genet_id)
physio <- na.omit(physio)
# adding the same theme to each plot
mytheme = theme_bw()+
  theme(axis.title.x = element_blank(),plot.title = element_text(size = 10),
        axis.text = element_text(colour = "black", size = 8), axis.title = element_text(size = 9))

# defining custom colors and patterns
fill_colors <- c(
  "S"       = "#f75f55",
  "SS"    = "#f75f55",
  "SD"    = "#f75f55",     # color like 40
  "D"       = "#00A9FF",
  "DD"    = "#00A9FF",
  "DS"    = "#00A9FF"     # color like 10
)

fill_patterns <- c(
  "S"       = "none",
  "SS"    = "circle",
  "SD"    = "stripe",   # pattern like 10→10
  "D"       = "none",
  "DD"    = "stripe",
  "DS"    = "circle" # pattern like 40→40
)


# analysis
# checking the effect of location 
vars <- physio %>% dplyr::select("cell.cm", "Protein.conc.ug.ml", "chl.cell")
adonis_result <- adonis2(vars ~ Coral, data = physio, method = "euclidean", permutations = 999)
print(adonis_result)
# no effect on vars

#### function to accumulate statistics ####

collect_lmm_stats <- function(model,
                              feature,
                              transformation = "None",
                              posthoc = NULL,
                              effect = "Treatment",
                              random_effect = "genet_id",
                              ddf = "Satterthwaite") {
  
  # Ensure that the model supports F-tests and p-values
  if (!inherits(model, "lmerModLmerTest")) {
    model <- lmerTest::as_lmerModLmerTest(model)
  }
  
  # ANOVA statistics
  anova_tab <- as.data.frame(
    anova(model, type = 3, ddf = ddf)
  )
  
  stat <- anova_tab[effect, , drop = FALSE]
  
  # Data actually used in the fitted model
  mf <- model.frame(model)
  
  # Number of levels of the random effect
  n_groups <- nlevels(
    lme4::getME(model, "flist")[[random_effect]]
  )
  
  # Sample size per treatment
  group_sizes <- table(mf[[effect]])
  
  n_per_group <- paste(
    names(group_sizes),
    as.numeric(group_sizes),
    sep = "=",
    collapse = "; "
  )
  
  # Extract post hoc comparisons
  posthoc_tab <- NULL
  significant_pairs <- NA_character_
  
  if (!is.null(posthoc)) {
    
    # Supports both emmeans(pairwise ...) and pairs(emm)
    if (inherits(posthoc, "emm_list")) {
      posthoc <- posthoc$contrasts
    }
    
    posthoc_tab <- as.data.frame(summary(posthoc))
    
    significant_pairs <- paste(
      posthoc_tab$contrast[
        !is.na(posthoc_tab$p.value) &
          posthoc_tab$p.value < 0.05
      ],
      collapse = "; "
    )
    
    if (significant_pairs == "") {
      significant_pairs <- "None"
    }
    
    posthoc_tab <- data.frame(
      Feature = feature,
      posthoc_tab
    )
  }
  
  # Create a row for the supplementary table
  stats <- data.frame(
    Feature = feature,
    Statistical_test = "LMM",
    Transformation = transformation,
    Fixed_effect = effect,
    Random_effect = random_effect,
    Model = paste(deparse(formula(model)), collapse = " "),
    Test_value = sprintf(
      "F(%g, %.2f) = %.2f",
      stat$NumDF,
      stat$DenDF,
      stat$`F value`
    ),
    NumDF = stat$NumDF,
    DenDF = stat$DenDF,
    F_value = stat$`F value`,
    p_value = stat$`Pr(>F)`,
    n = nobs(model),
    n_random_effect_levels = n_groups,
    n_per_group = n_per_group,
    Post_hoc_test = if (is.null(posthoc)) NA_character_ else "Tukey",
    Significant_comparisons = significant_pairs,
    Singular_fit = lme4::isSingular(model),
    DF_method = ddf
  )
  
  # Save all relevant information
  return(list(
    statistics = stats,
    posthoc = posthoc_tab,
    model = model,
    anova = anova_tab,
    summary = summary(model),
    variance_components = as.data.frame(VarCorr(model))
  ))
}
physio_results <- list()

#### Protein ####
# checking for normality and homoscedasticity
shapiro.test(physio$Protein.conc.ug.ml)  # data is not normal (p.value < 0.05)
leveneTest(Protein.conc.ug.ml~Treatment, d=physio) # heteroscedasticity of variance (p.value < 0.05)

#  transforming the data
shapiro.test(sqrt(physio$Protein.conc.ug.ml)) # data is normal after sqrt transformation
leveneTest(sqrt(Protein.conc.ug.ml)~Treatment, d=physio) # variance is ok

ggplot(physio, aes(x = sqrt(Protein.conc.ug.ml))) +
  geom_density() +
  mytheme

# lmer
# mixed model
model <- lmer(sqrt(Protein.conc.ug.ml) ~ Treatment + (1 | genet_id), data = physio)

summary(model)
anova(model)
nobs(model)
# diagnostics
plot(model)
table(physio$Treatment)
levels(physio$Treatment)
qqnorm(resid(model))
qqline(resid(model))

# posthoc Tukey comparisons
emm <- emmeans(model, ~ Treatment)

posthoc <- pairs(emm, adjust = "tukey")
# posthoc test
posthoc <- emmeans(model, pairwise ~ Treatment, adjust = "tukey")
p_values <- as.data.frame(posthoc$contrasts)
d <- p_values$p.value < 0.05
Names <- gsub(" ", "", p_values$contrast)
names(d) <- Names
# compact letter display
letters <- multcompLetters(d)
letters.df <- data.frame(letters$Letters)
colnames(letters.df)[1] <- "Letter"
letters.df$Treatment <- rownames(letters.df) 
placement <- physio %>% 
  group_by(Treatment) %>%
  summarise(quantile(Protein.conc.ug.ml, na.rm = TRUE)[4])
colnames(placement)[2] <- "Placement.Value"
letters.df <- left_join(letters.df, placement) 

# SAVE ALL STATISTICS
physio_results[["Protein"]] <- collect_lmm_stats(
  model,
  feature = "Protein concentration",
  transformation = "Square root",
  posthoc = posthoc
)

# boxplot with letters
protein.anova <- ggplot(physio, aes(y = (Protein.conc.ug.ml), x = Treatment)) +
  geom_boxplot_pattern(
    aes(fill = Treatment, pattern = Treatment), outlier.size = 0.5, fatten = 0.5, alpha = 1,
    lwd = 0.4, pattern_fill = "gray", pattern_density = 0.08, pattern_spacing = 0.02) +
  scale_fill_manual(values = fill_colors) +
  scale_pattern_manual(values = fill_patterns) +
  labs(y= expression("Protein concentration (" * mu * "g " * mL^{-1} * ")"), title = "Coral host protein concentration")+
  mytheme +
  guides(fill = FALSE, pattern = FALSE) +
  #scale_x_discrete(labels = c("10", "10→10", "10→40", "40", "40→40", "40→10")) +
  geom_text(data = letters.df, aes(x = Treatment, y = Placement.Value, label = Letter),
            size = 3, color = "black", hjust = -0.5, vjust = -0.8, fontface = "italic")

protein.anova

#ggsave("prot.conc.anova.jpg", protein.anova, width = 4, height = 4)

#### Protein/cm ####

# Calculate surface-area-normalized protein content
physio$Protein.ug.cm2 <- physio$Protein.conc.ug.ml *
  physio$homogenate.ml / physio$surface.area.cm.2

# Checking for normality and homoscedasticity
shapiro.test(physio$Protein.ug.cm2) # not normal
leveneTest(Protein.ug.cm2 ~ Treatment, data = physio) # not homogenious

# Checking square-root transformation
shapiro.test(sqrt(physio$Protein.ug.cm2)) #ok
leveneTest(sqrt(Protein.ug.cm2) ~ Treatment, data = physio) # ok

ggplot(physio, aes(x = sqrt(Protein.ug.cm2))) +
  geom_density() +
  mytheme

# Linear mixed model
model <- lmer(
  sqrt(Protein.ug.cm2) ~ Treatment + (1 | genet_id),
  data = physio
)

summary(model)
anova(model)
nobs(model)

# Diagnostics
plot(model)

table(model.frame(model)$Treatment)
levels(physio$Treatment)

qqnorm(resid(model))
qqline(resid(model))

shapiro.test(resid(model))
lme4::isSingular(model)

# Post hoc Tukey comparisons
emm <- emmeans(model, ~ Treatment)
posthoc <- emmeans(
  model, pairwise ~ Treatment, adjust = "tukey"
)
p_values <- as.data.frame(posthoc$contrasts)
d <- p_values$p.value < 0.05
Names <- gsub(" ", "", p_values$contrast)
names(d) <- Names

# Compact letter display
letters <- multcompLetters(d)
letters.df <- data.frame(letters$Letters)
colnames(letters.df)[1] <- "Letter"
letters.df$Treatment <- rownames(letters.df)
placement <- physio %>%
  group_by(Treatment) %>%
  summarise(
    Placement.Value = quantile(
      Protein.ug.cm2, 0.75, na.rm = TRUE
    )
  )
letters.df <- left_join(
  letters.df, placement, by = "Treatment"
)

# SAVE ALL STATISTICS
physio_results[["Protein_area"]] <- collect_lmm_stats(
  model,
  feature = "Host protein content per cm",
  transformation = "Square root",
  posthoc = posthoc
)

# Boxplot with letters
protein.cm.anova <- ggplot(
  physio, aes(y = Protein.ug.cm2, x = Treatment)
) +
  geom_boxplot_pattern(
    aes(fill = Treatment, pattern = Treatment),
    outlier.size = 0.5,
    fatten = 0.5,
    alpha = 1,
    lwd = 0.4,
    pattern_fill = "gray",
    pattern_density = 0.08,
    pattern_spacing = 0.02
  ) +
  scale_fill_manual(values = fill_colors) +
  scale_pattern_manual(values = fill_patterns) +
  labs(
    y = expression("Normalized protein content (" * mu * "g " * cm^{-2} * ")"),
    title = "Coral host protein content"
  ) +
  mytheme +
  guides(fill = "none", pattern = "none") +
  # scale_x_discrete(labels = c("10", "10→10", "10→40",
  #                             "40", "40→40", "40→10")) +
  geom_text(
    data = letters.df,
    aes(x = Treatment, y = Placement.Value, label = Letter),
    inherit.aes = FALSE,
    size = 3,
    color = "black",
    hjust = -0.5,
    vjust = -0.8,
    fontface = "italic"
  )

protein.cm.anova


#### cell/cm ####
# normality, homoscedasticity
shapiro.test(physio$cell.cm) # not normal  
leveneTest(cell.cm~Treatment*Coral,d=physio) # variance is ok

#transformation
shapiro.test(sqrt(physio$cell.cm)) # normal 
leveneTest(sqrt(cell.cm)~Treatment*Coral,d=physio) # variance is ok

ggplot(physio, aes(x = sqrt(cell.cm))) +
  geom_density() +
  mytheme

# lmer
# mixed model
model <- lmer(sqrt(cell.cm) ~ Treatment + (1 | genet_id), data = physio)

summary(model)
anova(model)
nobs(model)
# diagnostics
plot(model)
qqnorm(resid(model))
qqline(resid(model))

# posthoc Tukey comparisons
emm <- emmeans(model, ~ Treatment)

posthoc <- pairs(emm, adjust = "tukey")
# posthoc test
posthoc <- emmeans(model, pairwise ~ Treatment, adjust = "tukey")
p_values <- as.data.frame(posthoc$contrasts)
d <- p_values$p.value < 0.05
Names <- gsub(" ", "", p_values$contrast)
names(d) <- Names
# compact letter display
letters <- multcompLetters(d)
letters.df <- data.frame(letters$Letters)
colnames(letters.df)[1] <- "Letter"
letters.df$Treatment <- rownames(letters.df) 
placement <- physio %>% 
  group_by(Treatment) %>%
  summarise(quantile(cell.cm, na.rm = TRUE)[4])
colnames(placement)[2] <- "Placement.Value"
letters.df <- left_join(letters.df, placement) 

# SAVE ALL STATISTICS
physio_results[["Cell/cm"]] <- collect_lmm_stats(
  model,
  feature = "Symbiont cell density per surface area",
  transformation = "Square root",
  posthoc = posthoc
)
# boxplot with letters

cellcm.anova <- ggplot(physio, aes(y = (cell.cm), x = Treatment)) +
  geom_boxplot_pattern(
    aes(fill = Treatment, pattern = Treatment), outlier.size = 0.5, fatten = 0.5, alpha = 1,
    lwd = 0.4, pattern_fill = "gray", pattern_density = 0.08, pattern_spacing = 0.02) +
  scale_fill_manual(values = fill_colors) +
  scale_pattern_manual(values = fill_patterns) +
  labs(y= ~cells ~x10^5 ~cm^-2, title = "Symbiont cell count per surface area")+
  mytheme +
  guides(fill = FALSE, pattern = FALSE) +
  # scale_x_discrete(labels = c("10", "10→10", "10→40", "40", "40→40", "40→10")) +
  geom_text(data = letters.df, aes(x = Treatment, y = Placement.Value, label = Letter),
            size = 3, color = "black", hjust = -0.5, vjust = -0.8, fontface = "italic")

cellcm.anova


#### chl per cell ####

shapiro.test(physio$chl.cell) # data is not normal (p.value < 0.5)
leveneTest(chl.cell~Treatment,d=physio)  # heteroscedasticity of variance (p.value < 0.5)

# transforming the data (log, log10, sqrt, ^(1/3), exp,....)
shapiro.test(sqrt(physio$chl.cell)) # did not help

# checking if data follows gamma or inverse gaussian distribution
gamma_test(physio$chl.cell) # doesn't fit, p.value < 0.05
# inverse gaussian
ig_test(physio$chl.cell, method = "transf") # fit

# lmer

# GLMM with inverse gaussian family
# trying two factors
model <- glmer(
  chl.cell ~ Treatment + (1 | genet_id),
  data = physio,
  family = inverse.gaussian(link = "log")
)
#model1 <- glm(chl.cell ~ Treatment + Coral, data = physio, family = inverse.gaussian(link = "log"))
#AIC(model, model1) # model is better
##model2 <- glm(chl.cell ~ Treatment, data = physio, family = inverse.gaussian(link = "log"))
#AIC(model, model2) # model 2 is better
summary(model)
plot(model)
anova(model)
car::Anova(model, type = 3)
nobs(model)

# reduced/null model
model_reduced <- glmer(
  chl.cell ~ 1 + (1 | genet_id),
  data = physio,
  family = inverse.gaussian(link = "log")
)

# likelihood-ratio test
anova(model_reduced, model, test = "Chisq")


# posthoc test
posthoc <- emmeans(model, pairwise ~ Treatment, adjust = "tukey")
p_values <- as.data.frame(posthoc$contrasts)
d <- p_values$p.value < 0.05
Names <- gsub(" ", "", p_values$contrast)
names(d) <- Names
# compact letter display
letters <- multcompLetters(d)
letters.df <- data.frame(letters$Letters)
colnames(letters.df)[1] <- "Letter"
letters.df$Treatment <- rownames(letters.df) 
placement <- physio %>% 
  group_by(Treatment) %>%
  summarise(quantile(chl.cell, na.rm = TRUE)[4])
colnames(placement)[2] <- "Placement.Value"
letters.df <- left_join(letters.df, placement) 
letters.df[6, 3] <- 21 # changing this position because of the outlier

# SAVE STATISTICS
# manually

# boxplot with letters

chlcell = ggplot(physio, aes(y = chl.cell, x = Treatment)) +
  geom_boxplot_pattern(
    aes(fill = Treatment, pattern = Treatment), outlier.size = 0.5, fatten = 0.5, alpha = 1,
    lwd = 0.4, pattern_fill = "gray", pattern_density = 0.08, pattern_spacing = 0.02) +
  scale_y_continuous(limits = c(0,53))+ 
  scale_fill_manual(values = fill_colors) +
  scale_pattern_manual(values = fill_patterns) +
  labs(title = "Chlorophyll per algae cell", y= ~chlorophyll[a] ~x10^-7 ~cell^-1)+
  mytheme +
  guides(fill = FALSE, pattern = FALSE) +
  #scale_x_discrete(labels = c("10", "10→10", "10→40", "40", "40→40", "40→10")) +
  geom_text(data = letters.df, aes(x = Treatment, y = Placement.Value, label = Letter),
            size = 3, color = "black", hjust = -0.5, vjust = -0.7, fontface = "italic")

chlcell
##### photophysiology #####

fire.data <- read.csv("FIRe_tranplantation_exsitu_Nov2022_July2023.github_revision_with_ids.csv")
fire.data$Treatment = factor(fire.data$Treatment, levels = c("S", "SS", "SD", "D", "DD", "DS"))
fire.data$Coral <- as.factor(fire.data$Coral)
#fire.data$coral_id <- paste(fire.data$coral.number, fire.data$origin, fire.data$Coral, sep = "_")
fire.data$genet_id <- as.factor(fire.data$genet_id)
fire.data$split_colony_id <- as.factor(fire.data$split_colony_id)
fire.data <- na.omit(fire.data)
# reduce dataset 
fire <- fire.data %>%
  drop_na() %>%
  group_by(coral.number, Treatment, Coral, split_colony_id, genet_id) %>%
  summarise(
    `Fv.Fm` = mean(`Fv.Fm`, na.rm = TRUE),
    Sigma = mean(Sigma, na.rm = TRUE),
    `Pmax.e.s` = mean(`Pmax.e.s`, na.rm = TRUE),
    p = mean(p, na.rm = TRUE),
    .groups = "drop"  # optional: ungroups the result
  )
# 
# fire <- left_join(
#   fire,
#   physio %>%
#     dplyr::select(coral_id, colony_id) %>%
#     distinct(),
#   by = "coral_id"
# )
# 
# fire[65, 9] <- "5_D_MF"
# fire[72, 9] <- "5_S_MF"
# fire[73, 9] <- "1_S_CC"
# fire[89, 9] <-  "3_D_CC"
# fire[90, 9] <- "5_D_CC"
  
# checking the effect of location
vars <- fire %>% dplyr::select(Fv.Fm, Sigma, Pmax.e.s, p)
adonis_result <- adonis2(vars ~ Coral, data = fire, method = "euclidean", permutations = 999)
print(adonis_result)
# no effect on vars

### Functional absorption cross-section of PSII ###

# checking for normality and homoscedasticity
shapiro.test((fire$Sigma))  # data is normal
leveneTest(Sigma~Treatment, d=fire) # heteroscedasticity of variance (p.value < 0.5)


# lmer
model_sigma <- lme(
  Sigma ~ Treatment,
  random = ~1 | genet_id,
  weights = varIdent(form = ~1 | Treatment),
  data = fire,
  method = "REML"
)

summary(model_sigma)
anova(model_sigma)

# diagnostics
plot(model_sigma)
qqnorm(resid(model_sigma, type = "normalized"))
qqline(resid(model_sigma, type = "normalized"))

# Number of samples with non-missing Sigma values per treatment
table(fire$Treatment[!is.na(fire$Sigma)])

# Number of samples actually included in the model per treatment
table(nlme::getData(model_sigma)$Treatment[
  match(rownames(model_sigma$groups), rownames(nlme::getData(model_sigma)))
])

# Total number of samples in the model
nobs(model_sigma)

# Total number of random-effect levels (genet_id)
length(unique(model_sigma$groups$genet_id))

# posthoc Tukey comparisons


posthoc <- emmeans(model_sigma, pairwise ~ Treatment, adjust = "tukey")
p_values <- as.data.frame(posthoc$contrasts)
d <- p_values$p.value < 0.05
Names <- gsub(" ", "", p_values$contrast)
names(d) <- Names
# compact letter display
letters <- multcompLetters(d)
letters.df <- data.frame(letters$Letters)
colnames(letters.df)[1] <- "Letter"
letters.df$Treatment <- rownames(letters.df) 
placement <- fire %>% 
  group_by(Treatment) %>%
  summarise(quantile(Sigma, na.rm = TRUE)[4])
colnames(placement)[2] <- "Placement.Value"
letters.df <- left_join(letters.df, placement) 


sigma = ggplot(fire, aes(y = Sigma, x = Treatment)) +
  geom_boxplot_pattern(
    aes(fill = Treatment, pattern = Treatment), outlier.size = 0.5, fatten = 0.5, alpha = 1,
    lwd = 0.4, pattern_fill = "gray", pattern_density = 0.08, pattern_spacing = 0.02) +
  scale_fill_manual(values = fill_colors) +
  scale_pattern_manual(values = fill_patterns) +
  labs(title="Functional absorption cross-section of PSII", y= "σPSII’(A2)") +
  mytheme +
  guides(fill = FALSE, pattern = FALSE) +
  #scale_x_discrete(labels = c("10", "10→10", "10→40", "40", "40→40", "40→10")) +
  geom_text(data = letters.df, aes(x = Treatment, y = Placement.Value, label = Letter),
            size = 3, color = "black", hjust = -0.5, vjust = -0.8, fontface = "italic")

sigma

#### Quantum yield of photochemistry in PSII ####

# checking for normality and homoscedasticity

shapiro.test((fire$Fv.Fm))  # data is not normal (p.value < 0.05)
leveneTest(Fv.Fm~Treatment, d=fire) # heteroscedasticity of variance (p.value < 0.05)

# lmer
model_fvfm <- lme(
  Fv.Fm ~ Treatment,
  random = ~1 | genet_id,
  weights = varIdent(form = ~1 | Treatment),
  data = fire,
  method = "REML"
)

qqnorm(resid(model_fvfm, type = "normalized"))
qqline(resid(model_fvfm, type = "normalized"))

hist(resid(model_fvfm, type = "normalized"))
plot(model_fvfm)
# posthoc Tukey comparisons
anova(model_fvfm)

posthoc <- emmeans(model_fvfm, pairwise ~ Treatment, adjust = "tukey")
p_values <- as.data.frame(posthoc$contrasts)
d <- p_values$p.value < 0.05
Names <- gsub(" ", "", p_values$contrast)
names(d) <- Names
# compact letter display
letters <- multcompLetters(d)
letters.df <- data.frame(letters$Letters)
colnames(letters.df)[1] <- "Letter"
letters.df$Treatment <- rownames(letters.df) 
placement <- fire %>% 
  group_by(Treatment) %>%
  summarise(quantile(Fv.Fm, na.rm = TRUE)[4])
colnames(placement)[2] <- "Placement.Value"
letters.df <- left_join(letters.df, placement) 


# boxplot with letters
# groups with the same letter are the same
# groups that are significantly different get different letters

FvFm = ggplot(fire, aes(y = Fv.Fm, x = Treatment)) +
  geom_boxplot_pattern(
    aes(fill = Treatment, pattern = Treatment), outlier.size = 0.5, fatten = 0.5, alpha = 1,
    lwd = 0.4, pattern_fill = "gray", pattern_density = 0.08, pattern_spacing = 0.02) +
  scale_fill_manual(values = fill_colors) +
  scale_pattern_manual(values = fill_patterns) +
  labs(title="Algal quantum yield of photochemistry in PSII", y="Fv’/Fm’") +
  mytheme +
  guides(fill = FALSE, pattern = FALSE) +
  #scale_x_discrete(labels = c("10", "10→10", "10→40", "40", "40→40", "40→10")) +
  geom_text(data = letters.df, aes(x = Treatment, y = Placement.Value, label = Letter),
            size = 3, color = "black", hjust = -0.5, vjust = -0.8, fontface = "italic")

FvFm

#### Maximum photosynthetic rate ####
# checking for normality and homoscedasticity
shapiro.test((fire$Pmax.e.s))  # data is not normal (p.value < 0.05)
leveneTest(Pmax.e.s~Treatment, d=fire) # heteroscedasticity of variance (p.value < 0.05)

#lmer


descdist(fire$Pmax.e.s, boot = 1000)

fire %>%
  arrange(desc(Pmax.e.s)) %>%
  dplyr::select(coral.number, genet_id, Treatment, Pmax.e.s) %>%
  head(10)

model_pmax <- lme(
  log(Pmax.e.s) ~ Treatment,
  random = ~1 | genet_id,
  weights = varIdent(form = ~1 | Treatment),
  data = fire,
  method = "REML"
)
qqnorm(resid(model_pmax, type = "normalized"))
qqline(resid(model_pmax, type = "normalized"))

plot(model_pmax)

anova(model_pmax)

posthoc <- emmeans(model_pmax, pairwise ~ Treatment, adjust = "tukey")
p_values <- as.data.frame(posthoc$contrasts)
d <- p_values$p.value < 0.05
Names <- gsub(" ", "", p_values$contrast)
names(d) <- Names
# compact letter display
letters <- multcompLetters(d)
letters.df <- data.frame(letters$Letters)
colnames(letters.df)[1] <- "Letter"
letters.df$Treatment <- rownames(letters.df) 
placement <- fire %>% 
  group_by(Treatment) %>%
  summarise(quantile(Pmax.e.s, na.rm = TRUE)[4])
colnames(placement)[2] <- "Placement.Value"
letters.df <- left_join(letters.df, placement) 
letters.df[6,3] <- 85

Pmax = ggplot(fire, aes(y = Pmax.e.s, x = Treatment)) +
  geom_boxplot_pattern(
    aes(fill = Treatment, pattern = Treatment), outlier.size = 0.5, fatten = 0.5, alpha = 1,
    lwd = 0.4, pattern_fill = "gray", pattern_density = 0.08, pattern_spacing = 0.02) +
  scale_fill_manual(values = fill_colors) +
  scale_pattern_manual(values = fill_patterns) +
  ylim(60, 130) +
  labs(title="Maximum photosynthetic rate", y="Pmax (electron s-1 PSII-1)") +
  mytheme +
  guides(fill = FALSE, pattern = FALSE) +
  #scale_x_discrete(labels = c("10", "10→10", "10→40", "40", "40→40", "40→10")) +
  geom_text(data = letters.df, aes(x = Treatment, y = Placement.Value, label = Letter),
            size = 3, color = "black", hjust = -0.5, vjust = -0.8, fontface = "italic")

Pmax
#### connectivity parameter ####
# checking for normality and homoscedasticity
shapiro.test((fire$p))  # data is normal (p.value > 0.05)
leveneTest(p~Treatment, d=fire) # heteroscedasticity


# lmer
model_fvfm <- lme(
  p ~ Treatment,
  random = ~1 | genet_id,
  weights = varIdent(form = ~1 | Treatment),
  data = fire,
  method = "REML"
)

anova(model_fvfm)
qqnorm(resid(model_fvfm, type = "normalized"))
qqline(resid(model_fvfm, type = "normalized"))

hist(resid(model_fvfm, type = "normalized"))
plot(model_fvfm)
# posthoc Tukey comparisons

posthoc <- emmeans(model_fvfm, pairwise ~ Treatment, adjust = "tukey")
p_values <- as.data.frame(posthoc$contrasts)
d <- p_values$p.value < 0.05
Names <- gsub(" ", "", p_values$contrast)
names(d) <- Names
# compact letter display
letters <- multcompLetters(d)
letters.df <- data.frame(letters$Letters)
colnames(letters.df)[1] <- "Letter"
letters.df$Treatment <- rownames(letters.df) 
placement <- fire %>% 
  group_by(Treatment) %>%
  summarise(quantile(p, na.rm = TRUE)[4])
colnames(placement)[2] <- "Placement.Value"
letters.df <- left_join(letters.df, placement) 



p = ggplot(fire, aes(y = p, x = Treatment)) +
  geom_boxplot_pattern(
    aes(fill = Treatment, pattern = Treatment), outlier.size = 0.5, fatten = 0.5, alpha = 1,
    lwd = 0.4, pattern_fill = "gray", pattern_density = 0.08, pattern_spacing = 0.02) +
  scale_fill_manual(values = fill_colors) +
  scale_pattern_manual(values = fill_patterns) +
  labs(title="Connectivity parameter", y= "p") +
  mytheme +
  guides(fill = FALSE, pattern = FALSE) +
  #scale_x_discrete(labels = c("10", "10→10", "10→40", "40", "40→40", "40→10")) +
  geom_text(data = letters.df, aes(x = Treatment, y = Placement.Value, label = Letter),
            size = 3, color = "black", hjust = -0.5, vjust = -0.8, fontface = "italic")

p


#### corallite density ####

corallite <- read.csv("Polyp_size_with_ids.csv", stringsAsFactors = FALSE)

str(corallite)

# Set treatment order
corallite$Treatment <- factor(
  corallite$Treatment,
  levels = c("SS", "SD", "DD", "DS")
)

# Make IDs factors
corallite$Coral.number <- factor(corallite$Coral.number)
corallite$genet_id <- factor(corallite$genet_id)

# Remove missing density measurements
corallite_dens <- corallite %>%
  filter(!is.na(Polyp.density.4_95.2mm)) %>%
  droplevels()


# Poisson GLMM
m_pois <- glmer(
  Polyp.density.4_95.2mm ~ Treatment + (1 | genet_id),
  data = corallite_dens,
  family = poisson(link = "log")
)

summary(m_pois)
nobs(m_pois)

# Number of samples included in the model per treatment
table(model.frame(m_pois)$Treatment)

# Total number of samples
nobs(m_pois)

# Total number of random-effect levels (genet_id)
lme4::ngrps(m_pois)

# Number of random-effect levels per treatment
model.frame(m_pois) %>%
  group_by(Treatment) %>%
  summarise(n = n(), n_genets = n_distinct(genet_id))

# Random-effect variance
VarCorr(m_pois)
# Overall treatment effect
drop1(m_pois, test = "Chisq")

# Random-effect variance
VarCorr(m_pois)
isSingular(m_pois)


# Diagnostics
dispersion <- sum(
  residuals(m_pois, type = "pearson")^2
) / df.residual(m_pois)

dispersion

# Post hoc Tukey comparisons
emm_pois <- emmeans(
  m_pois, ~ Treatment, type = "response"
)

emm_pois

posthoc <- pairs(emm_pois, adjust = "tukey")

posthoc

# SAVE ALL STATISTICS
# manually

# Boxplot
corallite_density <- ggplot(
  corallite_dens,
  aes(y = Polyp.density.4_95.2mm, x = Treatment)
) +
  geom_boxplot_pattern(
    aes(fill = Treatment, pattern = Treatment),
    outlier.size = 0.5, fatten = 0.5, alpha = 1,
    lwd = 0.4, pattern_fill = "gray",
    pattern_density = 0.08, pattern_spacing = 0.02
  ) +
  scale_fill_manual(values = fill_colors) +
  scale_pattern_manual(values = fill_patterns) +
  labs(y = "Number of polyps per 5 mm²") +
  mytheme +
  guides(fill = "none", pattern = "none")

corallite_density

#### corallite diameter ####


corallite <- read.csv(
  "Polyp_size_260526_with_ids.csv",
  stringsAsFactors = FALSE
)

str(corallite)

# Set treatment order
corallite$Treatment <- factor(
  corallite$Treatment,
  levels = c("SS", "SD", "DD", "DS")
)

# Make IDs factors
corallite$Coral.number <- factor(corallite$Coral.number)
corallite$genet_id <- factor(corallite$genet_id)


# Checking normality and homoscedasticity
hist(corallite$Corallite.Diameter.mm)

shapiro.test(corallite$Corallite.Diameter.mm)

leveneTest(
  Corallite.Diameter.mm ~ Treatment,
  data = corallite
)


# Checking log transformation
shapiro.test(log(corallite$Corallite.Diameter.mm))

leveneTest(
  log(Corallite.Diameter.mm) ~ Treatment,
  data = corallite
)


# Linear mixed-effects model
model_corallite_log <- lmerTest::lmer(
  log(Corallite.Diameter.mm) ~ Treatment +
    (1 | genet_id) +
    (1 | Coral.number),
  data = corallite,
  REML = TRUE
)


# Model statistics
summary(model_corallite_log)
anova(model_corallite_log)
nobs(model_corallite_log)

# Random-effect variance
VarCorr(model_corallite_log)

# Check singularity
isSingular(model_corallite_log)


# Diagnostics
shapiro.test(resid(model_corallite_log))

qqnorm(resid(model_corallite_log))
qqline(resid(model_corallite_log))

plot(model_corallite_log)


# Post hoc Tukey comparisons
emm <- emmeans(model_corallite_log, ~ Treatment)

posthoc <- emmeans(
  model_corallite_log,
  pairwise ~ Treatment,
  adjust = "tukey"
)

posthoc




# Boxplot
corallite_plot <- ggplot(
  corallite,
  aes(y = Corallite.Diameter.mm, x = Treatment)
) +
  geom_boxplot_pattern(
    aes(fill = Treatment, pattern = Treatment),
    outlier.size = 0.5, fatten = 0.5, alpha = 1,
    lwd = 0.4, pattern_fill = "gray",
    pattern_density = 0.08, pattern_spacing = 0.02
  ) +
  scale_fill_manual(values = fill_colors) +
  scale_pattern_manual(values = fill_patterns) +
  labs(y = "mm") +
  mytheme +
  guides(fill = "none", pattern = "none")

corallite_plot


# ggsave("5/corallite_diameter.jpg", corallite_plot_mean,  width = 6, height = 6)
# ggsave("5/corallite_diameter.pdf", corallite_plot_mean,  width = 6, height = 6)
# ggsave("5/corallite_diameter3.jpg", corallite_plot,  width = 6, height = 6)
# ggsave("5/corallite_diameter3.pdf", corallite_plot,  width = 6, height = 6)
# 


corallite_combined <-  (corallite_plot + corallite_density) +
  plot_annotation(tag_levels = 'A')& 
  theme(plot.tag = element_text(face = "bold")) 

corallite_combined <-
  corallite_combined&
  theme(plot.title = element_blank(), axis.title = element_text(size = 8),
        axis.text = element_text(size = 6),
        legend.title = element_text(size = 8),
        legend.text = element_text(size = 7),
        text = element_text(size = 7))



# ggsave("corallite_all.jpg", corallite_combined,  width = 8, height = 4)
# ggsave("corallite_all.pdf", corallite_combined,  width = 8, height = 4)
# 

ggsave(
  "combined_figS5.pdf",
  plot = corallite_combined,
  width = 18.4,
  height = 9,
  units = "cm",
  device = "pdf",
  useDingbats = FALSE
)
ggsave(
  "combined_figS5.jpg",
  plot = corallite_combined,
  width = 18.4,
  height = 9,
  units = "cm",
  device = "jpg"
)

# combine with thickness and porosity
# Load microCT plots
microct_dir <- "~/haifa/cayman/P.astreoides_physiology/microCT/Ranalysis/output"

p_thickness <- readRDS(file.path(microct_dir, "p_thickness.rds"))
p_porosity <- readRDS(file.path(microct_dir, "p_porosity.rds"))

# Common theme for all four panels
skeletal_theme <- theme(
  plot.tag = element_text(face = "bold", size = 9),
  plot.title = element_blank(),
  axis.title.x = element_blank(),
  axis.title.y = element_text(size = 8, colour = "black"),
  axis.text.x = element_text(size = 6, colour = "black"),
  axis.text.y = element_text(size = 6, colour = "black"),
  legend.title = element_text(size = 8),
  legend.text = element_text(size = 7),
  legend.position = "none",
  text = element_text(size = 7),
  panel.grid.major = element_line(colour = "grey90"),
  panel.grid.minor = element_line(colour = "grey95"),
  panel.border = element_rect(colour = "grey40", linewidth = 0.5),
  plot.margin = margin(5, 5, 5, 5)
)

# Combine plots
combined_skeletal <- (
  (corallite_plot | corallite_density) /
    (p_thickness | p_porosity)
) +
  plot_annotation(tag_levels = "A") &
  skeletal_theme

combined_skeletal

# Save PDF
ggsave(
  "combined_figS5_skeletal.pdf",
  plot = combined_skeletal,
  width = 18.4,
  height = 18,
  units = "cm",
  device = "pdf",
  useDingbats = FALSE
)

# Save JPG
ggsave(
  "combined_figS5_skeletal.jpg",
  plot = combined_skeletal,
  width = 18.4,
  height = 18,
  units = "cm",
  dpi = 600,
  bg = "white"
)
#### growth ####

growth <- read.csv('growth_revision_with_ids.csv', stringsAsFactors = F)
str(growth)
growth$condition = factor(growth$condition, levels = c("SS", "SD", "DD", "DS"))
#growth$Coral <- as.factor(growth$Coral)
growth$split_colony_id <- as.factor(growth$split_colony_id)
growth$genet_id <- as.factor(growth$genet_id)

shapiro.test(sqrt(growth$size)) # data is normal (p.value > 0.05)
leveneTest(sqrt(size)~condition,d=growth)  # no heteroscedasticity of variance (p.value > 0.05)

# lmer
# mixed model
model <- lmer(sqrt(size) ~ condition + (1 | genet_id), data = growth)

summary(model)
anova(model)
nobs(model)
# diagnostics
plot(model)
qqnorm(resid(model))
qqline(resid(model))

# posthoc Tukey comparisons
emm <- emmeans(model, ~ condition)

posthoc <- pairs(emm, adjust = "tukey")
# posthoc test
posthoc <- emmeans(model, pairwise ~ condition, adjust = "tukey")
p_values <- as.data.frame(posthoc$contrasts)
d <- p_values$p.value < 0.05
Names <- gsub(" ", "", p_values$contrast)
names(d) <- Names
# compact letter display
letters <- multcompLetters(d)
letters.df <- data.frame(letters$Letters)
colnames(letters.df)[1] <- "Letter"
letters.df$condition <- rownames(letters.df) 
placement <- growth %>% 
  group_by(condition) %>%
  summarise(quantile(size, na.rm = TRUE)[4])
colnames(placement)[2] <- "Placement.Value"
letters.df <- left_join(letters.df, placement) 


# boxplot with letters
# groups with the same letter are not significantly different
# groups that are significantly different get different letters

growthplot <- ggplot(growth, aes(y = (size), x = condition)) +
  geom_boxplot_pattern(
    aes(fill = condition, pattern = condition), outlier.size = 0.5, fatten = 0.5, alpha = 1,
    lwd = 0.4, pattern_fill = "gray", pattern_density = 0.08, pattern_spacing = 0.02) +
  scale_fill_manual(values = fill_colors) +
  scale_pattern_manual(values = fill_patterns) +
  #labs(y= "mm", title = "Skeletal extension rate")+
  labs(y= "mm")+
  mytheme +
  guides(fill = FALSE, pattern = FALSE) +
  # scale_x_discrete(labels = c("10→10", "10→40", "40→40", "40→10" ))+
  geom_text(data = letters.df, aes(x = condition, y = Placement.Value, label = Letter),
            size = 3, color = "black", hjust = -0.5, vjust = -0.8, fontface = "italic")

growthplot


#ggsave("5/growth.jpg", growthplot,  width = 6, height = 6)
#ggsave("5/growth.pdf", growthplot,  width = 6, height = 6)

# growth in cm/year
#### Skeletal extension rate (cm/year) ####

growth <- read.csv(
  "growth_revision_with_ids.csv",
  stringsAsFactors = FALSE
)

str(growth)

# Set treatment order
growth$condition <- factor(
  growth$condition,
  levels = c("SS", "SD", "DD", "DS")
)

growth$split_colony_id <- factor(growth$split_colony_id)
growth$genet_id <- factor(growth$genet_id)


# Convert growth from mm to cm/year
year_fraction <- 230 / 365

growth$growth_cm_yr <- (growth$size / 10) / year_fraction


# Checking normality and homoscedasticity
shapiro.test(growth$growth_cm_yr)

leveneTest(growth_cm_yr ~ condition, data = growth)


# Square-root transformation
shapiro.test(sqrt(growth$growth_cm_yr))

leveneTest(sqrt(growth_cm_yr) ~ condition, data = growth)


# Linear mixed-effects model
model <- lmerTest::lmer(
  sqrt(growth_cm_yr) ~ condition + (1 | genet_id),
  data = growth,
  REML = TRUE
)


# Model statistics
summary(model)
anova(model)
nobs(model)

VarCorr(model)
isSingular(model)


# Diagnostics
plot(model)

qqnorm(resid(model))
qqline(resid(model))

shapiro.test(resid(model))

table(model.frame(model)$condition)


# Post hoc Tukey comparisons
emm <- emmeans(model, ~ condition)

posthoc <- emmeans(
  model,
  pairwise ~ condition,
  adjust = "tukey"
)

posthoc

p_values <- as.data.frame(posthoc$contrasts)

d <- p_values$p.value < 0.05
Names <- gsub(" ", "", p_values$contrast)
names(d) <- Names


# Compact letter display
letters <- multcompLetters(d)

letters.df <- data.frame(letters$Letters)
colnames(letters.df)[1] <- "Letter"

letters.df$condition <- rownames(letters.df)

placement <- growth %>%
  group_by(condition) %>%
  summarise(
    Placement.Value = quantile(
      growth_cm_yr, 0.75, na.rm = TRUE
    ),
    .groups = "drop"
  )

letters.df <- left_join(
  letters.df, placement, by = "condition"
)


# Boxplot with letters
growthplot <- ggplot(
  growth, aes(y = growth_cm_yr, x = condition)
) +
  geom_boxplot_pattern(
    aes(fill = condition, pattern = condition),
    outlier.size = 0.5,
    fatten = 0.5,
    alpha = 1,
    lwd = 0.4,
    pattern_fill = "gray",
    pattern_density = 0.08,
    pattern_spacing = 0.02
  ) +
  scale_fill_manual(values = fill_colors) +
  scale_pattern_manual(values = fill_patterns) +
  labs(y = expression(cm~yr^{-1})) +
  mytheme +
  guides(fill = "none", pattern = "none") +
  # scale_x_discrete(labels = c("10→10", "10→40",
  #                            "40→40", "40→10")) +
  geom_text(
    data = letters.df,
    aes(x = condition, y = Placement.Value, label = Letter),
    inherit.aes = FALSE,
    size = 3,
    color = "black",
    hjust = -0.5,
    vjust = -0.8,
    fontface = "italic"
  )

growthplot

ggsave("growth_cm_yr.jpg", growthplot,
        width = 4, height = 4)
ggsave("growth_cm_yr.pdf", growthplot,
       width = 4, height = 4)

# average and sd

summary_growth <- growth %>%
  group_by(condition) %>%
  summarise(
    n = n(),
    mean_growth = mean(growth_cm_yr, na.rm = TRUE),
    se_growth = sd(growth_cm_yr, na.rm = TRUE) / sqrt(n)
  )

summary_growth

growth_summary <- growth %>%
  group_by(condition) %>%
  summarise(
    n = sum(!is.na(growth_cm_yr)),
    Mean = mean(growth_cm_yr, na.rm = TRUE),
    SD = sd(growth_cm_yr, na.rm = TRUE),
    SE = SD / sqrt(n),
    Median = median(growth_cm_yr, na.rm = TRUE),
    Q1 = quantile(growth_cm_yr, 0.25, na.rm = TRUE),
    Q3 = quantile(growth_cm_yr, 0.75, na.rm = TRUE),
    .groups = "drop"
  )

growth_summary

write.csv(
  growth_summary,
  "Growth_descriptive_statistics.csv",
  row.names = FALSE
)


# band in mm, combine
model <- lmer(sqrt(band) ~ condition + (1 | genet_id), data = growth)

summary(model)
anova(model)
nobs(model)
# diagnostics
plot(model)
qqnorm(resid(model))
qqline(resid(model))

# posthoc Tukey comparisons
emm <- emmeans(model, ~ condition)

posthoc <- pairs(emm, adjust = "tukey")
# posthoc test
posthoc <- emmeans(model, pairwise ~ condition, adjust = "tukey")
p_values <- as.data.frame(posthoc$contrasts)
d <- p_values$p.value < 0.05
Names <- gsub(" ", "", p_values$contrast)
names(d) <- Names
# compact letter display
letters <- multcompLetters(d)
letters.df <- data.frame(letters$Letters)
colnames(letters.df)[1] <- "Letter"
letters.df$condition <- rownames(letters.df) 
placement <- growth %>% 
  group_by(condition) %>%
  summarise(quantile(size, na.rm = TRUE)[4])
colnames(placement)[2] <- "Placement.Value"
letters.df <- left_join(letters.df, placement) 
model <- lm(data = growth, sqrt(band) ~ condition)
# checking summary and plots
summary(model)

#plot(model) # Q-Q plots - checking for heteroscedasticity of residuals - look very good
# data is ok for anova
anova(model)

# posthoc test - pairwise comparisons (Tukey test)
posthoc <- TukeyHSD(aov(model))
posthoc$condition # the table of pairwise comparisons
# assigning letters to groups ("compact letter display")
letters <- multcompLetters4(aov(model), posthoc) 
# creating df of letters and their positions to add them to the plot
letters.df <- data.frame(letters$condition$Letters)
colnames(letters.df)[1] <- "Letter" 
letters.df$condition <- rownames(letters.df) 
placement <- growth %>% 
  group_by(condition) %>%
  summarise(quantile(band)[4])
colnames(placement)[2] <- "Placement.Value"
letters.df <- left_join(letters.df, placement)

# boxplot with letters
# groups with the same letter are not significantly different
# groups that are significantly different get different letters

growthplot <- ggplot(growth, aes(y = (band), x = condition)) +
  geom_boxplot_pattern(
    aes(fill = condition, pattern = condition), outlier.size = 0.5, fatten = 0.5, alpha = 1,
    lwd = 0.4, pattern_fill = "gray", pattern_density = 0.08, pattern_spacing = 0.02) +
  scale_fill_manual(values = fill_colors) +
  scale_pattern_manual(values = fill_patterns) +
  #labs(y= "mm", title = "Skeletal extension rate")+
  labs(y= "mm")+
  mytheme +
  guides(fill = FALSE, pattern = FALSE) +
  # scale_x_discrete(labels = c("10→10", "10→40", "40→40", "40→10" ))+
  geom_text(data = letters.df, aes(x = condition, y = Placement.Value, label = Letter),
            size = 3, color = "black", hjust = -0.5, vjust = -0.8, fontface = "italic")

growthplot

# band avg
summary_growth <- growth %>%
  summarise(
    n = n(),
    mean_growth = mean(band, na.rm = TRUE),
    se_growth = sd(band, na.rm = TRUE) / sqrt(n)
  )

summary_growth


#### combining plots ####


combined_phys <- (
  (protein.anova | protein.cm.anova) /
    (cellcm.anova | chlcell) /
    (FvFm | Pmax) /
    (sigma | p)
) +
  plot_annotation(tag_levels = "A") &
  theme(
    plot.tag = element_text(face = "bold", size = 9),
    plot.title = element_blank(),
    axis.title = element_text(size = 8),
    axis.text = element_text(size = 6),
    legend.title = element_text(size = 8),
    legend.text = element_text(size = 7),
    text = element_text(size = 7)
  )

combined_phys

ggsave(
  "combined_figS6.pdf",
  plot = combined_phys,
  width = 18.4,
  height = 21,
  units = "cm",
  device = "pdf",
  useDingbats = FALSE
)

ggsave(
  "combined_figS6.jpg",
  plot = combined_phys,
  width = 18.4,
  height = 21,
  units = "cm",
  device = "jpg",
  dpi = 600
)


combined_phys <- (
  protein.anova | cellcm.anova | chlcell) / (FvFm | Pmax )/( sigma | p)  +
  plot_annotation(tag_levels = "A")& 
  theme(plot.tag = element_text(face = "bold", size = 9)) 

combined_phys <- 
  combined_phys &
  theme(plot.title = element_blank(), axis.title = element_text(size = 8),
        axis.text = element_text(size = 6),
        legend.title = element_text(size = 8),
        legend.text = element_text(size = 7),
        text = element_text(size = 7))

combined_phys


ggsave(
  "/home/gospozha/haifa/cayman/manuscript/revision/figs/combined_figS6.pdf",
  plot = combined_phys,
  width = 18.4,
  height = 19.9,
  units = "cm",
  device = "pdf",
  useDingbats = FALSE
)
ggsave(
  "/home/gospozha/haifa/cayman/manuscript/revision/figs/combined_figS6.jpg",
  plot = combined_phys,
  width = 18.4,
  height = 19.9,
  units = "cm",
  device = "jpg"
)
# display it
# ggsave("~/haifa/cayman/P.astreoides_physiology/github3/5/combined3_notitles_revision.jpg", combined_phys, width = 9, height =11)
# ggsave("~/haifa/cayman/P.astreoides_physiology/github3/5/combined3_notitles_revision.pdf", combined_phys, width = 9, height =11)


#### extract statistics ####

statistics_full <- bind_rows(
  lapply(physio_results, function(x) x$statistics)
)

View(statistics_full)

write.csv(
  statistics_full,
  "Physiology_statistics_LMM.csv",
  row.names = FALSE
)
#### normalizing data before pca ####
joined_df <- full_join(physio, fire, by = c("coral.number", "Treatment", "Coral"))

joined_df  %>%
  drop_na() %>%
  dplyr::select(Protein.conc.ug.ml, cell.cm, chl.cell, Fv.Fm, Sigma, Pmax.e.s, p)  %>%
  pivot_longer(
    cols = everything(),
    names_to = "variable",
    values_to = "value"
  ) -> dat_long

ggplot(dat_long, aes(x = value)) +
  geom_histogram(bins = 30, color = "grey30", fill = "grey80") +
  facet_wrap(~ variable, scales = "free", ncol = 3) +
  theme_minimal() +
  theme(
    strip.text = element_text(size = 10),
    axis.title = element_blank()
  )


# transformation 
joined_df_tr <- joined_df %>%
  drop_na() %>%
  dplyr::select(Protein.conc.ug.ml, cell.cm, chl.cell, Fv.Fm, Sigma, Pmax.e.s, p)  %>%
  mutate(
    cell.cm = sqrt(cell.cm),
    Protein.conc.ug.ml = sqrt(Protein.conc.ug.ml),
    Pmax.e.s = log10(Pmax.e.s),
    chl.cell = log10(chl.cell)
  )

joined_df_tr %>%
  pivot_longer(
    cols = everything(),
    names_to = "variable",
    values_to = "value"
  ) -> dat_long_tr

ggplot(dat_long_tr, aes(x = value)) +
  geom_histogram(bins = 30, color = "grey30", fill = "grey80") +
  facet_wrap(~ variable, scales = "free", ncol = 3) +
  theme_minimal() +
  theme(
    strip.text = element_text(size = 10),
    axis.title = element_blank()
  )


#### PCA of July and November ####
# preparing data
joined_df <- full_join(physio, fire, by = c("coral.number", "Treatment", "Coral"))

joined_df  %>%
  drop_na() %>%
  dplyr::select(Treatment, Protein.conc.ug.ml, cell.cm, chl.cell, Fv.Fm, Sigma, Pmax.e.s, p) %>%
  mutate(
    cell.cm = sqrt(cell.cm),
    Protein.conc.ug.ml = sqrt(Protein.conc.ug.ml),
    Pmax.e.s = log10(Pmax.e.s),
    chl.cell = log10(chl.cell)
  ) -> pca.physio
str(pca.physio)

# Keep only numeric variables for PCA
param_data <- pca.physio[, -which(colnames(pca.physio) %in% c("Treatment"))]
# pca
pca_result <- rda(param_data, scale = TRUE)   # RDA with no constraints = PCA

# Percent variance explained
eig_vals <- eigenvals(pca_result)
var_explained <- round(100 * eig_vals / sum(eig_vals), 1)

#  Extract sample scores 
pca_scores <- as.data.frame(scores(pca_result, display = "sites", choices = 1:3))
pca_scores$Treatment <- pca.physio$Treatment

# Extract PCA loadings (physiological variables) 
loadings_physio <- as.data.frame(scores(pca_result, display = "species", choices = 1:3))
loadings_physio$Parameter <- rownames(loadings_physio)

# Fit environmental vectors (temperature & PAR only) 
temp_par <- read.csv("../loggers/temp.par.nmds.all.csv", stringsAsFactors = F)

physio.partemp <- left_join(joined_df, temp_par, by = c("coral.number", "Treatment", "Coral"))
physio.partemp %>%
  drop_na() %>%
  dplyr::select(Treatment, Coral, temperature, PAR) -> pca.partemp

env_fit_par <- envfit(pca_result, pca.partemp[, c("temperature", "PAR")], perm = 999, choices = 1:3)
vectors_par <- as.data.frame(scores(env_fit_par, "vectors", choices = 1:3))
vectors_par$Parameter <- rownames(vectors_par)
vectors_par$R2 <- round(env_fit_par$vectors$r, 2)
vectors_par$pval <- round(env_fit_par$vectors$pvals, 3)

loadings_physio <- loadings_physio %>%
  mutate(
    Label = dplyr::recode(
      Parameter,
      Protein.conc.ug.ml = "Protein",
      cell.cm = "Cell/cm",
      chl.cell = "Chlorophyll/cell",
      Fv.Fm = "Fv/Fm",
      Sigma = "σPSII",
      Pmax.e.s = "Pmax",
      p = "p"
    )
  )

# --- Plot PCA ---
pca_scores$PC1 <- -pca_scores$PC1
loadings_physio$PC1 <- -loadings_physio$PC1
vectors_par$PC1 <- -vectors_par$PC1

pt_to_mm <- function(pt) pt / 2.845

treatment_colors <- c(
  "S" = "#b495ff",
  "SS" = "#e16cb2",
  "SD" = "#4d68a4",
  "D" = "#9aced3",
  "DD" = "#58b799",
  "DS" = "#f97642"
)

pcap <- ggplot(pca_scores, aes(x = PC1, y = PC2, color = Treatment)) +
  geom_point(size = 1) +
  #stat_ellipse(level = 0.95) +
  # Physiological loadings
  geom_segment(data = loadings_physio, aes(x = 0, y = 0, xend = PC1, yend = PC2),
               arrow = arrow(length = unit(0.1, "cm")), color = "black", 
               linewidth = 0.3) +
  geom_text(data = loadings_physio, aes(x = PC1, y = PC2, label = Label),
            vjust = -0.5, hjust = 0.5, size = pt_to_mm(7), color = "black") +
  # Environmental vectors (fitted)
  geom_segment(data = vectors_par, aes(x = 0, y = 0, xend = PC1, yend = PC2),
               arrow = arrow(length = unit(0.1, "cm")), color = "red", 
               linewidth = 0.3) +
  geom_text(data = vectors_par, aes(x = PC1, y = PC2, label = Parameter),
            vjust = -0.5, hjust = 0.5, size = pt_to_mm(7), color = "red") +
  scale_color_manual(
    values = treatment_colors,
    name = "Treatment"
  )+
  labs(
       x = paste0("PC1 (", var_explained[1], "%)"),
       y = paste0("PC2 (", var_explained[2], "%)")) +
  theme_minimal()

pcap
# ggsave("~/haifa/cayman/P.astreoides_physiology/github3/5/pca_nov2_revision.jpg", pcap, width = 8, height = 6)
# ggsave("~/haifa/cayman/P.astreoides_physiology/github3/5/pca_nov2_revision.jpg", pcap, width = 8, height = 6)

#### PCA of July ####
# prepare data
names(growth) <- c("growth", "coral.number", "Treatment", "Coral", "band", "rest", "origin", "sample_id", "colony_id")

physio.growth <- left_join(joined_df, growth,  by = c("coral.number", "Treatment", "Coral"))

# join everything into one table first
pca.full <- joined_df %>%
  left_join(growth, by = c("coral.number", "Treatment", "Coral")) %>%
  left_join(temp_par, by = c("coral.number", "Treatment", "Coral")) %>%
  dplyr::select(
    Treatment,
    Protein.conc.ug.ml,
    cell.cm,
    chl.cell,
    Fv.Fm,
    Sigma,
    Pmax.e.s,
    p,
    growth,
    temperature,
    PAR
  ) %>%
  drop_na()

# transformed physiological data for PCA
pca.physio <- pca.full %>%
  mutate(
    cell.cm = sqrt(cell.cm),
    Protein.conc.ug.ml = sqrt(Protein.conc.ug.ml),
    Pmax.e.s = log10(Pmax.e.s),
    chl.cell = log10(chl.cell)
  )
pca.physio <- pca.physio %>%
  mutate(Treatment = factor(Treatment, levels = c("SS", "SD", "DD", "DS")))
# PCA variables only
param_data <- pca.physio %>%
  dplyr::select(
    Protein.conc.ug.ml,
    cell.cm,
    chl.cell,
    Fv.Fm,
    Sigma,
    Pmax.e.s,
    p,
    growth
  )

# PCA
pca_result <- rda(param_data, scale = TRUE)

# percent variance explained
eig_vals <- eigenvals(pca_result)
var_explained <- round(100 * eig_vals / sum(eig_vals), 1)

# sample scores
pca_scores <- as.data.frame(scores(pca_result, display = "sites", choices = 1:3))
pca_scores$Treatment <- pca.physio$Treatment

# physiological loadings
loadings_physio <- as.data.frame(scores(pca_result, display = "species", choices = 1:3))
loadings_physio$Parameter <- rownames(loadings_physio)

loadings_physio <- loadings_physio %>%
  mutate(
    Label = dplyr::recode(
      Parameter,
      Protein.conc.ug.ml = "Protein",
      cell.cm = "Cell/cm",
      chl.cell = "Chlorophyll/cell",
      Fv.Fm = "Fv/Fm",
      Sigma = "σPSII",
      Pmax.e.s = "Pmax",
      p = "p",
      growth = "linear extension"
    )
  )

# environmental variables from the SAME rows
env_data <- pca.physio %>%
  dplyr::select(temperature, PAR)

env_fit_par <- envfit(
  pca_result,
  env_data,
  perm = 999,
  choices = 1:3
)

vectors_par <- as.data.frame(scores(env_fit_par, "vectors", choices = 1:3))
vectors_par$Parameter <- rownames(vectors_par)
vectors_par$R2 <- round(env_fit_par$vectors$r, 2)
vectors_par$pval <- round(env_fit_par$vectors$pvals, 3)
#  Plot PCA 

#flip
pca_scores$PC2 <- -pca_scores$PC2
loadings_physio$PC2 <- -loadings_physio$PC2
vectors_par$PC2 <- -vectors_par$PC2

pca_scores$PC1 <- -pca_scores$PC1
loadings_physio$PC1 <- -loadings_physio$PC1
vectors_par$PC1 <- -vectors_par$PC1

pcap_july <- ggplot(pca_scores, aes(x = PC1, y = PC2, color = Treatment)) +
  geom_point(size = 1) +
  #stat_ellipse(level = 0.95) +
  # Physiological loadings
  geom_segment(data = loadings_physio, aes(x = 0, y = 0, xend = PC1, yend = PC2),
               arrow = arrow(length = unit(0.1, "cm")), color = "black", 
               linewidth = 0.3) +
  geom_text(data = loadings_physio, aes(x = PC1, y = PC2, label = Label),
            vjust = -0.5, hjust = 0.5, size = pt_to_mm(7), color = "black") +
  # Environmental vectors (fitted)
  geom_segment(data = vectors_par, aes(x = 0, y = 0, xend = PC1, yend = PC2),
               arrow = arrow(length = unit(0.1, "cm")), color = "red", 
               linewidth = 0.3) +
  geom_text(data = vectors_par, aes(x = PC1, y = PC2, label = Parameter),
            vjust = -0.5, hjust = 0.5, size = pt_to_mm(7), color = "red") +
  scale_color_manual(
    values = treatment_colors,
    name = "Treatment"
  )+
  labs(
    x = paste0("PC1 (", var_explained[1], "%)"),
    y = paste0("PC2 (", var_explained[2], "%)")) +
  theme_minimal()

pcap_july
# ggsave("~/haifa/cayman/P.astreoides_physiology/github3/5/pca2_revision.jpg", pcap, width = 8, height = 6)
# ggsave("~/haifa/cayman/P.astreoides_physiology/github3/5/pca2_revision.pdf", pcap, width = 8, height = 6)
# 

#  vectors significance 
vectors_par

# pc significance
eig_vals <- eigenvals(pca_result)
var_expl <- 100 * eig_vals / sum(eig_vals)
scree_df <- data.frame(PC = paste0("PC", 1:length(var_expl)),
                       Variance = var_expl)

ggplot(scree_df, aes(x = PC, y = Variance)) +
  geom_col(fill = "steelblue") +
  geom_text(aes(label = round(Variance,1)), vjust=-0.5) +
  labs(title = "Scree plot of PCA", y = "Variance explained (%)") +
  theme_minimal()

#### loadings ####
# run for each pca result
# loadings
infl <- data.frame(
  Variable = rownames(loadings_physio),
  PC1 = loadings_physio[,1],
  PC2 = loadings_physio[,2]
)
infl[order(infl$PC1), ]

infl_plot <- infl %>%
  arrange(PC1) %>%
  mutate(Variable = factor(Variable, levels = Variable))

ggplot(infl_plot, aes(x = Variable, y = PC1)) +
  geom_col(fill = "grey30") +
  coord_flip() +
  theme_minimal() +
  labs(
    x = NULL,
    y = "Loading on PC1",
  #  title = "Physiological variable loadings on PC1"
  )


infl_long <- infl %>%
  pivot_longer(
    cols = c(PC1, PC2),
    names_to = "PC",
    values_to = "loading") %>%
  mutate(
        Label = dplyr::recode(
          Variable,
          Protein.conc.ug.ml = "Protein",
          cell.cm = "Cell/cm",
          chl.cell = "Chlorophyll/cell",
          Fv.Fm = "Fv/Fm",
          Sigma = "σPSII",
          Pmax.e.s = "Pmax",
          p = "p",
          growth = "linear extension"
        )
  )

infl %>%
  mutate(contrib = sqrt(PC1^2 + PC2^2)) %>%
  mutate(
    Label = dplyr::recode(
      Variable,
      Protein.conc.ug.ml = "Protein",
      cell.cm = "Cell/cm",
      chl.cell = "Chlorophyll/cell",
      Fv.Fm = "Fv/Fm",
      Sigma = "σPSII",
      Pmax.e.s = "Pmax",
      p = "p",
      growth = "linear extension"
    )
  )%>%
  arrange(contrib) %>%
  mutate(Label = factor(Label, levels = Label)) %>%
  pivot_longer(c(PC1, PC2), names_to = "PC", values_to = "loading") %>%
  ggplot(aes(x = loading, y = Label, color = PC)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_segment(aes(x = 0, xend = loading, yend = Label), linewidth = 0.4) +
  geom_point(size = 1.5) +
  scale_color_manual(values = c("PC1" = "darkorange3", "PC2" = "darkorchid3")) +
  theme_minimal() +
  scale_x_continuous(
    breaks = scales::pretty_breaks(n = 10)
  ) +
  labs(
    x = "PCA loadings",
    y = NULL,
    color = NULL,
   # title = "Correlation between traits and PC1-PC2"
  ) -> load

load

#### loadings July ####
# loadings (RUN after corresponding RCA)
infl <- data.frame(
  Variable = rownames(loadings_physio),
  PC1 = loadings_physio[,1],
  PC2 = loadings_physio[,2]
)
infl[order(infl$PC1), ]

infl_plot <- infl %>%
  arrange(PC1) %>%
  mutate(Variable = factor(Variable, levels = Variable))

ggplot(infl_plot, aes(x = Variable, y = PC1)) +
  geom_col(fill = "grey30") +
  coord_flip() +
  theme_minimal() +
  labs(
    x = NULL,
    y = "Loading on PC1",
    #  title = "Physiological variable loadings on PC1"
  )


infl_long <- infl %>%
  pivot_longer(
    cols = c(PC1, PC2),
    names_to = "PC",
    values_to = "loading") %>%
  mutate(
    Label = dplyr::recode(
      Variable,
      Protein.conc.ug.ml = "Protein",
      cell.cm = "Cell/cm",
      chl.cell = "Chlorophyll/cell",
      Fv.Fm = "Fv/Fm",
      Sigma = "σPSII",
      Pmax.e.s = "Pmax",
      p = "p",
      growth = "linear extension"
    )
  )

infl %>%
  mutate(contrib = sqrt(PC1^2 + PC2^2)) %>%
  mutate(
    Label = dplyr::recode(
      Variable,
      Protein.conc.ug.ml = "Protein",
      cell.cm = "Cell/cm",
      chl.cell = "Chlorophyll/cell",
      Fv.Fm = "Fv/Fm",
      Sigma = "σPSII",
      Pmax.e.s = "Pmax",
      p = "p",
      growth = "linear extension"
    )
  )%>%
  arrange(contrib) %>%
  mutate(Label = factor(Label, levels = Label)) %>%
  pivot_longer(c(PC1, PC2), names_to = "PC", values_to = "loading") %>%
  ggplot(aes(x = loading, y = Label, color = PC)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_segment(aes(x = 0, xend = loading, yend = Label), linewidth = 0.4) +
  geom_point(size = 1.5) +
  scale_color_manual(values = c("PC1" = "darkorange3", "PC2" = "darkorchid3")) +
  theme_minimal() +
  scale_x_continuous(
    breaks = scales::pretty_breaks(n = 5)
  ) +
  labs(
    x = "PCA loadings",
    y = NULL,
    color = NULL,
    # title = "Correlation between traits and PC1-PC2"
  ) -> load_july

load_july

#### pca combining plots ####
fig_theme_sup <- theme(
  axis.title = element_text(size = 8),
  axis.text = element_text(size = 6),
  legend.title = element_text(size = 8),
  legend.text = element_text(size = 7),
  text = element_text(size = 7)
)

pcap2 <- pcap + fig_theme_sup
pcap_july2 <- pcap_july + fig_theme_sup

combined <- pcap2 + pcap_july2
combined <- combined + 
  plot_annotation(tag_levels = "A")& 
  theme(plot.tag = element_text(face = "bold", size = 9)) 
combined

ggsave(
  "/home/gospozha/haifa/cayman/manuscript/revision/figs/combined_fig4.pdf",
  plot = combined,
  width = 18.4,
  height = 9,
  units = "cm",
  device = "pdf",
  useDingbats = FALSE
)
ggsave(
  "/home/gospozha/haifa/cayman/manuscript/revision/figs/combined_fig4.jpg",
  plot = combined,
  width = 18.4,
  height = 9,
  units = "cm",
  device = "jpg"
)
# # for PCAs
# ggsave("~/haifa/cayman/P.astreoides_physiology/github3/5/combined_pca.revision.jpg", 
#        combined, width = 12, height = 6)
# ggsave("~/haifa/cayman/P.astreoides_physiology/github3/5/combined_pca.revision.pdf", 
#        combined, width = 12, height = 6)
# 
# # for July
# ggsave("~/haifa/cayman/P.astreoides_physiology/github3/5/combined_pca.jul.lab.jpg", 
#        combined, width = 12, height = 6)
# ggsave("~/haifa/cayman/P.astreoides_physiology/github3/5/combined_pca.jul.lab.pdf", 
#        combined, width = 12, height = 6)


load2 <- load + fig_theme_sup
load_july2 <- load_july + fig_theme_sup
combined <- load2 + load_july2
combined <- combined + 
  plot_annotation(tag_levels = "A")& 
  theme(plot.tag = element_text(face = "bold")) 
combined

ggsave(
  "/home/gospozha/haifa/cayman/manuscript/revision/figs/combined_figS7.pdf",
  plot = combined,
  width = 18.4,
  height = 9,
  units = "cm",
  device = "pdf",
  useDingbats = FALSE
)
ggsave(
  "/home/gospozha/haifa/cayman/manuscript/revision/figs/combined_figS7.jpg",
  plot = combined,
  width = 18.4,
  height = 9,
  units = "cm",
  device = "jpg"
)
# # for PCAs
# ggsave("~/haifa/cayman/P.astreoides_physiology/github3/5/combined_load.revision.jpg", 
#        combined, width = 12, height = 6)
# ggsave("~/haifa/cayman/P.astreoides_physiology/github3/5/combined_load.revision.pdf", 
#        combined, width = 12, height = 6)
# 

#### permanova Nov and Jul ####
# run for each pca result
# nov and july
partemp <- left_join(joined_df, temp_par, by = c("coral.number", "Treatment", "Coral"))
#july
#partemp <- left_join(physio.growth, temp_par, by = c("coral.number", "Treatment", "Coral"))
partemp %>%
  drop_na() %>%
  dplyr::select(Treatment, temperature, PAR, Protein.conc.ug.ml, cell.cm, chl.cell, Fv.Fm, Sigma, Pmax.e.s, p) %>%
  #dplyr::select(Treatment, temperature, PAR, growth, Protein.conc.ug.ml, cell.cm, chl.cell, Fv.Fm, Sigma, Pmax.e.s, p) %>%
  mutate(
    cell.cm = sqrt(cell.cm),
    Protein.conc.ug.ml = sqrt(Protein.conc.ug.ml),
    Pmax.e.s = log10(Pmax.e.s),
    chl.cell = log10(chl.cell)
  )  -> perm.partemp
str(perm.partemp)

perm.sc <- perm.partemp[ , -c(1,2,3)] %>% scale()

permanova_treatment <- adonis2(
  perm.sc ~ Treatment,
  data = perm.partemp,
  method = "euc",
  perm=999
)
permanova_treatment

pairwise_res <- pairwise.adonis(
  x =perm.sc,
  factors = perm.partemp$Treatment,
  sim.method="euclidean",
  perm = 999
)

pairwise_res



# 
# # numeric matrix exactly as used for PCA
# physio_mat <- pca.physio %>%
#   dplyr::select(-Treatment) %>%
#   scale()
# 
# # Euclidean distance (correct for scaled continuous traits)
# dist_physio <- dist(physio_mat, method = "euclidean")
# 
# permanova_treatment <- adonis2(
#   dist_physio ~ Treatment,
#   data = pca.physio,
#   permutations = 999
# )
# 
# permanova_treatment
# 
# 
# pairwise_res <- pairwise.adonis(
#   x = dist_physio,
#   factors = pca.physio$Treatment,
#   perm = 999
# )
# 
# pairwise_res

dist_mat <- dist(perm.sc, method = "euclidean")

disp <- betadisper(dist_mat, perm.partemp$Treatment)

anova(disp)
permutest(disp, permutations = 999)


#### permanova for July ####
partemp <- left_join(
  physio.growth,
  temp_par,
  by = c("coral.number", "Treatment", "Coral")
)

perm.partemp <- partemp %>%
  drop_na() %>%
  dplyr::select(
    Treatment, temperature, PAR,
    growth, Protein.conc.ug.ml, cell.cm, chl.cell,
    Fv.Fm, Sigma, Pmax.e.s, p
  ) %>%
  filter(Treatment %in% c("SS", "SD", "DD", "DS")) %>%
  mutate(
    Treatment = factor(Treatment, levels = c("SS", "SD", "DD", "DS")),
    
    origin = case_when(
      Treatment %in% c("SS", "SD") ~ "Shallow",
      Treatment %in% c("DD", "DS") ~ "Deep"
    ),
    
    transplant_depth = case_when(
      Treatment %in% c("SS", "DS") ~ "Shallow",
      Treatment %in% c("SD", "DD") ~ "Deep"
    ),
    
    origin = factor(origin, levels = c("Shallow", "Deep")),
    transplant_depth = factor(transplant_depth, levels = c("Shallow", "Deep")),
    
    cell.cm = sqrt(cell.cm),
    Protein.conc.ug.ml = sqrt(Protein.conc.ug.ml),
    Pmax.e.s = log10(Pmax.e.s),
    chl.cell = log10(chl.cell)
  )

# response matrix: physiological traits only
perm.sc <- perm.partemp %>%
  dplyr::select(
    growth, Protein.conc.ug.ml, cell.cm, chl.cell,
    Fv.Fm, Sigma, Pmax.e.s, p
  ) %>%
  scale()

# PERMANOVA: origin × transplant depth
permanova_origin_transplant <- adonis2(
  perm.sc ~ origin * transplant_depth,
  data = perm.partemp,
  method = "euclidean",
  by = "term",
  permutations = 999
)

permanova_origin_transplant


pairwise_res_treatment <- pairwise.adonis(
  x = perm.sc,
  factors = perm.partemp$Treatment,
  sim.method = "euclidean",
  perm = 999
)

pairwise_res_treatment


dist_sc <- dist(perm.sc, method = "euclidean")

disp_treatment <- betadisper(dist_sc, perm.partemp$Treatment)
permutest(disp_treatment, permutations = 999)

perm.partemp$group <- interaction(
  perm.partemp$origin,
  perm.partemp$transplant_depth,
  sep = "_"
)

disp_group <- betadisper(dist_sc, perm.partemp$group)
permutest(disp_group, permutations = 999)

#### Survival analysis ####

surv <- read.csv("Porites_survival.csv", stringsAsFactors = FALSE)

surv <- surv %>%
  mutate(
    Treatment = factor(Treatment, levels = c("SS", "SD", "DD", "DS")),
    Site = factor(Site),
    genet_id = factor(genet_id),
    Dead = case_when(Survival == "dead" ~ 1L,
                     Survival == "alive" ~ 0L,
                     TRUE ~ NA_integer_)
  )

# Check survival and mortality across treatments and sites
table(surv$Site, surv$Treatment, surv$Survival)
table(surv$Survival, surv$Dead, useNA = "ifany")

# Binomial GLMM accounting for split-colony dependence and known clonality
m_surv <- glmer(Dead ~ Treatment + Site + (1 | genet_id),
                data = surv, family = binomial(link = "logit"))

summary(m_surv)

# Overall effects of treatment and site
drop1(m_surv, test = "Chisq")

# Random-effect variance and singularity
VarCorr(m_surv)
isSingular(m_surv)

# Sample sizes and random-effect levels
nobs(m_surv)
table(model.frame(m_surv)$Treatment)
table(model.frame(m_surv)$Site, model.frame(m_surv)$Treatment)
lme4::ngrps(m_surv)

# Post hoc Tukey comparisons between treatments
emm_trt <- emmeans(m_surv, ~ Treatment)
pairs_trt <- pairs(emm_trt, adjust = "tukey")
pairs_trt

# Estimated mortality probabilities
summary(emm_trt, type = "response")

# Site comparison
emm_site <- emmeans(m_surv, ~ Site)
pairs_site <- pairs(emm_site)
pairs_site

summary(emm_site, type = "response")

# Save statistics
survival_stats <- as.data.frame(drop1(m_surv, test = "Chisq"))
write.csv(survival_stats, "Survival_statistics.csv")
write.csv(as.data.frame(pairs_trt), "Survival_posthoc.csv", row.names = FALSE)
saveRDS(m_surv, "Survival_GLMM.rds")

#### Survival plot ####

# Prepare data with observed survival percentages
plot_data <- surv %>%
  filter(!is.na(Dead)) %>%
  count(Site, Treatment, Dead, name = "N") %>%
  group_by(Site, Treatment) %>%
  mutate(Percent = 100 * N / sum(N),
         Status = ifelse(Dead == 1, "Dead", "Alive")) %>%
  ungroup() %>%
  mutate(
    Site = factor(Site, levels = c("CC", "MF"),
                  labels = c("Coral City", "Martha's Finyard")),
    fill_color = case_when(
      Status == "Dead" ~ "gray30",
      Treatment %in% c("SS", "SD") & Status == "Alive" ~ "#f75f55",
      Treatment %in% c("DD", "DS") & Status == "Alive" ~ "#00A9FF"
    )
  )

# Patterns
fill_patterns <- c("S" = "none", "SS" = "circle", "SD" = "stripe",
                   "D" = "none", "DD" = "stripe", "DS" = "circle")

# Stacked barplot
s <- ggplot(plot_data, aes(x = Treatment, y = Percent,
                           fill = fill_color, pattern = Treatment)) +
  geom_bar_pattern(stat = "identity", aes(group = Status),
                   pattern_density = 0.08, pattern_spacing = 0.02,
                   pattern_fill = "grey", color = "gray30") +
  facet_wrap(~ Site, ncol = 2) +
  scale_fill_identity() +
  scale_pattern_manual(values = fill_patterns) +
  labs(x = "", y = "") +
  # scale_x_discrete(labels = c("10→10", "10→40", "40→40", "40→10")) +
  theme_minimal() +
  geom_text(aes(label = paste0(round(Percent, 1), "%"), group = Status),
            position = position_stack(vjust = 0.5),
            size = 3.7, color = "white") +
  guides(pattern = "none")

s

# Save figure
ggsave("survival_horiz2.jpg",
       s, width = 8, height = 5, dpi = 600)

ggsave("survival_horiz2.pdf",
       s, width = 8, height = 5, useDingbats = FALSE)

#### Survival counts and confidence intervals ####

survival_summary <- model.frame(m_surv) %>%
  group_by(Site, Treatment) %>%
  summarise(n = n(), Alive = sum(Dead == 0), Dead_n = sum(Dead == 1),
            Survival_percent = 100 * Alive / n, .groups = "drop") %>%
  rowwise() %>%
  mutate(CI_lower = 100 * binom.test(Alive, n)$conf.int[1],
         CI_upper = 100 * binom.test(Alive, n)$conf.int[2]) %>%
  ungroup()

survival_summary

write.csv(survival_summary, "Survival_counts_CI.csv", row.names = FALSE)

#### Effect sizes with cluster-bootstrap confidence intervals ####

dat <- model.frame(m_surv)

risk_diff <- function(dat) {
  rates <- with(dat, tapply(Dead, list(Site, Treatment), mean))
  c(DS_vs_DD = mean(rates[, "DS"] - rates[, "DD"]),
    SD_vs_SS = mean(rates[, "SD"] - rates[, "SS"]),
    MF_vs_CC = mean(rates["MF", ] - rates["CC", ]))
}

# Observed effect sizes
observed <- risk_diff(dat)

# Resample clonality-adjusted colony identities
clusters <- split(dat, dat$genet_id, drop = TRUE)

set.seed(123)

boot_results <- replicate(5000, {
  boot_data <- bind_rows(sample(clusters, length(clusters), replace = TRUE))
  risk_diff(boot_data)
})

# Effect sizes and 95% confidence intervals in percentage points
effect_sizes <- data.frame(
  Comparison = names(observed),
  Risk_difference = 100 * observed,
  CI_lower = 100 * apply(boot_results, 1, quantile, 0.025, na.rm = TRUE),
  CI_upper = 100 * apply(boot_results, 1, quantile, 0.975, na.rm = TRUE)
)

effect_sizes

write.csv(effect_sizes, "Survival_effect_sizes.csv", row.names = FALSE)