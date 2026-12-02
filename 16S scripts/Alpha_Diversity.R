#Alpha diversity
#NOTE; ps_nona is our cleaned (decontam) unrarefied data 
#ps_rare is rarefied to 3000
# read metadata
metadata_decontam <- read.csv("./decontam_over100_nophylumNA.csv")
colnames(metadata_decontam)[1] <- "Sample"
metadata_decontam <- subset(metadata_decontam, !is.na(species) & !is.na(caste) & !is.na(organ))

ps_all <- subset_samples(ps_rare, species %in% c("mexicanus","depilis","flaviceps","wheeleri", "arenarius", "mimicus"))
ps_all <- prune_samples(sample_sums(ps_all) > 0, ps_all)
ps_all <- prune_taxa(taxa_sums(ps_all) > 0, ps_all)

metadata_all <- subset(metadata_decontam, species %in% c("mexicanus","depilis","flaviceps","wheeleri", "arenarius", "mimicus"))

common_samps <- intersect(sample_names(ps_all), metadata_all$Sample)
ps_all <- prune_samples(common_samps, ps_all)
metadata_all <- metadata_all[match(sample_names(ps_all), metadata_all$Sample), ]

ps_all <- prune_samples(sample_sums(ps_all) > 0, ps_all)
ps_all <- prune_taxa(taxa_sums(ps_all) > 0, ps_all)

#get proportion of ASVs (transforming raw counts into relative abundance)
ps_asv_proportion <- transform_sample_counts(ps_all, function(OTU) OTU/sum(OTU))
OTUprop <- as(otu_table(ps_asv_proportion), "matrix")
if(taxa_are_rows(ps_all)) OTUprop <- t(OTUprop)
OTUpropdf <- as.data.frame(OTUprop)
write.csv(OTUpropdf, "./OTU_proportions.csv", row.names=TRUE)
taxa_legend <- tax_table(ps_all)
write.csv(taxa_legend, "./ASV_legend.csv", row.names=TRUE)

#alpha-diversity across species 
alpha_meas <- c("Observed", "Chao1", "ACE", "Shannon", "Simpson", "InvSimpson")
alpha_meas <- c("Observed", "Chao1", "ACE", "Shannon", "Simpson", "InvSimpson")
rich <- plot_richness(ps_all, x="species", measures=alpha_meas)
rich + geom_boxplot(data=rich$metadata, aes(x=species, y=value, alpha=0.05))

#to plot shannon diversity across species 
library(phyloseq)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)

# Shannon only
alpha_meas <- "Shannon"

# calculate alpha diversity
alpha_vals <- estimate_richness(ps_all, split = TRUE, measures = alpha_meas)

# add metadata
alpha_vals$species <- sample_data(ps_all)$species
alpha_vals$caste   <- sample_data(ps_all)$caste
alpha_vals$organ   <- sample_data(ps_all)$organ

# species order
alpha_vals$species <- factor(
  alpha_vals$species,
  levels = c("arenarius", "depilis", "flaviceps", "mexicanus", "mimicus", "wheeleri")
)

# italic facet/x labels
species_labs <- c(
  arenarius = expression(italic("M. arenarius")),
  depilis   = expression(italic("M. depilis")),
  flaviceps = expression(italic("M. flaviceps")),
  mexicanus = expression(italic("M. mexicanus")),
  mimicus   = expression(italic("M. mimicus")),
  wheeleri  = expression(italic("M. wheeleri"))
)

# use your NMDS species colors here
species_cols <- c(
  "arenarius" = "#F8766D",
  "depilis"   = "#B79F00",
  "flaviceps" = "#00BA38",
  "mexicanus" = "#00BFC4",
  "mimicus"   = "#619CFF",
  "wheeleri"  = "#F564E3"
)

# Kruskal-Wallis
kw <- kruskal.test(Shannon ~ species, data = alpha_vals)

p_alpha_species <- ggplot(
  alpha_vals,
  aes(x = species, y = Shannon, fill = species, color = species)
) +
  geom_boxplot(alpha = 0.3, outlier.shape = NA) +
  geom_jitter(width = 0.15, alpha = 0.6, size = 1) +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    strip.background = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background  = element_rect(fill = "white", color = NA),
    axis.line = element_line(linewidth = 0.2, color = "black"),
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1)
  ) +
  scale_fill_manual(values = species_cols) +
  scale_color_manual(values = species_cols) +
  scale_x_discrete(labels = species_labs) +
  labs(
    title = "Shannon diversity across species",
    x = "Species",
    y = "Shannon diversity index"
  ) +
  annotate(
    "text",
    x = 3.5,
    y = max(alpha_vals$Shannon, na.rm = TRUE) * 1.05,
    label = paste0("Kruskal-Wallis p = ", signif(kw$p.value, 3)),
    size = 3
  )

p_alpha_species

#Pairwise species comparision 
pairwise_species <- pairwise.wilcox.test(
  x = alpha_vals$Shannon,
  g = alpha_vals$species,
  p.adjust.method = "BH",
  exact = FALSE,
  correct = TRUE
)

pairwise_species

#richness_values <- estimate_richness(ps_all, split=TRUE, measures=alpha_meas)
#write.csv(richness_values, "./richness_values.csv", row.names=TRUE)
#plot_richness(ps_all, x="species", measures=c("Shannon"), color="caste")

#################
#Replete vs worker Alpha diversity 

alpha_meas <- c("Shannon")

# keep only replete + worker
ps_alpha <- subset_samples(ps_all, caste %in% c("replete", "worker"))
ps_alpha <- prune_samples(sample_sums(ps_alpha) > 0, ps_alpha)
ps_alpha <- prune_taxa(taxa_sums(ps_alpha) > 0, ps_alpha)

# calculate alpha diversity values
alpha_vals <- estimate_richness(ps_alpha, split = TRUE, measures = alpha_meas)

# add metadata needed for plotting/testing
alpha_vals$species <- sample_data(ps_alpha)$species
alpha_vals$caste   <- sample_data(ps_alpha)$caste

# save values
write.csv(alpha_vals,"./alpha_diversity_replete_vs_worker_within_species.csv", row.names = TRUE)

# convert to long format for faceting by metric
alpha_long <- pivot_longer(alpha_vals,
                           cols = all_of(alpha_meas),
                           names_to = "metric",
                           values_to = "value")
wilcox_results <- alpha_long %>%
  group_by(species, metric) %>%
  summarise(
    p_value = wilcox.test(value ~ caste)$p.value,
    .groups = "drop"
  ) %>%
  mutate(
    p_adj = p.adjust(p_value, method = "fdr"),
    signif = case_when(
      p_adj < 0.001 ~ "***",
      p_adj < 0.01  ~ "**",
      p_adj < 0.05  ~ "*",
      TRUE          ~ "ns"
    )
  )

wilcox_results
# parsed facet labels
alpha_long$species_lab <- paste0("italic('M.')~italic('", alpha_long$species, "')")

# colors
caste_cols <- c("replete" = "#FCC66DFF", "worker" = "#4E9F50FF")
#F8766D = red
#00BFC4 = blue 
# #4E9F50FF, #87D180FF, #EF8A0CFF, #FCC66DFF, #3CA8BCFF, #98D9E4FF, #94A323FF, #C3CE3DFF, #A08400FF, #F7D42AFF, #26897EFF, #8DBFA8FF

# plot
p_alpha_caste <- ggplot(alpha_long,
                        aes(x = caste, y = value,
                            fill = caste, color = caste)) +
  geom_boxplot(alpha = 0.3, outlier.shape = NA) +
  geom_jitter(width = 0.15, alpha = 0.6, size = 1) +
  facet_grid(. ~ species_lab,
             scales = "free_y",
             labeller = label_parsed) +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    strip.background = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background  = element_rect(fill = "white", color = NA),
    axis.line = element_line(linewidth = 0.2, color = "black"),
    legend.position = "none"
  ) +
  scale_fill_manual(values = caste_cols) +
  scale_color_manual(values = caste_cols) +
  stat_compare_means(
    aes(group = caste),
    method = "wilcox.test",
    label = "p.signif",
    hide.ns = TRUE,
    label.y.npc = 0.85
  ) +
  labs(title = "Shannon diversity of replete vs worker within species",
       x = "Caste",
       y = "Shannon diversity index")

p_alpha_caste

summary_stats <- alpha_long %>%
  group_by(species, caste, metric) %>%
  summarise(
    n = n(),
    median = median(value, na.rm = TRUE),
    mean = mean(value, na.rm = TRUE),
    Q1 = quantile(value, 0.25, na.rm = TRUE),
    Q3 = quantile(value, 0.75, na.rm = TRUE),
    IQR = IQR(value, na.rm = TRUE),
    .groups = "drop"
  )

summary_stats


#######
#Alpha diversity comparing the organ within each spp
alpha_meas <- c("Shannon")

#comparing replete's crop and midgut
ps_alpha <- subset_samples(ps_all, caste == "replete" & organ %in% c("crop","midgut"))
ps_alpha <- prune_taxa(taxa_sums(ps_alpha) > 0, ps_alpha)

# calculate alpha diversity values
alpha_vals <- estimate_richness(ps_alpha, split = TRUE, measures = alpha_meas)

# add metadata needed for plotting/testing
alpha_vals$species <- sample_data(ps_alpha)$species
alpha_vals$organ   <- sample_data(ps_alpha)$organ
alpha_vals$caste   <- sample_data(ps_alpha)$caste

# save values
write.csv(alpha_vals, "./alpha_diversity_crop_vs_midgut_within_species.csv", row.names = TRUE)

# convert to long format for faceting by metric
library(tidyr)
alpha_long <- pivot_longer(alpha_vals, cols = all_of(alpha_meas),
                           names_to = "metric", values_to = "value")

p_alpha_org <- ggplot(alpha_long, aes(x = organ, y = value)) +
  geom_boxplot(alpha = 0.3, outlier.shape = NA) +
  geom_jitter(width = 0.15, height = 0, alpha = 0.5, size = 1) +
  facet_grid(metric ~ species, scales = "free_y") +
  theme_bw() +
  labs(title = "Alpha diversity of replete crop v.s midgut",
       x = "Organ",
       y = "Alpha diversity")

p_alpha_org

#in case i prefer the color coded one more than the black and white one
organ_cols <- c("crop" = "#FCC66DFF", "midgut" = "#4E9F50FF")

p_alpha_org <- ggplot(alpha_long,
                      aes(x = organ, y = value,
                          fill = organ, color = organ)) +
  geom_boxplot(alpha = 0.3, outlier.shape = NA) +
  geom_jitter(width = 0.15, alpha = 0.6, size = 1) +
  facet_grid(metric ~ species, scales = "free_y") +
  theme_bw() +
  scale_fill_manual(values = organ_cols) +
  scale_color_manual(values = organ_cols) +
  labs(title = "Shannon diversity of replete crop v.s midgut",
       x = "Organ",
       y = "Shannon diversity index")

### Wilcoxon stats to compare crop vs midgut within each species
library(dplyr)

wilcox_results <- alpha_long %>%
  group_by(species, metric) %>%
  summarise(
    p_value = wilcox.test(value ~ organ)$p.value,
    .groups = "drop"
  )

# multiple-test correction
wilcox_results <- wilcox_results %>%
  mutate(p_adj = p.adjust(p_value, method = "fdr"))

write.csv(wilcox_results,
          file = "wilcox_results_crop_vs_midgut.csv",
          row.names = FALSE)

# adding stars to signal significance
wilcox_results <- wilcox_results %>%
  mutate(
    signif = case_when(
      p_adj < 0.001 ~ "***",
      p_adj < 0.01  ~ "**",
      p_adj < 0.05  ~ "*",
      TRUE          ~ "ns"
    )
  )

# Adding Wilcoxon significance on plot
library(ggpubr)

p_alpha_org +
  stat_compare_means(
    aes(group = organ),
    method = "wilcox.test",
    label = "p.signif")

# making the stars lower and removing 'ns'
alpha_long$species_lab <- paste0("italic('M.')~italic('", alpha_long$species, "')") # make a parsed facet label column (do this once before plotting)

p_alpha_org <- ggplot(alpha_long,
                      aes(x = organ, y = value,
                          fill = organ, color = organ)) +
  geom_boxplot(alpha = 0.3, outlier.shape = NA) +
  geom_jitter(width = 0.15, alpha = 0.6, size = 1) +
  facet_grid(. ~ species_lab,
             scales = "free_y",
             labeller = label_parsed) +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    strip.background = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background  = element_rect(fill = "white", color = NA),
    axis.line = element_line(linewidth = 0.2, color = "black"),
    legend.position = "none"
  ) +
  scale_fill_manual(values = organ_cols) +
  scale_color_manual(values = organ_cols) +
  stat_compare_means(
    aes(group = organ),
    method = "wilcox.test",
    label = "p.signif",
    hide.ns = TRUE,
    label.y.npc = 0.85
  ) +
  labs(title = "Shannon diversity of replete crop vs midgut",
       x = "Organ",
       y = "Shannon diversity index")

p_alpha_org

# To get the information on the median, Q1, Q3, and IQR (mexicanus only)
summary_stats_mex <- alpha_long %>%
  filter(species == "mexicanus") %>%
  group_by(organ) %>%
  summarise(
    n = n(),
    median = median(value),
    Q1 = quantile(value, 0.25),
    Q3 = quantile(value, 0.75),
    IQR = IQR(value),
    .groups = "drop")

summary_stats_mex

#plot fo mexicanus crop vs midgut only
p_alpha_mex <- ggplot(alpha_long,
                      aes(x = organ, y = value,
                          fill = organ, color = organ)) +
  geom_boxplot(alpha = 0.3, outlier.shape = NA) +
  geom_jitter(width = 0.15, alpha = 0.6, size = 1) +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background  = element_rect(fill = "white", color = NA),
    axis.line = element_line(linewidth = 0.2, color = "black"),
    legend.position = "none"
  ) +
  scale_fill_manual(values = organ_cols) +
  scale_color_manual(values = organ_cols) +
  stat_compare_means(
    aes(group = organ),
    method = "wilcox.test",
    label = "p.signif",
    hide.ns = TRUE,
    label.y.npc = 1
  ) +
  labs(
    title = expression("Shannon diversity: crop vs midgut in " * italic("M. mexicanus")),
    x = "Organ",
    y = "Shannon diversity index"
  )

p_alpha_mex


# multiple alpha diversity test across species
alpha_meas <- c("Shannon", "InvSimpson", "Observed")

# comparing replete crop and midgut
ps_alpha <- subset_samples(
  ps_rare,
  species %in% c("arenarius", "depilis", "flaviceps", "mexicanus", "mimicus", "wheeleri") &
    caste == "replete" &
    organ %in% c("crop", "midgut")
)
ps_alpha <- prune_taxa(taxa_sums(ps_alpha) > 0, ps_alpha)

# calculate alpha diversity values
alpha_vals <- estimate_richness(ps_alpha, split = TRUE, measures = alpha_meas)

# add metadata needed for plotting/testing
alpha_vals$species <- sample_data(ps_alpha)$species
alpha_vals$organ   <- sample_data(ps_alpha)$organ
alpha_vals$caste   <- sample_data(ps_alpha)$caste

# convert to long format for faceting by metric
alpha_long <- pivot_longer(
  alpha_vals,
  cols = all_of(alpha_meas),
  names_to = "metric",
  values_to = "value"
)

# optional: set organ order
alpha_long$organ <- factor(alpha_long$organ, levels = c("crop", "midgut"))

# optional: set species order
alpha_long$species <- factor(
  alpha_long$species,
  levels = c("arenarius", "depilis", "flaviceps", "mexicanus", "mimicus", "wheeleri")
)

# create facet labels with italic M. + species
alpha_long$species_lab <- paste0("italic('M.')~italic('", alpha_long$species, "')")

# colors
organ_cols <- c("crop" = "#FCC66DFF", "midgut" = "#4E9F50FF")

# Wilcoxon stats to compare crop vs midgut within each species and metric
wilcox_results <- alpha_long %>%
  group_by(species, metric) %>%
  summarise(
    p_value = wilcox.test(value ~ organ)$p.value,
    .groups = "drop"
  ) %>%
  mutate(
    p_adj = p.adjust(p_value, method = "fdr"),
    signif = case_when(
      p_adj < 0.001 ~ "***",
      p_adj < 0.01  ~ "**",
      p_adj < 0.05  ~ "*",
      TRUE          ~ "ns"
    )
  )

# get y positions for significance labels
star_pos <- alpha_long %>%
  group_by(species, metric) %>%
  summarise(
    y_pos = max(value, na.rm = TRUE) * 1.08,
    .groups = "drop"
  )

wilcox_results <- left_join(
  wilcox_results,
  star_pos,
  by = c("species", "metric")
)

# make species a factor in wilcox_results too
wilcox_results$species <- factor(
  wilcox_results$species,
  levels = c("arenarius", "depilis", "flaviceps", "mexicanus", "mimicus", "wheeleri")
)

# create matching facet labels in wilcox_results
wilcox_results$species_lab <- paste0("italic('M.')~italic('", wilcox_results$species, "')")

write.csv(
  wilcox_results,
  file = "wilcox_results_ALPHA_DIVERS_crop_vs_midgut.csv",
  row.names = FALSE
)

# keep only significant comparisons if you do not want "ns" shown
wilcox_results_sig <- wilcox_results %>%
  filter(signif != "ns")

# plot
p_alpha_org <- ggplot(
  alpha_long,
  aes(x = organ, y = value, fill = organ, color = organ)
) +
  geom_boxplot(alpha = 0.3, outlier.shape = NA) +
  geom_jitter(width = 0.15, alpha = 0.6, size = 1) +
  geom_text(
    data = wilcox_results_sig,
    aes(x = 1.5, y = y_pos, label = signif),
    inherit.aes = FALSE,
    size = 3
  ) +
  facet_grid(metric ~ species_lab, scales = "free_y", labeller = label_parsed) +
  theme_bw() +
  scale_fill_manual(values = organ_cols) +
  scale_color_manual(values = organ_cols) +
  labs(
    title = "Alpha diversity of replete crop vs. midgut",
    x = "Organ",
    y = "Alpha diversity"
  )

p_alpha_org

# the p_adj value for each species 
wilcox_results %>%
  filter(metric == "Shannon")

