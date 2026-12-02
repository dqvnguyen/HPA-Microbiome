# ANCOM-BC2 differential abundance analyses -- designed to work with the original count data and accounts for differences in sampling and library size
# IMPORTANT: use ps_nona (cleaned, UNRAREFIED count data) for ANCOM-BC2.
# Stricter/robust settings used below:
#   - prv_cut = 0.10
#   - p_adj_method = "holm"
#   - alpha = 0.05
#   - pseudo_sens = TRUE
#   - for two-group organ contrasts, reported significant taxa must also pass diff_robust_organmidgut
#
# NOTE ON rand_formula:
# Keep rand_formula = NULL in the species-specific models unless the subset has
# an adequately replicated colony structure for a colony random effect.
# Do not add (1|colony) automatically just because >1 colony name is present.

# mexicanus 
library(ANCOMBC)
library(dplyr)
library(ggplot2)

# Subset to M. mexicanus replete (crop & midgut only) --- to compare organs in other spp. change species ==
ps_mexicanus_replete <- subset_samples(ps_nona, species == "mexicanus")
ps_mexicanus_replete <- subset_samples(ps_mexicanus_replete, caste == "replete")
ps_mexicanus_replete <- subset_samples(ps_mexicanus_replete, organ %in% c("crop", "midgut"))
ps_mexicanus_replete <- prune_taxa(taxa_sums(ps_mexicanus_replete) > 0, ps_mexicanus_replete)

# make organ a factor and set crop as reference
sample_data(ps_mexicanus_replete)$organ <- factor(sample_data(ps_mexicanus_replete)$organ, levels = c("crop", "midgut"))

# Quick checks
table(sample_data(ps_mexicanus_replete)$species)
table(sample_data(ps_mexicanus_replete)$organ)
table(sample_data(ps_mexicanus_replete)$colony)

# Run ANCOM-BC2
set.seed(2025)
ancom2_mexicanus <- ancombc2(
  data = ps_mexicanus_replete,
  assay_name = "counts",
  tax_level = "Genus",
  fix_formula = "organ",
  rand_formula = NULL,
  group = "organ",
  struc_zero = TRUE,
  neg_lb = TRUE,
  pseudo_sens = TRUE,
  prv_cut = 0.10,
  lib_cut = 1000,
  p_adj_method = "holm",
  alpha = 0.05,
  n_cl = 2,
  verbose = TRUE)

# Extract and clean results 
res_mexicanus <- ancom2_mexicanus$res %>%
  dplyr::select(
    taxon,
    lfc_organmidgut,
    se_organmidgut,
    q_organmidgut,
    diff_organmidgut,
    diff_robust_organmidgut
  ) %>%
  dplyr::arrange(q_organmidgut)

# remove underscores in genus names
res_mexicanus$taxon <- gsub("^g__", "", res_mexicanus$taxon)
res_mexicanus$taxon <- gsub("_", " ", res_mexicanus$taxon)
# Extract significance 
sig_mexicanus <- res_mexicanus %>%
  dplyr::filter(diff_organmidgut == TRUE,
                diff_robust_organmidgut == TRUE) %>%
  dplyr::filter(!grepl("^Unclassified", taxon)) %>%
  dplyr::mutate(
    direction = ifelse(lfc_organmidgut > 0, "Higher in midgut", "Higher in crop")
  ) %>%
  dplyr::arrange(lfc_organmidgut)

# plotting order
sig_mexicanus$taxon <- factor(sig_mexicanus$taxon, levels = sig_mexicanus$taxon)
sig_mexicanus$direction <- factor(sig_mexicanus$direction, levels = c("Higher in crop", "Higher in midgut"))

# view significant genera
sig_mexicanus

# Plot
p_mexicanus <- ggplot(sig_mexicanus, aes(x = taxon, y = lfc_organmidgut, fill = direction)) +
  geom_bar(stat = "identity", color = "black", linewidth = 0.3) +
  geom_errorbar(aes(ymin = lfc_organmidgut - se_organmidgut,
                    ymax = lfc_organmidgut + se_organmidgut), width = 0.2) + coord_flip() +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(face = "italic")
  ) +
  labs(
    title = expression(paste(italic("M. mexicanus"), " Replete Crop vs Midgut")),
    subtitle = "Differentially abundant genera (ANCOM-BC2)",
    x = "Genus",
    y = "Log fold change (midgut vs crop)",
    fill = "Enrichment direction"
  ) +
  scale_fill_manual(values = c("Higher in crop" = "#FCC66DFF",
                               "Higher in midgut" = "#4E9F50FF"))

p_mexicanus

# Save results and figures 
ggsave("ANCOMBC2_mexicanus_crop_vs_midgut_barplot.png",
plot = p_mexicanus, width = 6, height = 5, dpi = 300)
ggsave("ANCOMBC2_mexicanus_crop_vs_midgut_barplot.pdf",
plot = p_mexicanus, width = 6, height = 5)

write.csv(res_mexicanus, "ANCOMBC2_mexicanus_crop_vs_midgut_all.csv", row.names = FALSE)
write.csv(sig_mexicanus, "ANCOMBC2_mexicanus_crop_vs_midgut_significant.csv", row.names = FALSE)
