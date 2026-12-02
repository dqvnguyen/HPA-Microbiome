# BARPLOTS
# TOP 8 NAMED GENERA + UNCLASSIFIED + OTHER = 10 DISPLAYED CATEGORIES
#using ps_nona and not ps_rare because we are working with relative abundance and not doing an alpha/beta diversity test?

library(phyloseq)
library(dplyr)
library(ggplot2)
library(paletteer)

# Subset one species (change species name as needed)
ps_spp_rwcp <- subset_samples(
  ps_rare,
  species == "mexicanus" &
    caste %in% c("replete", "worker") &
    organ %in% c("crop", "midgut"))

# remove empty samples
ps_spp_rwcp <- prune_samples(sample_sums(ps_spp_rwcp) > 0, ps_spp_rwcp)

# remove empty taxa
ps_spp_rwcp <- prune_taxa(taxa_sums(ps_spp_rwcp) > 0, ps_spp_rwcp)

# convert each sample to relative abundance
ps_rel <- transform_sample_counts(ps_spp_rwcp, function(x) x / sum(x))

# convert to dataframe
dfp <- psmelt(ps_rel)

# clean genus names
dfp$Genus <- gsub("^g__", "", dfp$Genus)
dfp$Genus <- gsub("_", " ", dfp$Genus)

# missing genus-level classifications = Unclassified
dfp$Genus[
  is.na(dfp$Genus) |
    dfp$Genus == ""
] <- "Unclassified"


# Select the top 8 named genera
top_genera <- dfp %>%
  filter(Genus != "Unclassified") %>%
  group_by(Genus) %>%
  summarise(
    total_abundance = sum(Abundance),
    .groups = "drop"
  ) %>%
  arrange(desc(total_abundance)) %>%
  slice_head(n = 8) %>%
  pull(Genus)

# Collapse everything else
dfp$Genus <- ifelse(
  dfp$Genus %in% top_genera |
    dfp$Genus == "Unclassified",
  as.character(dfp$Genus),
  "Other"
)

# 8 genera + Unclassified + Other = 10 categories
genus_levels <- c(
  top_genera,
  "Unclassified",
  "Other"
)

dfp$Genus <- factor(
  dfp$Genus,
  levels = genus_levels
)


# Selecting the color for the stacked bar chart. Data visulaization packages from https://r-graph-gallery.com/
genus_colors <- as.character(
  paletteer::paletteer_d(
    "ggthemes::Green_Orange_Teal",
    n = length(genus_levels)
  )
)

genus_colors <- setNames(genus_colors, genus_levels)


# facet labels

dfp$facet_group <- paste(
  tools::toTitleCase(as.character(dfp$caste)),
  tools::toTitleCase(as.character(dfp$organ)))


# Order samples ORDER SAMPLES

dfp$Sample <- factor(dfp$Sample, levels = unique(
    dfp$Sample[
      order(
        dfp$caste,
        dfp$organ,
        dfp$colony
      )
    ]
  )
)


# Plot
p <- ggplot(
  dfp,
  aes(x = Sample, y = Abundance, fill = Genus)) +
  
  # small gap between samples
  geom_col(width = 0.95) +
  
  facet_wrap(
    ~ facet_group,
    scales = "free_x"
  ) +
  
  scale_fill_manual(
    values = genus_colors,
    breaks = genus_levels,
    drop = FALSE
  ) +
  
  scale_y_continuous(
    labels = scales::percent,
    expand = c(0, 0)
  ) +
  
  labs(
    title = expression(italic("Myrmecocystus mexicanus")),
    x = "Samples",
    y = "Relative abundance",
    fill = "Genus"
  ) +
  
  theme_bw() +
  
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(size = 11),
    plot.title = element_text(hjust = 0.5),
    panel.grid = element_blank(),
    panel.border = element_blank()
  )

p
