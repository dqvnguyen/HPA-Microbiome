# Bubble plots of relative abundance (%)
library(phyloseq)
library(ggplot2)
library(reshape2)
library(ggh4x)

# Used ps_nona here because this section is doing relative abundance/compositional visualization, not alpha or beta diversity.
# OR I use ps_rare to keep it consistent with the statistic that I am using (if the stats im using uses ps_rare)
#Bubble plot -- globally, top50, aim to have only replete crop 

# ASV Genus bubble plot
# subset spp. mexicanus, depilis, wheeleri, flaviceps, mimicus, and arenarius repletes, crop+midgut only
ps_bub <- subset_samples(ps_nona,
                         species %in% c("mexicanus","depilis","flaviceps","wheeleri", 'mimicus', "arenarius") &
                           caste %in% c("replete") &
                           organ %in% c("crop"))

ps_bub <- prune_taxa(taxa_sums(ps_bub) > 0, ps_bub)

# Convert to relative abundance (KEEP ASVs; do NOT tax_glom)
ps_bub_prop <- transform_sample_counts(ps_bub, function(x) x/sum(x))
ps_bub_prop <- prune_taxa(taxa_sums(ps_bub_prop) > 0, ps_bub_prop)

# Rename taxa_names from ASV# to "ASV# | Genus" labels (for y axis)
tax_df <- as.data.frame(tax_table(ps_bub_prop))
stopifnot("Genus" %in% colnames(tax_df))

genus <- as.character(tax_df$Genus)

# clean genus strings
genus <- gsub("^g__", "", genus)      # remove leading g__
genus <- gsub("_", " ", genus)        # underscores -> spaces (optional)
genus[is.na(genus) | genus == "" | genus == "NA"] <- "Unclassified"

asv_ids <- taxa_names(ps_bub_prop)
tax_labels <- paste0(asv_ids, " | ", genus)
tax_labels <- make.unique(tax_labels)

taxa_names(ps_bub_prop) <- tax_labels

# OTU table → sample x taxa (%)  (taxa are now labeled ASV | Genus)
otu <- as(otu_table(ps_bub_prop), "matrix")
if(taxa_are_rows(ps_bub_prop)) otu <- t(otu)
otu_pct <- otu * 100

pc <- as.data.frame(otu_pct)
pc$Sample <- rownames(pc)
pc <- pc[, c("Sample", setdiff(colnames(pc), "Sample"))]

# Save table
write.csv(pc, "bubbleplot_ASV_Genus_rel_abund_pct.csv", row.names = FALSE)

# Melt into long format
pcm <- melt(pc, id = "Sample")
colnames(pcm) <- c("Sample", "Taxon", "Abundance")
pcm <- subset(pcm, Abundance > 0)

# Keep top N taxa for readability (top ASV|Genus labels)
topN <- 25
top_taxa <- names(sort(tapply(pcm$Abundance, pcm$Taxon, sum),
                       decreasing = TRUE))[1:topN]
pcm <- subset(pcm, Taxon %in% top_taxa)

# Add species for each Sample (from your phyloseq object)
# FIX: use ps_bub_prop here (ps_bub_genus doesn't exist in this section)
meta <- data.frame(sample_data(ps_bub_prop))
meta$Sample <- rownames(meta)
pcm <- merge(pcm, meta[, c("Sample","species","caste")], by="Sample", all.x=TRUE)

# Order y-axis by total abundance
taxa_order <- names(sort(tapply(pcm$Abundance, pcm$Taxon, sum), decreasing = TRUE))
pcm$Taxon <- factor(pcm$Taxon, levels = rev(taxa_order))

# Genus bubble plot (tax_glom to Genus)

# subset spp. mexicanus, depilis, wheeleri, and flaviceps, repletes, crop+midgut only
ps_bub <- subset_samples(ps_nona,
                         species %in% c("mexicanus","depilis","flaviceps","wheeleri", "mimicus", "arenarius") &
                           caste %in% c("replete") &
                           organ %in% c("crop"))
ps_bub <- prune_taxa(taxa_sums(ps_bub) > 0, ps_bub)

# Convert to relative abundance + agglomerate to Genus
ps_bub_prop <- transform_sample_counts(ps_bub, function(x) x/sum(x))

# Collapse ASVs → Genus
ps_bub_genus <- tax_glom(ps_bub_prop, taxrank = "Genus", NArm = TRUE)
ps_bub_genus <- prune_taxa(taxa_sums(ps_bub_genus) > 0, ps_bub_genus)

# Rename taxa_names from ASV# to Genus labels (for the y axis)
tax_df <- as.data.frame(tax_table(ps_bub_genus))
genus <- as.character(tax_df$Genus)

# clean genus strings
genus <- gsub("^g__", "", genus)      # remove leading g__
genus <- gsub("_", " ", genus)        # underscores -> spaces (optional)
genus[is.na(genus) | genus == "" | genus == "NA"] <- "Unclassified"
genus_unique <- make.unique(genus)

# Apply genus names
taxa_names(ps_bub_genus) <- genus_unique

# OTU table → sample x genus (%)
otu <- as(otu_table(ps_bub_genus), "matrix")
if (taxa_are_rows(ps_bub_genus)) {
  otu <- t(otu)
}
otu_pct <- otu * 100

pc <- as.data.frame(otu_pct)
pc$Sample <- rownames(pc)
pc <- pc[, c("Sample", setdiff(colnames(pc), "Sample"))]

# Save table
#write.csv(pc, "bubbleplot_Genus_rel_abund_pct.csv", row.names = FALSE)

# Melt into long format
pcm <- melt(pc, id = "Sample")
colnames(pcm) <- c("Sample", "Genus", "Abundance")
pcm <- subset(pcm, Abundance > 0)

# Keep top N genera
topN <- 25
top_taxa <- names(sort(tapply(pcm$Abundance, pcm$Genus, sum), decreasing = TRUE))[1:topN]
pcm <- subset(pcm, Genus %in% top_taxa)

# add species to pcm (needed for faceting)
meta <- data.frame(sample_data(ps_bub_genus))
meta$Sample <- rownames(meta)
pcm <- merge(pcm, meta[, c("Sample","species","caste")], by="Sample", all.x=TRUE)

# dynamic legend breaks based on observed max abundance
max_ab <- max(pcm$Abundance, na.rm = TRUE)
size_breaks <- unique(c(1, 10, 20, 40, 60, 80, 100))  
size_breaks <- size_breaks[size_breaks <= ceiling(max_ab)]
if (max_ab > max(size_breaks)) size_breaks <- c(size_breaks, ceiling(max_ab))

# order y-axis by LAB, AAB, Halophiles, or others

lab_genera <- c(
  "Fructilactobacillus",
  "Pediococcus",
  "Lentilactobacillus",
  "Lacticaseibacillus",
  "Lactiplantibacillus",
  "Streptococcus"
)

aab_genera <- c(
  "Saccharibacter",
  "G004843345", 
)

halo_genera <- c(
  "Natronomonas",
  "Haloparvum",
  "Haloarcula",
  "Halorubrum",
  "Haloplanus",
  "Halolamina",
  "Halopenitus",
  "Halobaculum",
  "Halovenus",
  "Halobacterium",
  "Salinivibrio",
  "Halobellus 3029",
  "Halorientalis",
  "Halomonas 640341",
  "Halomicrobium"
)

# Assign group to each genus

pcm$Group <- "Other"
pcm$Group[as.character(pcm$Genus) %in% lab_genera]  <- "LAB"
pcm$Group[as.character(pcm$Genus) %in% aab_genera]  <- "AAB"
pcm$Group[as.character(pcm$Genus) %in% halo_genera] <- "HALO"

# Order genera by:
# 1) Group (LAB → AAB → HALO → Other)
# 2) Abundance within group

genus_totals <- aggregate(Abundance ~ Genus + Group, data = pcm, sum)

genus_totals$Group <- factor(
  genus_totals$Group,
  levels = c("LAB", "AAB", "HALO", "Other")
)

genus_totals <- genus_totals[order(genus_totals$Group, -genus_totals$Abundance), ]

# reverse so first group appears at top of plot
genus_levels <- rev(as.character(genus_totals$Genus))

pcm$Genus <- factor(as.character(pcm$Genus), levels = genus_levels)
#

pcm_col <- pcm

pcm_col$Colony <- sub("^([A-Z][0-9]+).*", "\\1", pcm_col$Sample)
head(pcm_col)

# Bubble plot
# add parsed species label for facets
pcm_col$species_lab <- paste0("italic('M.')~italic('", pcm_col$species, "')")
pcm_col$Colony <- factor(
  pcm_col$Colony,
  levels = c("A1","A2","A3","A4","A5",
             "D1","D2","D3",
             "M1","M2",
             "V1","V2",
             "W1","W2",
             "X1","X2","X3","X4","X7","X8","X9","X10")
)
xx <- ggplot(pcm_col, aes(x = Sample, y = Genus)) +
  geom_point(aes(size = Abundance, fill = Genus),
             alpha = 0.8, shape = 21, color = "black", stroke = 0.2) +
  scale_size_continuous(
    limits = c(0.001, max_ab),
    range  = c(0.5, 8),
    breaks = size_breaks
  ) +
  facet_nested(. ~ species_lab + Colony,
               scales = "free_x",
               switch = "x",
               labeller = label_parsed) +
  coord_cartesian(clip = "off") +
  labs(x = "Sample", y = "Genus", size = "Relative Abundance (%)") +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    plot.margin = margin(10, 20, 10, 10),
    axis.text.x = element_text(angle = 90, vjust = 0.4, hjust = 1, size = 8),
    axis.text.y = element_text(size = 8),
    legend.position = "bottom",
    legend.direction = "horizontal"
  ) +
  guides(fill = "none") +
  theme(axis.text.x = element_blank())

xx
