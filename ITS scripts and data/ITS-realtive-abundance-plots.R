#ITS and 16S Barplots!
# ITS AFTER DECONTAM
library(phyloseq)
library(ggplot2)
library(dplyr)

# Start from cleaned ITS object
ps_ITS <- ps_nozeroes.gg

# Remove mendax samples
ps_ITS <- subset_samples(
  ps_ITS,
  species != "mendax")

# Remove taxa that now have zero reads
ps_ITS <- prune_taxa(taxa_sums(ps_ITS) > 0,ps_ITS)

# Check remaining samples/species
sample_data(ps_ITS)
table(sample_data(ps_ITS)$species)


# TOTAL ITS READS PER SAMPLE
reads_ITS <- data.frame(sample = sample_names(ps_ITS), reads = sample_sums(ps_ITS), marker = "ITS")

reads_ITS

write.csv(reads_ITS, "ITS_read_counts.csv", row.names = FALSE)


# ITS RELATIVE ABUNDANCE
# remove taxa without Family classification
ps_ITS_plot <- subset_taxa(ps_ITS, !is.na(Family))

# Remove zero taxa again
ps_ITS_plot <- prune_taxa(taxa_sums(ps_ITS_plot) > 0, ps_ITS_plot)

# Convert to relative abundance
ps_ITS_rel <- transform_sample_counts(ps_ITS_plot, function(x) x / sum(x))

# Convert phyloseq object to dataframe
ITS_df <- psmelt(ps_ITS_rel)

# Clean genus labels
ITS_df$Genus <- as.character(ITS_df$Genus)

# Remove g__ prefix
ITS_df$Genus <- gsub("^g__+", "", ITS_df$Genus)

# Replace missing/blank genus names
ITS_df$Genus[
  is.na(ITS_df$Genus) |
    ITS_df$Genus == ""
] <- "Unclassified"

# Find top 15 genera
top_ITS_genera <- ITS_df %>%
  group_by(Genus) %>%
  summarise(
    total = sum(Abundance),
    .groups = "drop"
  ) %>%
  arrange(desc(total)) %>%
  slice_head(n = 15) %>%
  pull(Genus)

# Group everything else as Other
ITS_df$Genus_plot <- ifelse(ITS_df$Genus %in% top_ITS_genera, ITS_df$Genus, "Other")

# Collapse abundance by sample and genus
ITS_plot_df <- ITS_df %>%
  group_by(Sample, Genus_plot) %>%
  summarise(
    Abundance = sum(Abundance),
    .groups = "drop")

# Plot
ITS_palette <- c(
  "#4898B0FF",
  "#D89000FF",
  "#000000FF",
  "#78C0D8FF",
  "#986840FF",
  "#306078FF",
  "#E8B060FF",
  "#98D8F0FF",
  "#B8C8D8FF",
  "#F88090FF",
  "#A08090FF",
  "#C87090FF",
  "#D0C0D0FF",
  "#903858FF",
  "#5FA37AFF",
  "#B4A044FF"
)

p_ITS <- ggplot(
  ITS_plot_df,
  aes(
    x = Sample,
    y = Abundance,
    fill = Genus_plot
  )
) +
  geom_col(
    width = 0.9,
    color = "white",
    linewidth = 0.2
  ) +
  scale_fill_manual(
    values = ITS_palette
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.25),
    labels = scales::label_number(accuracy = 0.01),
    expand = c(0, 0)
  ) +
  labs(
    x = "Sample",
    y = "Relative abundance",
    fill = "Genus"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    panel.grid = element_blank()
  )

p_ITS #This is the plot of the relative abundance of our ITS run

##########################
# ITS READ COUNTS
library(phyloseq)
library(dplyr)

# Start with cleaned post-decontam ITS object
ps_ITS <- ps_nozeroes.gg

# Remove mendax
ps_ITS <- subset_samples(ps_ITS, species != "mendax")

# Remove controls/blanks
ps_ITS <- subset_samples(ps_ITS, type == "sample")

# Remove zero-abundance taxa after subsetting
ps_ITS <- prune_taxa(taxa_sums(ps_ITS) > 0, ps_ITS)

# Pull metadata
ITS_meta <- as.data.frame(sample_data(ps_ITS))

# Make ITS read-count table
reads_ITS <- data.frame(
  sample = sample_names(ps_ITS),
  bio_sample = ITS_meta$samples,
  reads = sample_sums(ps_ITS),
  marker = "ITS")

# Check table
reads_ITS

# Save
write.csv(reads_ITS, "ITS_read_counts.csv", row.names = FALSE)

load("/Volumes/NGUYEN/HPA-Microbiome!/dada2_MAFFT_decontam_workspace.RData") # load hpa microbiome 16S

# 16S READ COUNTS
# Use cleaned 16S object
ps_16S <- ps_nona

# Remove controls/blanks
ps_16S <- subset_samples(ps_16S, type == "sample")

# Remove zero-abundance taxa
ps_16S <- prune_taxa(taxa_sums(ps_16S) > 0, ps_16S)

# Pull metadata
meta_16S <- as.data.frame(sample_data(ps_16S))

# Make 16S read-count table
reads_16S <- data.frame(
  sample = sample_names(ps_16S),
  bio_sample = meta_16S$samples,
  reads = sample_sums(ps_16S),
  marker = "16S")

# Check table
reads_16S

# Save
write.csv(reads_16S, "16S_read_counts.csv", row.names = FALSE)

# COMBINE MATCHED 16S + ITS SAMPLES
library(ggplot2)

# Read files
reads_16S <- read.csv("16S_read_counts.csv")
reads_ITS <- read.csv("ITS_read_counts.csv")

# Find biological samples present in BOTH datasets
matched_samples <- intersect(reads_16S$bio_sample, reads_ITS$bio_sample)

# Show matched samples
matched_samples

# Check whether any ITS samples do not have a matching 16S sample
setdiff(reads_ITS$bio_sample, reads_16S$bio_sample)

# Keep only matching samples
reads_16S_match <- reads_16S %>%
  filter(bio_sample %in% matched_samples)

reads_ITS_match <- reads_ITS %>%
  filter(bio_sample %in% matched_samples)

# Combine
reads_match <- bind_rows(reads_16S_match, reads_ITS_match)

# Set marker order
reads_match$marker <- factor(reads_match$marker, levels = c("16S", "ITS"))

# Use ITS sample order on x-axis
sample_order <- reads_ITS_match$bio_sample

reads_match$bio_sample <- factor(
  reads_match$bio_sample,
  levels = sample_order)

# Check final table
reads_match %>%
  arrange(bio_sample, marker)

# PLOT
library(scales)

p_reads_match <- ggplot(
  reads_match,
  aes(
    x = bio_sample,
    y = reads,
    fill = marker
  )
) +
  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.7
  ) +
  scale_fill_manual(
    values = c(
      "16S" = "#EF8A0CFF",
      "ITS" = "#3CA8BCFF"
    )
  ) +
  scale_y_continuous(
    labels = comma
  ) +
  labs(
    x = "Sample",
    y = "Total number of reads",
    fill = "Marker"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    panel.grid.major.x = element_blank()
  )

p_reads_match
