library(dplyr)
library(vegan)
library(cowplot)

##ordinate
# Transform data to proportions as appropriate for UniFrac distances
ps.prop.gg <- transform_sample_counts(ps_rare, function(otu) otu/sum(otu))

#choose subsets of data to analyze
ps_of_interest <- subset_samples(ps_rare, caste =='replete' & species != 'lasius' | caste == 'worker' & organ != 'whole gaster' & species != 'NA' )
ps_mex <- subset_samples(ps_rare, species == 'mexicanus' & organ != 'whole gaster'& caste !='brood')
ps_mex_replete_Crop <- subset_samples(ps_rare, species == 'mexicanus' & caste == 'replete' & organ == 'crop')
ps_particulates <- subset_samples(ps_of_interest, colony == "X1" & caste =='replete' & organ == 'crop'| colony == "X7" & caste == 'replete' & organ == 'crop'| colony == "X4" & caste == 'replete' & organ == 'crop')
#ps_mendax <- subset_samples(ps_of_interest, species == 'mendax')
ps_arenarius <- subset_samples(ps_rare, species =='arenarius' & caste!='brood' & organ != 'whole gaster')
ps_depilis <- subset_samples(ps_rare, species =='depilis' & caste!='brood' & organ != 'whole gaster')
ps_repletes <- subset_samples(ps_rare, caste =='replete' & species != 'lasius' & species !='mendax' & species !='romainei' & organ == 'crop')
ps_mimicus <- subset_samples(ps_rare, species =='mimicus' & caste!='brood' & organ != 'whole gaster')
ps_flaviceps <- subset_samples(ps_rare, species =='flaviceps' & caste!='brood' & organ != 'whole gaster')
ps_wheeleri <- subset_samples(ps_rare, species =='wheeleri' & caste!='brood' & organ != 'whole gaster')

# BIG NMDS PLOT using weighted UniFrac        
#UniFrac calculation and NMDS plotting
ps_repletes_filt <- subset_samples(ps_rare, organ %in% c("crop","midgut") & !species %in% c("mendax","romainei","lasius") & !is.na(species) & species != "NA" & !is.na(organ) & organ != "NA") # colony filter here
ord.nmds.uni <- ordinate(ps_repletes_filt, method="NMDS", distance="unifrac", weighted=TRUE)

#using ps_repletes_filt (not ps_repletes) so the ordination matches the plotted object
p1 <- plot_ordination(ps_repletes_filt, ord.nmds.uni, color="species", title="Weighted Unifrac")
p1 + geom_point(size=1) + theme_bw()

# include crop + midgut and exclude single-colony species
ps_repletes_filt <- subset_samples(ps_rare, organ %in% c("crop","midgut") & !species %in% c("mendax","lasius","romainei"))

# prune empty taxa after subsetting
ps_repletes_filt <- prune_taxa(taxa_sums(ps_repletes_filt) > 0, ps_repletes_filt)
ord.nmds.uni <- ordinate(ps_repletes_filt, method="NMDS", distance="unifrac", weighted=TRUE)
p1 <- plot_ordination(ps_repletes_filt, ord.nmds.uni,color="species", shape="organ", title="NMDS wUniFrac")
# in the legend, making sure that genus is included in the species name
p1$data$species <- ifelse(
  is.na(p1$data$species) | p1$data$species == "NA",
  NA,
  paste0("M. ", p1$data$species))

#plot all species 
p1 + 
  geom_point(size = 1) +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    strip.background = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background  = element_rect(fill = "white", color = NA),
    axis.line = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.2),
    legend.position = "right"
  ) +
  scale_color_discrete(labels = function(x) parse(text = paste0("italic('", x, "')"))) +
  guides(
    color = guide_legend(order = 1),
    shape = guide_legend(order = 2)
  )

#Plot includes separation between species and organs 
p1$data <- subset(p1$data, !is.na(species)) #also to remove NA

####To check which colony each species include 
unique(as.character(sample_data(ps_mex)$colony)) # X1, X2, and X3 was missing in metada2 but present in metadata b/c of naming (has 16Scombined at the end). Had to add a line of text before metadata2
unique(as.character(sample_data(ps_arenarius)$colony))
unique(as.character(sample_data(ps_depilis)$colony))
unique(as.character(sample_data(ps_mimicus)$colony))
unique(as.character(sample_data(ps_flaviceps)$colony))
unique(as.character(sample_data(ps_wheeleri)$colony))

#Plot that includes the separation between species, caste, AND organ 
# keep only worker + replete
ps_repletes_wr <- subset_samples(ps_repletes_filt, caste %in% c("worker", "replete"))

# prune empty taxa after subsetting
ps_repletes_wr <- prune_taxa(taxa_sums(ps_repletes_wr) > 0, ps_repletes_wr)
ord.nmds.uni <- ordinate(ps_repletes_wr, method = "NMDS", distance = "unifrac", weighted = TRUE)
p1 <- plot_ordination(ps_repletes_wr, ord.nmds.uni, color="species", shape="caste", title="NMDS wUniFrac")
#to add species genus 
p1$data$species <- ifelse(is.na(p1$data$species) | p1$data$species == "NA",
                          NA,
                          paste0("M. ", p1$data$species))
#plot (across the three scales: species, caste, and organ)
p1 + geom_point(size=1) + facet_wrap(~organ) + theme_minimal() +
  theme(
    panel.grid = element_blank(),
    strip.background = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background  = element_rect(fill = "white", color = NA),
    axis.line = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.2),
    legend.position = "right"
  ) +
  scale_color_discrete(labels = function(x) parse(text = paste0("italic('", x, "')"))) +
  guides(
    color = guide_legend(order = 1),
    shape = guide_legend(order = 2)
  )


# Big NMDS using Bray Curtis dissimilarity matrix instead of wUnifrac
# include crop + midgut and exclude unwanted species
ps_repletes_filt <- subset_samples(
  ps_rare,
  organ %in% c("crop", "midgut") &
    !species %in% c("mendax", "lasius", "romainei") &
    !is.na(species) &
    species != "NA" &
    !is.na(organ) &
    organ != "NA")

# remove empty samples/taxa after subsetting
ps_repletes_filt <- prune_samples(
  sample_sums(ps_repletes_filt) > 0,
  ps_repletes_filt
)

ps_repletes_filt <- prune_taxa(
  taxa_sums(ps_repletes_filt) > 0,
  ps_repletes_filt
)

# Bray-Curtis NMDS
set.seed(123)

ord.nmds.bray <- ordinate(
  ps_repletes_filt,
  method = "NMDS",
  distance = "bray")

# plot
p1_bray <- plot_ordination(
  ps_repletes_filt,
  ord.nmds.bray,
  color = "species",
  shape = "organ",
  title = "NMDS Bray-Curtis")

# add genus abbreviation to species name
p1_bray$data$species <- ifelse(
  is.na(p1_bray$data$species) | p1_bray$data$species == "NA",
  NA,
  paste0("M. ", p1_bray$data$species)
)

# remove NA species from plotting data
p1_bray$data <- subset(
  p1_bray$data,
  !is.na(species)
)

# plot across species and organ
p1_bray +
  geom_point(size = 1) +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    strip.background = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background  = element_rect(fill = "white", color = NA),
    axis.line = element_blank(),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.2
    ),
    legend.position = "right"
  ) +
  scale_color_discrete(
    labels = function(x) {
      parse(text = paste0("italic('", x, "')"))
    }
  ) +
  guides(
    color = guide_legend(order = 1),
    shape = guide_legend(order = 2))

#spliting by species, caste, and organ
# keep only worker + replete
ps_repletes_wr <- subset_samples(
  ps_repletes_filt,
  caste %in% c("worker", "replete")
)

# prune empty samples/taxa
ps_repletes_wr <- prune_samples(
  sample_sums(ps_repletes_wr) > 0,
  ps_repletes_wr
)

ps_repletes_wr <- prune_taxa(
  taxa_sums(ps_repletes_wr) > 0,
  ps_repletes_wr
)

# Bray-Curtis NMDS (across all thre scales)
set.seed(123)

ord.nmds.bray_wr <- ordinate(
  ps_repletes_wr,
  method = "NMDS",
  distance = "bray"
)

# create ordination plot
p1_bray_wr <- plot_ordination(
  ps_repletes_wr,
  ord.nmds.bray_wr,
  color = "species",
  shape = "caste",
  title = "NMDS Bray-Curtis"
)

# add M. to species labels
p1_bray_wr$data$species <- ifelse(
  is.na(p1_bray_wr$data$species) |
    p1_bray_wr$data$species == "NA",
  NA,
  paste0("M. ", p1_bray_wr$data$species)
)

# remove NA species
p1_bray_wr$data <- subset(
  p1_bray_wr$data,
  !is.na(species)
)

# plot across three scales species, caste and organ
p1_bray_wr +
  geom_point(size = 1) +
  facet_wrap(~organ) +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    strip.background = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background  = element_rect(fill = "white", color = NA),
    axis.line = element_blank(),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.2
    ),
    legend.position = "right"
  ) +
  scale_color_discrete(
    labels = function(x) {
      parse(text = paste0("italic('", x, "')"))
    }
  ) +
  guides(
    color = guide_legend(order = 1),
    shape = guide_legend(order = 2)
  )

# Caste Comparison NMDS PLOT     
# NMDS species X (change species name) for organ and caste 
sd <- data.frame(sample_data(ps_rare))
keep <- rownames(sd)[ sd$species == "mexicanus" &
                        sd$organ %in% c("crop","midgut") &
                        sd$caste %in% c("worker","replete") &
                        sd$organ != "whole gaster" &
                        sd$caste != "brood" ]

ps_mex <- prune_samples(keep, ps_rare)
ps_mex <- prune_samples(sample_sums(ps_mex) > 0, ps_mex)
ps_mex <- prune_taxa(taxa_sums(ps_mex) > 0, ps_mex)

ord_mex <- ordinate(ps_mex, method = "NMDS", distance = "unifrac", weighted = TRUE)

p_mex <- plot_ordination(ps_mex, ord_mex,
                         color = "caste", shape = "organ") +
  geom_point(size = 1) +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    strip.background = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background  = element_rect(fill = "white", color = NA),
    
    axis.line = element_blank(),  # remove x/y-only lines
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.2),
    
    legend.position = "none"
  ) +
  guides(
    color = guide_legend(order = 1),
    shape = guide_legend(order = 2)
  ) + theme(plot.title = element_text(hjust = 0.5))+
  scale_shape_manual(values = c("crop" = 16, "midgut" = 17)) +
  ggtitle(expression(italic("M. mexicanus")))


# Colony Comparision NMDS PLOT 
# Comparing different M. mexicanus colonies' crop vs midgut (change spp name and title for individual plots)
sd <- data.frame(sample_data(ps_rare))
keep <- rownames(sd)[ sd$species == "mexicanus" & sd$organ %in% c("crop","midgut") & sd$organ != "whole gaster" & !sd$caste %in% c("brood","queen","alate")]
ps_mex_col <- prune_samples(keep, ps_rare)
ps_mex_col <- prune_samples(sample_sums(ps_mex_col) > 0, ps_mex_col)
ps_mex_col <- prune_taxa(taxa_sums(ps_mex_col) > 0, ps_mex_col)
#to have the X10 after X9 instead of X1, X10
# order colony levels numerically so X10 comes after X9
sd_mex <- data.frame(sample_data(ps_mex_col))

col_order <- unique(sd_mex$colony)[order(as.numeric(sub("X","", unique(sd_mex$colony))))]

sample_data(ps_mex_col)$colony <- factor(sample_data(ps_mex_col)$colony, levels = col_order)

ord_mex_col <- ordinate(ps_mex_col, method = "NMDS", distance = "unifrac", weighted = TRUE)

p_mex_col <- plot_ordination(
  ps_mex_col, ord_mex_col,
  color = "colony",
  shape = "organ"
) +
  geom_point(size = 1) +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    strip.background = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background  = element_rect(fill = "white", color = NA),
    axis.line = element_blank(),  # remove x/y-only lines
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.2),
    legend.position = "right"
  ) +
  guides(
    color = guide_legend(order = 1),
    shape = guide_legend(order = 2)
  ) + theme(plot.title = element_text(hjust = 0.5))+
  scale_shape_manual(values = c("crop" = 16, "midgut" = 17)) +
  ggtitle(expression(italic("M. mexicanus")))

p_mex_col
