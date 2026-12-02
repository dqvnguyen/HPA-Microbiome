# STATS (PERMANOVA, ANOSIM, and PERMDISP) -- using wUnifrac
library(phyloseq)
library(vegan)
library(dplyr)

# keep only species of interest  everywhere
focal_species <- c("arenarius", "depilis", "flaviceps", "mexicanus", "wheeleri", "mimicus")

# make sure ps_all only contains species of interest 
ps_all <- subset_samples(ps_rare, species %in% focal_species)

ps_all <- prune_samples(sample_sums(ps_all) > 0, ps_all)

ps_all <- prune_taxa(taxa_sums(ps_all) > 0, ps_all)


#get OTU table
OTU1 = as(otu_table(ps_all), "matrix")
if(taxa_are_rows(ps_all)){OTU1 <- t(OTU1)}
OTUdf = as.data.frame(OTU1)

# permanova using vegan
metadata_decontam <- read.csv("./decontam_over100_nophylumNA.csv")
colnames(metadata_decontam)[1] <- "Sample"

# keep only focal species in metadata
metadata_decontam <- subset(metadata_decontam, species %in% focal_species)

# keep metadata matched to ps_all
metadata_decontam <- subset(metadata_decontam, Sample %in% sample_names(ps_all))
metadata_decontam <- metadata_decontam[match(sample_names(ps_all), metadata_decontam$Sample), ]

## weighted unifrac distance matrix
weighted_unifrac = UniFrac(physeq = ps_all, weighted = TRUE, normalized = TRUE, parallel = TRUE, fast = TRUE)

# ACROSS SPP.

#1. Do species, caste, organ, and their interactions collectively structure microbiome composition -- test the three main grouping variables separately when doing PERMDISP:
# PERMDISP — species
disp_species <- betadisper(weighted_unifrac, metadata_decontam$species, type = "median", bias.adjust = TRUE)
permutest(disp_species, permutations = 999)

# PERMDISP — caste
disp_caste <- betadisper(weighted_unifrac, metadata_decontam$caste, type = "median", bias.adjust = TRUE)
permutest(disp_caste,permutations = 999)


# PERMDISP — organ
disp_organ <- betadisper(weighted_unifrac, metadata_decontam$organ, type = "median", bias.adjust = TRUE)
permutest(disp_organ, permutations = 999)

# PERMANOVA
adonis2(weighted_unifrac ~ species*caste*organ, data = metadata_decontam, permutations = 1000)

#2. Do replete crop microbiomes differ among species?
ps_all_replete_crops = subset_samples(ps_all, caste == "replete" & organ == "crop" & species %in% focal_species)
ps_all_replete_crops = prune_samples(sample_sums(ps_all_replete_crops) > 0, ps_all_replete_crops)
ps_all_replete_crops = prune_taxa(taxa_sums(ps_all_replete_crops) > 0, ps_all_replete_crops)

all_rc_met <- subset(metadata_decontam, caste == "replete" & organ == "crop" & species %in% focal_species)
all_rc_met <- all_rc_met[match(sample_names(ps_all_replete_crops), all_rc_met$Sample), ]

wuf_crops = UniFrac(physeq = ps_all_replete_crops, weighted = TRUE, normalized = TRUE, parallel = TRUE, fast = TRUE)

# PERMDISP
disp_crops_species <- betadisper(wuf_crops, group = all_rc_met$species, type = "median", bias.adjust = TRUE)
permutest(disp_crops_species, permutations = 999)

# PERMANOVA
adonis2(wuf_crops ~ species, data = all_rc_met, permutations = 1000)

# ANOSIM
anosim(wuf_crops,all_rc_met$species,permutations = 999)

#3. Do replete midgut microbiomes differ among species?
ps_all_replete_mid = subset_samples(ps_all, caste == "replete" & organ == "midgut" & species %in% focal_species)
ps_all_replete_mid = prune_samples(sample_sums(ps_all_replete_mid) > 0, ps_all_replete_mid)
ps_all_replete_mid = prune_taxa(taxa_sums(ps_all_replete_mid) > 0, ps_all_replete_mid)

all_rm_met <- subset(metadata_decontam, caste == "replete" & organ == "midgut" & species %in% focal_species)
all_rm_met <- all_rm_met[match(sample_names(ps_all_replete_mid), all_rm_met$Sample), ]

wuf_mid = UniFrac(physeq = ps_all_replete_mid, weighted = TRUE, normalized = TRUE, parallel = TRUE, fast = TRUE)

# PERMDISP
disp_mid_species <- betadisper(wuf_mid,group = all_rm_met$species, type = "median", bias.adjust = TRUE)
permutest(disp_mid_species, permutations = 999)

# PERMANOVA
adonis2(wuf_mid ~ species, data = all_rm_met, permutations = 1000)
# ANOSIM
anosim(wuf_mid, all_rm_met$species, permutations = 999)

##############   Spp. PAIRWISE COMPARISION ###############
#1. mexicanus vs depilis crop
ps_mex_dep_crop <- subset_samples(ps_all, organ == "crop" & species %in% c("mexicanus","depilis"))
dist_mex_dep_crop <- UniFrac(ps_mex_dep_crop, weighted=TRUE, normalized=TRUE)

meta_mex_dep_crop <- data.frame(sample_data(ps_mex_dep_crop))
meta_mex_dep_crop$Sample <- rownames(meta_mex_dep_crop)
meta_mex_dep_crop <- meta_mex_dep_crop[match(labels(dist_mex_dep_crop), meta_mex_dep_crop$Sample),]

# PERMDISP
disp_mex_dep_crop <- betadisper(dist_mex_dep_crop, group = meta_mex_dep_crop$species,type = "median", bias.adjust = TRUE)
permutest(disp_mex_dep_crop,permutations = 999)

#PERMANOVA
adonis2(dist_mex_dep_crop ~ species, data=meta_mex_dep_crop)
#ANOSIM
anosim(dist_mex_dep_crop, meta_mex_dep_crop$species)

#2. mexicanus vs wheeleri crop
ps_mex_whe_crop <- subset_samples(ps_all, organ == "crop" & species %in% c("mexicanus", "wheeleri"))

# Weighted UniFrac distance
dist_mex_whe_crop <- UniFrac(ps_mex_whe_crop, weighted = TRUE, normalized = TRUE)

# Metadata
meta_mex_whe_crop <- data.frame(sample_data(ps_mex_whe_crop))
meta_mex_whe_crop$Sample <- rownames(meta_mex_whe_crop)

meta_mex_whe_crop <- meta_mex_whe_crop[match(labels(dist_mex_whe_crop), meta_mex_whe_crop$Sample),]

# PERMDISP
disp_mex_whe_crop <- betadisper(dist_mex_whe_crop, group = meta_mex_whe_crop$species, type = "median", bias.adjust = TRUE)
permutest(disp_mex_whe_crop, permutations = 999)


# PERMANOVA
adonis2(dist_mex_whe_crop ~ species, data = meta_mex_whe_crop, permutations = 999)


# ANOSIM
anosim(dist_mex_whe_crop, meta_mex_whe_crop$species, permutations = 999)

#3. mexicanus vs flaviceps crop
ps_mex_fla_crop <- subset_samples(ps_all, organ == "crop" & species %in% c("mexicanus", "flaviceps"))

# Weighted UniFrac distance
dist_mex_fla_crop <- UniFrac(ps_mex_fla_crop, weighted = TRUE, normalized = TRUE)

# Metadata
meta_mex_fla_crop <- data.frame(sample_data(ps_mex_fla_crop))
meta_mex_fla_crop$Sample <- rownames(meta_mex_fla_crop)

meta_mex_fla_crop <- meta_mex_fla_crop[match(labels(dist_mex_fla_crop), meta_mex_fla_crop$Sample),]


# PERMDISP
disp_mex_fla_crop <- betadisper(dist_mex_fla_crop, group = meta_mex_fla_crop$species, type = "median", bias.adjust = TRUE)

set.seed(123)
permutest(disp_mex_fla_crop,permutations = 999)

# PERMANOVA
set.seed(123)
adonis2(dist_mex_fla_crop ~ species, data = meta_mex_fla_crop, permutations = 999)

# ANOSIM
set.seed(123)
anosim(dist_mex_fla_crop, meta_mex_fla_crop$species, permutations = 999)

#4. depilis vs wheeleri crop
ps_dep_whe_crop <- subset_samples(ps_all, organ == "crop" & species %in% c("depilis", "wheeleri"))

# Weighted UniFrac distance
dist_dep_whe_crop <- UniFrac(ps_dep_whe_crop, weighted = TRUE, normalized = TRUE)

# Metadata
meta_dep_whe_crop <- data.frame(sample_data(ps_dep_whe_crop))
meta_dep_whe_crop$Sample <- rownames(meta_dep_whe_crop)

meta_dep_whe_crop <- meta_dep_whe_crop[match(labels(dist_dep_whe_crop), meta_dep_whe_crop$Sample),]

# PERMDISP
disp_dep_whe_crop <- betadisper(dist_dep_whe_crop, group = meta_dep_whe_crop$species, type = "median", bias.adjust = TRUE)

set.seed(123)
permutest(disp_dep_whe_crop,permutations = 999)
# PERMANOVA
set.seed(123)
adonis2(dist_dep_whe_crop ~ species, data = meta_dep_whe_crop, permutations = 999)

# ANOSIM
set.seed(123)
anosim(dist_dep_whe_crop, meta_dep_whe_crop$species, permutations = 999)

#5. depilis vs flaviceps crop
ps_dep_fla_crop <- subset_samples(ps_all,organ == "crop" & species %in% c("depilis", "flaviceps"))

dist_dep_fla_crop <- UniFrac(ps_dep_fla_crop, weighted = TRUE,normalized = TRUE)

meta_dep_fla_crop <- data.frame(sample_data(ps_dep_fla_crop))
meta_dep_fla_crop$Sample <- rownames(meta_dep_fla_crop)

meta_dep_fla_crop <- meta_dep_fla_crop[match(labels(dist_dep_fla_crop), meta_dep_fla_crop$Sample),]

# PERMDISP
disp_dep_fla_crop <- betadisper(dist_dep_fla_crop, group = meta_dep_fla_crop$species, type = "median", bias.adjust = TRUE)

set.seed(123)
permutest(disp_dep_fla_crop, permutations = 999)

# PERMANOVA
set.seed(123)
adonis2(dist_dep_fla_crop ~ species, data = meta_dep_fla_crop, permutations = 999)

# ANOSIM
set.seed(123)
anosim(dist_dep_fla_crop, meta_dep_fla_crop$species, permutations = 999)

#6. wheeleri vs flaviceps crop
ps_whe_fla_crop <- subset_samples(ps_all, organ == "crop" & species %in% c("wheeleri","flaviceps"))

dist_whe_fla_crop <- UniFrac(ps_whe_fla_crop, weighted=TRUE, normalized=TRUE)

meta_whe_fla_crop <- data.frame(sample_data(ps_whe_fla_crop))
meta_whe_fla_crop$Sample <- rownames(meta_whe_fla_crop)
meta_whe_fla_crop <- meta_whe_fla_crop[match(labels(dist_whe_fla_crop), meta_whe_fla_crop$Sample),]

# PERMDISP
disp_whe_fla_crop <- betadisper(dist_whe_fla_crop, group = meta_whe_fla_crop$species,type = "median", bias.adjust = TRUE)
permutest(disp_whe_fla_crop,permutations = 999)

adonis2(dist_whe_fla_crop ~ species, data=meta_whe_fla_crop)
anosim(dist_whe_fla_crop, meta_whe_fla_crop$species)

#7. mexicanus vs depilis midgut
ps_mex_dep_mid <- subset_samples(ps_all, organ == "midgut" & species %in% c("mexicanus","depilis"))

dist_mex_dep_mid <- UniFrac(ps_mex_dep_mid, weighted=TRUE, normalized=TRUE)

meta_mex_dep_mid <- data.frame(sample_data(ps_mex_dep_mid))
meta_mex_dep_mid$Sample <- rownames(meta_mex_dep_mid)
meta_mex_dep_mid <- meta_mex_dep_mid[match(labels(dist_mex_dep_mid), meta_mex_dep_mid$Sample),]

# PERMDISP
disp_mex_dep_mid <- betadisper(dist_mex_dep_mid, group = meta_mex_dep_mid$species,type = "median", bias.adjust = TRUE)
permutest(disp_mex_dep_mid,permutations = 999)

adonis2(dist_mex_dep_mid ~ species, data=meta_mex_dep_mid)
anosim(dist_mex_dep_mid, meta_mex_dep_mid$species)

#8. mexicanus vs wheeleri midgut
ps_mex_whe_mid <- subset_samples(ps_all, organ == "midgut" & species %in% c("mexicanus","wheeleri"))
dist_mex_whe_mid <- UniFrac(ps_mex_whe_mid, weighted=TRUE, normalized=TRUE)

meta_mex_whe_mid <- data.frame(sample_data(ps_mex_whe_mid))
meta_mex_whe_mid$Sample <- rownames(meta_mex_whe_mid)
meta_mex_whe_mid <- meta_mex_whe_mid[match(labels(dist_mex_whe_mid), meta_mex_whe_mid$Sample),]

# PERMDISP
disp_mex_whe_mid <- betadisper(dist_mex_whe_mid, group = meta_mex_whe_mid$species,type = "median", bias.adjust = TRUE)
permutest(disp_mex_whe_mid,permutations = 999)

adonis2(dist_mex_whe_mid ~ species, data=meta_mex_whe_mid)
anosim(dist_mex_whe_mid, meta_mex_whe_mid$species)

#9. mexicanus vs flaviceps midgut
ps_mex_fla_mid <- subset_samples(ps_all, organ == "midgut" & species %in% c("mexicanus","flaviceps"))
dist_mex_fla_mid <- UniFrac(ps_mex_fla_mid, weighted=TRUE, normalized=TRUE)

meta_mex_fla_mid <- data.frame(sample_data(ps_mex_fla_mid))
meta_mex_fla_mid$Sample <- rownames(meta_mex_fla_mid)
meta_mex_fla_mid <- meta_mex_fla_mid[match(labels(dist_mex_fla_mid), meta_mex_fla_mid$Sample),]

# PERMDISP
disp_mex_fla_mid <- betadisper(dist_mex_fla_mid, group = meta_mex_fla_mid$species,type = "median", bias.adjust = TRUE)
permutest(disp_mex_fla_mid,permutations = 999)

adonis2(dist_mex_fla_mid ~ species, data=meta_mex_fla_mid)
anosim(dist_mex_fla_mid, meta_mex_fla_mid$species)

#10. depilis vs wheeleri midgut
ps_dep_whe_mid <- subset_samples(ps_all, organ == "midgut" & species %in% c("depilis","wheeleri"))
dist_dep_whe_mid <- UniFrac(ps_dep_whe_mid, weighted=TRUE, normalized=TRUE)

meta_dep_whe_mid <- data.frame(sample_data(ps_dep_whe_mid))
meta_dep_whe_mid$Sample <- rownames(meta_dep_whe_mid)
meta_dep_whe_mid <- meta_dep_whe_mid[match(labels(dist_dep_whe_mid), meta_dep_whe_mid$Sample),]
# PERMDISP
disp_dep_whe_mid <- betadisper(dist_dep_whe_mid, group = meta_dep_whe_mid$species,type = "median", bias.adjust = TRUE)
permutest(disp_dep_whe_mid,permutations = 999)

adonis2(dist_dep_whe_mid ~ species, data=meta_dep_whe_mid)
anosim(dist_dep_whe_mid, meta_dep_whe_mid$species)

#11. depilis vs flaviceps midgut
ps_dep_fla_mid <- subset_samples(ps_all, organ == "midgut" & species %in% c("depilis","flaviceps"))

dist_dep_fla_mid <- UniFrac(ps_dep_fla_mid, weighted=TRUE, normalized=TRUE)

meta_dep_fla_mid <- data.frame(sample_data(ps_dep_fla_mid))
meta_dep_fla_mid$Sample <- rownames(meta_dep_fla_mid)
meta_dep_fla_mid <- meta_dep_fla_mid[match(labels(dist_dep_fla_mid), meta_dep_fla_mid$Sample),]
# PERMDISP
disp_dep_fla_mid <- betadisper(dist_dep_fla_mid, group = meta_dep_fla_mid$species,type = "median", bias.adjust = TRUE)
permutest(disp_dep_fla_mid,permutations = 999)

adonis2(dist_dep_fla_mid ~ species, data=meta_dep_fla_mid)
anosim(dist_dep_fla_mid, meta_dep_fla_mid$species)

#12. wheeleri vs flaviceps midgut
ps_whe_fla_mid <- subset_samples(ps_all, organ == "midgut" & species %in% c("wheeleri","flaviceps"))
dist_whe_fla_mid <- UniFrac(ps_whe_fla_mid, weighted=TRUE, normalized=TRUE)

meta_whe_fla_mid <- data.frame(sample_data(ps_whe_fla_mid))
meta_whe_fla_mid$Sample <- rownames(meta_whe_fla_mid)
meta_whe_fla_mid <- meta_whe_fla_mid[match(labels(dist_whe_fla_mid), meta_whe_fla_mid$Sample),]
# PERMDISP
disp_whe_fla_mid <- betadisper(dist_whe_fla_mid, group = meta_whe_fla_mid$species,type = "median", bias.adjust = TRUE)
permutest(disp_whe_fla_mid,permutations = 999)

adonis2(dist_whe_fla_mid ~ species, data=meta_whe_fla_mid)
anosim(dist_whe_fla_mid, meta_whe_fla_mid$species)

#13. mexicanus vs arenarius crop
ps_mex_are_crop <- subset_samples(ps_all, organ == "crop" & species %in% c("mexicanus","arenarius"))
dist_mex_are_crop <- UniFrac(ps_mex_are_crop, weighted=TRUE, normalized=TRUE)

meta_mex_are_crop <- data.frame(sample_data(ps_mex_are_crop))
meta_mex_are_crop$Sample <- rownames(meta_mex_are_crop)
meta_mex_are_crop <- meta_mex_are_crop[match(labels(dist_mex_are_crop), meta_mex_are_crop$Sample),]
# PERMDISP
disp_mex_are_crop <- betadisper(dist_mex_are_crop, group = meta_mex_are_crop$species,type = "median", bias.adjust = TRUE)
permutest(disp_mex_are_crop,permutations = 999)

adonis2(dist_mex_are_crop ~ species, data=meta_mex_are_crop)
anosim(dist_mex_are_crop, meta_mex_are_crop$species)

#14. mexicanus vs mimicus crop
ps_mex_mim_crop <- subset_samples(ps_all, organ == "crop" & species %in% c("mexicanus","mimicus"))
dist_mex_mim_crop <- UniFrac(ps_mex_mim_crop, weighted=TRUE, normalized=TRUE)

meta_mex_mim_crop <- data.frame(sample_data(ps_mex_mim_crop))
meta_mex_mim_crop$Sample <- rownames(meta_mex_mim_crop)
meta_mex_mim_crop <- meta_mex_mim_crop[match(labels(dist_mex_mim_crop), meta_mex_mim_crop$Sample),]
# PERMDISP
disp_mex_mim_crop <- betadisper(dist_mex_mim_crop, group = meta_mex_mim_crop$species,type = "median", bias.adjust = TRUE)
permutest(disp_mex_mim_crop,permutations = 999)

adonis2(dist_mex_mim_crop ~ species, data=meta_mex_mim_crop)
anosim(dist_mex_mim_crop, meta_mex_mim_crop$species)

#15. depilis vs arenarius crop
ps_dep_are_crop <- subset_samples(ps_all, organ == "crop" & species %in% c("depilis","arenarius"))

dist_dep_are_crop <- UniFrac(ps_dep_are_crop, weighted=TRUE, normalized=TRUE)

meta_dep_are_crop <- data.frame(sample_data(ps_dep_are_crop))
meta_dep_are_crop$Sample <- rownames(meta_dep_are_crop)
meta_dep_are_crop <- meta_dep_are_crop[match(labels(dist_dep_are_crop), meta_dep_are_crop$Sample),]
# PERMDISP
disp_dep_are_crop <- betadisper(dist_dep_are_crop, group = meta_dep_are_crop$species,type = "median", bias.adjust = TRUE)
permutest(disp_dep_are_crop,permutations = 999)

adonis2(dist_dep_are_crop ~ species, data=meta_dep_are_crop)
anosim(dist_dep_are_crop, meta_dep_are_crop$species)

#16. depilis vs mimicus crop
ps_dep_mim_crop <- subset_samples(ps_all, organ == "crop" & species %in% c("depilis","mimicus"))

dist_dep_mim_crop <- UniFrac(ps_dep_mim_crop, weighted=TRUE, normalized=TRUE)

meta_dep_mim_crop <- data.frame(sample_data(ps_dep_mim_crop))
meta_dep_mim_crop$Sample <- rownames(meta_dep_mim_crop)
meta_dep_mim_crop <- meta_dep_mim_crop[match(labels(dist_dep_mim_crop), meta_dep_mim_crop$Sample),]
# PERMDISP
disp_dep_mim_crop <- betadisper(dist_dep_mim_crop, group = meta_dep_mim_crop$species,type = "median", bias.adjust = TRUE)
permutest(disp_dep_mim_crop,permutations = 999)

adonis2(dist_dep_mim_crop ~ species, data=meta_dep_mim_crop)
anosim(dist_dep_mim_crop, meta_dep_mim_crop$species)

#17. wheeleri vs arenarius crop
ps_whe_are_crop <- subset_samples(ps_all, organ == "crop" & species %in% c("wheeleri","arenarius"))

dist_whe_are_crop <- UniFrac(ps_whe_are_crop, weighted=TRUE, normalized=TRUE)

meta_whe_are_crop <- data.frame(sample_data(ps_whe_are_crop))
meta_whe_are_crop$Sample <- rownames(meta_whe_are_crop)
meta_whe_are_crop <- meta_whe_are_crop[match(labels(dist_whe_are_crop), meta_whe_are_crop$Sample),]
# PERMDISP
disp_whe_are_crop <- betadisper(dist_whe_are_crop, group = meta_whe_are_crop$species,type = "median", bias.adjust = TRUE)
permutest(disp_whe_are_crop,permutations = 999)

adonis2(dist_whe_are_crop ~ species, data=meta_whe_are_crop)
anosim(dist_whe_are_crop, meta_whe_are_crop$species)

#18. wheeleri vs mimicus crop
ps_whe_mim_crop <- subset_samples(ps_all, organ == "crop" & species %in% c("wheeleri","mimicus"))

dist_whe_mim_crop <- UniFrac(ps_whe_mim_crop, weighted=TRUE, normalized=TRUE)

meta_whe_mim_crop <- data.frame(sample_data(ps_whe_mim_crop))
meta_whe_mim_crop$Sample <- rownames(meta_whe_mim_crop)
meta_whe_mim_crop <- meta_whe_mim_crop[match(labels(dist_whe_mim_crop), meta_whe_mim_crop$Sample),]
# PERMDISP
disp_whe_mim_crop <- betadisper(dist_whe_mim_crop, group = meta_whe_mim_crop$species,type = "median", bias.adjust = TRUE)
permutest(disp_whe_mim_crop,permutations = 999)

adonis2(dist_whe_mim_crop ~ species, data=meta_whe_mim_crop)
anosim(dist_whe_mim_crop, meta_whe_mim_crop$species)

#19. flaviceps vs arenarius crop
ps_fla_are_crop <- subset_samples(ps_all, organ == "crop" & species %in% c("flaviceps","arenarius"))

dist_fla_are_crop <- UniFrac(ps_fla_are_crop, weighted=TRUE, normalized=TRUE)

meta_fla_are_crop <- data.frame(sample_data(ps_fla_are_crop))
meta_fla_are_crop$Sample <- rownames(meta_fla_are_crop)
meta_fla_are_crop <- meta_fla_are_crop[match(labels(dist_fla_are_crop), meta_fla_are_crop$Sample),]
# PERMDISP
disp_fla_are_crop <- betadisper(dist_fla_are_crop, group = meta_fla_are_crop$species,type = "median", bias.adjust = TRUE)
permutest(disp_fla_are_crop,permutations = 999)

adonis2(dist_fla_are_crop ~ species, data=meta_fla_are_crop)
anosim(dist_fla_are_crop, meta_fla_are_crop$species)

#20. flaviceps vs mimicus crop
ps_fla_mim_crop <- subset_samples(ps_all, organ == "crop" & species %in% c("flaviceps","mimicus"))

dist_fla_mim_crop <- UniFrac(ps_fla_mim_crop, weighted=TRUE, normalized=TRUE)

meta_fla_mim_crop <- data.frame(sample_data(ps_fla_mim_crop))
meta_fla_mim_crop$Sample <- rownames(meta_fla_mim_crop)
meta_fla_mim_crop <- meta_fla_mim_crop[match(labels(dist_fla_mim_crop), meta_fla_mim_crop$Sample),]
# PERMDISP
disp_fla_mim_crop <- betadisper(dist_fla_mim_crop, group = meta_fla_mim_crop$species,type = "median", bias.adjust = TRUE)
permutest(disp_fla_mim_crop,permutations = 999)

adonis2(dist_fla_mim_crop ~ species, data=meta_fla_mim_crop)
anosim(dist_fla_mim_crop, meta_fla_mim_crop$species)

#21. arenarius vs mimicus crop
ps_are_mim_crop <- subset_samples(ps_all, organ == "crop" & species %in% c("arenarius","mimicus"))

dist_are_mim_crop <- UniFrac(ps_are_mim_crop, weighted=TRUE, normalized=TRUE)

meta_are_mim_crop <- data.frame(sample_data(ps_are_mim_crop))
meta_are_mim_crop$Sample <- rownames(meta_are_mim_crop)
meta_are_mim_crop <- meta_are_mim_crop[match(labels(dist_are_mim_crop), meta_are_mim_crop$Sample),]
# PERMDISP
disp_are_mim_crop <- betadisper(dist_are_mim_crop, group = meta_are_mim_crop$species,type = "median", bias.adjust = TRUE)
permutest(disp_are_mim_crop,permutations = 999)

adonis2(dist_are_mim_crop ~ species, data=meta_are_mim_crop)
anosim(dist_are_mim_crop, meta_are_mim_crop$species)

#22. mexicanus vs arenarius midgut
ps_mex_are_mid <- subset_samples(ps_all, organ == "midgut" & species %in% c("mexicanus","arenarius"))
dist_mex_are_mid <- UniFrac(ps_mex_are_mid, weighted=TRUE, normalized=TRUE)

meta_mex_are_mid <- data.frame(sample_data(ps_mex_are_mid))
meta_mex_are_mid$Sample <- rownames(meta_mex_are_mid)
meta_mex_are_mid <- meta_mex_are_mid[match(labels(dist_mex_are_mid), meta_mex_are_mid$Sample),]
# PERMDISP
disp_mex_are_mid <- betadisper(dist_mex_are_mid, group = meta_mex_are_mid$species,type = "median", bias.adjust = TRUE)
permutest(disp_mex_are_mid,permutations = 999)

adonis2(dist_mex_are_mid ~ species, data=meta_mex_are_mid)
anosim(dist_mex_are_mid, meta_mex_are_mid$species)

#23. mexicanus vs mimicus midgut
ps_mex_mim_mid <- subset_samples(ps_all, organ == "midgut" & species %in% c("mexicanus","mimicus"))
dist_mex_mim_mid <- UniFrac(ps_mex_mim_mid, weighted=TRUE, normalized=TRUE)

meta_mex_mim_mid <- data.frame(sample_data(ps_mex_mim_mid))
meta_mex_mim_mid$Sample <- rownames(meta_mex_mim_mid)
meta_mex_mim_mid <- meta_mex_mim_mid[match(labels(dist_mex_mim_mid), meta_mex_mim_mid$Sample),]
# PERMDISP
disp_mex_mim_mid <- betadisper(dist_mex_mim_mid, group = meta_mex_mim_mid$species,type = "median", bias.adjust = TRUE)
permutest(disp_mex_mim_mid,permutations = 999)

adonis2(dist_mex_mim_mid ~ species, data=meta_mex_mim_mid)
anosim(dist_mex_mim_mid, meta_mex_mim_mid$species)

#24. depilis vs arenarius midgut
ps_dep_are_mid <- subset_samples(ps_all, organ == "midgut" & species %in% c("depilis","arenarius"))
dist_dep_are_mid <- UniFrac(ps_dep_are_mid, weighted=TRUE, normalized=TRUE)

meta_dep_are_mid <- data.frame(sample_data(ps_dep_are_mid))
meta_dep_are_mid$Sample <- rownames(meta_dep_are_mid)
meta_dep_are_mid <- meta_dep_are_mid[match(labels(dist_dep_are_mid), meta_dep_are_mid$Sample),]
# PERMDISP
disp_dep_are_mid <- betadisper(dist_dep_are_mid, group = meta_dep_are_mid$species,type = "median", bias.adjust = TRUE)
permutest(disp_dep_are_mid,permutations = 999)

adonis2(dist_dep_are_mid ~ species, data=meta_dep_are_mid)
anosim(dist_dep_are_mid, meta_dep_are_mid$species)

#25. depilis vs mimicus midgut
ps_dep_mim_mid <- subset_samples(ps_all, organ == "midgut" & species %in% c("depilis","mimicus"))

dist_dep_mim_mid <- UniFrac(ps_dep_mim_mid, weighted=TRUE, normalized=TRUE)

meta_dep_mim_mid <- data.frame(sample_data(ps_dep_mim_mid))
meta_dep_mim_mid$Sample <- rownames(meta_dep_mim_mid)
meta_dep_mim_mid <- meta_dep_mim_mid[match(labels(dist_dep_mim_mid), meta_dep_mim_mid$Sample),]
# PERMDISP
disp_dep_mim_mid <- betadisper(dist_dep_mim_mid, group = meta_dep_mim_mid$species,type = "median", bias.adjust = TRUE)
permutest(disp_dep_mim_mid,permutations = 999)

adonis2(dist_dep_mim_mid ~ species, data=meta_dep_mim_mid)
anosim(dist_dep_mim_mid, meta_dep_mim_mid$species)

#26. wheeleri vs arenarius midgut
ps_whe_are_mid <- subset_samples(ps_all, organ == "midgut" & species %in% c("wheeleri","arenarius"))
dist_whe_are_mid <- UniFrac(ps_whe_are_mid, weighted=TRUE, normalized=TRUE)

meta_whe_are_mid <- data.frame(sample_data(ps_whe_are_mid))
meta_whe_are_mid$Sample <- rownames(meta_whe_are_mid)
meta_whe_are_mid <- meta_whe_are_mid[match(labels(dist_whe_are_mid), meta_whe_are_mid$Sample),]
# PERMDISP
disp_whe_are_mid <- betadisper(dist_whe_are_mid, group = meta_whe_are_mid$species,type = "median", bias.adjust = TRUE)
permutest(disp_whe_are_mid,permutations = 999)

adonis2(dist_whe_are_mid ~ species, data=meta_whe_are_mid)
anosim(dist_whe_are_mid, meta_whe_are_mid$species)

#27. wheeleri vs mimicus midgut
ps_whe_mim_mid <- subset_samples(ps_all, organ == "midgut" & species %in% c("wheeleri","mimicus"))
dist_whe_mim_mid <- UniFrac(ps_whe_mim_mid, weighted=TRUE, normalized=TRUE)

meta_whe_mim_mid <- data.frame(sample_data(ps_whe_mim_mid))
meta_whe_mim_mid$Sample <- rownames(meta_whe_mim_mid)
meta_whe_mim_mid <- meta_whe_mim_mid[match(labels(dist_whe_mim_mid), meta_whe_mim_mid$Sample),]
# PERMDISP
disp_whe_mim_mid <- betadisper(dist_whe_mim_mid, group = meta_whe_mim_mid$species,type = "median", bias.adjust = TRUE)
permutest(disp_whe_mim_mid,permutations = 999)

adonis2(dist_whe_mim_mid ~ species, data=meta_whe_mim_mid)
anosim(dist_whe_mim_mid, meta_whe_mim_mid$species)

#28. flaviceps vs arenarius midgut
ps_fla_are_mid <- subset_samples(ps_all, organ == "midgut" & species %in% c("flaviceps","arenarius"))
dist_fla_are_mid <- UniFrac(ps_fla_are_mid, weighted=TRUE, normalized=TRUE)

meta_fla_are_mid <- data.frame(sample_data(ps_fla_are_mid))
meta_fla_are_mid$Sample <- rownames(meta_fla_are_mid)
meta_fla_are_mid <- meta_fla_are_mid[match(labels(dist_fla_are_mid), meta_fla_are_mid$Sample),]
# PERMDISP
disp_fla_are_mid <- betadisper(dist_fla_are_mid, group = meta_fla_are_mid$species,type = "median", bias.adjust = TRUE)
permutest(disp_fla_are_mid,permutations = 999)

adonis2(dist_fla_are_mid ~ species, data=meta_fla_are_mid)
anosim(dist_fla_are_mid, meta_fla_are_mid$species)

#29. flaviceps vs mimicus midgut
ps_fla_mim_mid <- subset_samples(ps_all, organ == "midgut" & species %in% c("flaviceps","mimicus"))

dist_fla_mim_mid <- UniFrac(ps_fla_mim_mid, weighted=TRUE, normalized=TRUE)

meta_fla_mim_mid <- data.frame(sample_data(ps_fla_mim_mid))
meta_fla_mim_mid$Sample <- rownames(meta_fla_mim_mid)
meta_fla_mim_mid <- meta_fla_mim_mid[match(labels(dist_fla_mim_mid), meta_fla_mim_mid$Sample),]
# PERMDISP
disp_fla_mim_mid <- betadisper(dist_fla_mim_mid, group = meta_fla_mim_mid$species,type = "median", bias.adjust = TRUE)
permutest(disp_fla_mim_mid,permutations = 999)

adonis2(dist_fla_mim_mid ~ species, data=meta_fla_mim_mid)
anosim(dist_fla_mim_mid, meta_fla_mim_mid$species)

#30. arenarius vs mimicus midgut
ps_are_mim_mid <- subset_samples(ps_all, organ == "midgut" & species %in% c("arenarius","mimicus"))
dist_are_mim_mid <- UniFrac(ps_are_mim_mid, weighted=TRUE, normalized=TRUE)

meta_are_mim_mid <- data.frame(sample_data(ps_are_mim_mid))
meta_are_mim_mid$Sample <- rownames(meta_are_mim_mid)
meta_are_mim_mid <- meta_are_mim_mid[match(labels(dist_are_mim_mid), meta_are_mim_mid$Sample),]
# PERMDISP
disp_are_mim_mid <- betadisper(dist_are_mim_mid, group = meta_are_mim_mid$species,type = "median", bias.adjust = TRUE)
permutest(disp_are_mim_mid,permutations = 999)

adonis2(dist_are_mim_mid ~ species, data=meta_are_mim_mid)
anosim(dist_are_mim_mid, meta_are_mim_mid$species)


# Across colonies 
##################
#1.  Do M. mexicanus replete crop differ between 2022, 2023, and 2025?
ps_mex_rc_year <- subset_samples(ps_all, species == "mexicanus" & caste == "replete" & organ == "crop")
ps_mex_rc_year <- prune_taxa(taxa_sums(ps_mex_rc_year) > 0, ps_mex_rc_year)
meta_mex_rc_year <- subset(metadata_decontam, species == "mexicanus" & caste == "replete" & organ == "crop")
meta_mex_rc_year <- meta_mex_rc_year[match(sample_names(ps_mex_rc_year), meta_mex_rc_year$Sample), ]
table(meta_mex_rc_year$collection_time)
wuf_mex_rc_year <- UniFrac(physeq = ps_mex_rc_year, weighted = TRUE, normalized = TRUE, parallel = TRUE, fast = TRUE)
# PERMDISP
disp_mex_rc_year <- betadisper(wuf_mex_rc_year, group = meta_mex_rc_year$collection_time, type = "median", bias.adjust = TRUE)
permutest(disp_mex_rc_year,permutations = 999)

adonis2(wuf_mex_rc_year ~ collection_time, data = meta_mex_rc_year, permutations = 1000)
anosim(wuf_mex_rc_year, grouping = meta_mex_rc_year$collection_time, permutations = 999)

#2.  Do M. mexicanus replete midgut differ between 2022, 2023, 2025?
ps_mex_rm_year <- subset_samples(ps_all, species == "mexicanus" & caste == "replete" & organ == "midgut")
ps_mex_rm_year <- prune_taxa(taxa_sums(ps_mex_rm_year) > 0, ps_mex_rm_year)
meta_mex_rm_year <- subset(metadata_decontam, species == "mexicanus" & caste == "replete" & organ == "midgut")
meta_mex_rm_year <- meta_mex_rm_year[match(sample_names(ps_mex_rm_year), meta_mex_rm_year$Sample), ]
table(meta_mex_rm_year$collection_time)
wuf_mex_rm_year <- UniFrac(physeq = ps_mex_rm_year, weighted = TRUE, normalized = TRUE, parallel = TRUE, fast = TRUE)
#PERMDISP
disp_mex_rm_year <- betadisper(wuf_mex_rm_year,group = meta_mex_rm_year$collection_time, type = "median", bias.adjust = TRUE)
permutest(disp_mex_rm_year, permutations = 999)

#PERMANOVA 
adonis2(wuf_mex_rm_year ~ collection_time, data = meta_mex_rm_year, permutations = 1000)
anosim(wuf_mex_rm_year, grouping = meta_mex_rm_year$collection_time, permutations = 999)

#pairwise collection_time 
#A. july_2022 vs august_2023
ps_mex_rc_22_23 <- subset_samples(
  ps_all,
  species == "mexicanus" &
    caste == "replete" &
    organ == "crop" &
    collection_time %in% c("july_2022", "august_2023"))
ps_mex_rc_22_23 <- prune_taxa(taxa_sums(ps_mex_rc_22_23) > 0, ps_mex_rc_22_23)

meta_mex_rc_22_23 <- subset(
  metadata_decontam,
  species == "mexicanus" &
    caste == "replete" &
    organ == "crop" &
    collection_time %in% c("july_2022", "august_2023"))
meta_mex_rc_22_23 <- meta_mex_rc_22_23[match(sample_names(ps_mex_rc_22_23), meta_mex_rc_22_23$Sample), ]
table(meta_mex_rc_22_23$collection_time)

wuf_mex_rc_22_23 <- UniFrac(physeq = ps_mex_rc_22_23, weighted = TRUE, normalized = TRUE, parallel = TRUE, fast = TRUE)
#PERMDISP
disp_mex_rc_22_23 <- betadisper(wuf_mex_rc_22_23,group = meta_mex_rc_22_23$collection_time, type = "median", bias.adjust = TRUE)
permutest(disp_mex_rc_22_23, permutations = 999)

#PERMANOVA and ANOSIM
adonis2(wuf_mex_rc_22_23 ~ collection_time, data = meta_mex_rc_22_23, permutations = 1000)
anosim(wuf_mex_rc_22_23, grouping = meta_mex_rc_22_23$collection_time, permutations = 999)

#B. july_2022 vs july_2025
ps_mex_rc_22_25 <- subset_samples(
  ps_all,
  species == "mexicanus" &
    caste == "replete" &
    organ == "crop" &
    collection_time %in% c("july_2022", "july_2025")
)
ps_mex_rc_22_25 <- prune_taxa(taxa_sums(ps_mex_rc_22_25) > 0, ps_mex_rc_22_25)

meta_mex_rc_22_25 <- subset(metadata_decontam, species == "mexicanus" & caste == "replete" & organ == "crop" & collection_time %in% c("july_2022", "july_2025"))
meta_mex_rc_22_25 <- meta_mex_rc_22_25[match(sample_names(ps_mex_rc_22_25), meta_mex_rc_22_25$Sample), ]

table(meta_mex_rc_22_25$collection_time)

wuf_mex_rc_22_25 <- UniFrac(physeq = ps_mex_rc_22_25,weighted = TRUE, normalized = TRUE, parallel = TRUE, fast = TRUE)

#PERMDISP
disp_mex_rc_22_25 <- betadisper(wuf_mex_rc_22_25,group = meta_mex_rc_22_25$collection_time, type = "median", bias.adjust = TRUE)
permutest(disp_mex_rc_22_25, permutations = 999)

adonis2(wuf_mex_rc_22_25 ~ collection_time, data = meta_mex_rc_22_25, permutations = 1000)
anosim(wuf_mex_rc_22_25, grouping = meta_mex_rc_22_25$collection_time, permutations = 999)

#C.august_2023 vs july_2025
ps_mex_rc_23_25 <- subset_samples(
  ps_all,
  species == "mexicanus" &
    caste == "replete" &
    organ == "crop" &
    collection_time %in% c("august_2023", "july_2025")
)
ps_mex_rc_23_25 <- prune_taxa(taxa_sums(ps_mex_rc_23_25) > 0, ps_mex_rc_23_25)

meta_mex_rc_23_25 <- subset(
  metadata_decontam,
  species == "mexicanus" &
    caste == "replete" &
    organ == "crop" &
    collection_time %in% c("august_2023", "july_2025")
)
meta_mex_rc_23_25 <- meta_mex_rc_23_25[match(sample_names(ps_mex_rc_23_25), meta_mex_rc_23_25$Sample), ]

table(meta_mex_rc_23_25$collection_time)

wuf_mex_rc_23_25 <- UniFrac(
  physeq = ps_mex_rc_23_25,
  weighted = TRUE,
  normalized = TRUE,
  parallel = TRUE,
  fast = TRUE)

#PERMDISP
disp_mex_rc_23_25 <- betadisper(wuf_mex_rc_23_25,group = meta_mex_rc_23_25$collection_time, type = "median", bias.adjust = TRUE)
permutest(disp_mex_rc_23_25, permutations = 999)

adonis2(wuf_mex_rc_23_25 ~ collection_time, data = meta_mex_rc_23_25, permutations = 1000)
anosim(wuf_mex_rc_23_25, grouping = meta_mex_rc_23_25$collection_time, permutations = 999)

#D.july_2022 vs august_2023 replete midgut
ps_mex_rm_22_23 <- subset_samples(
  ps_all,
  species == "mexicanus" &
    caste == "replete" &
    organ == "midgut" &
    collection_time %in% c("july_2022", "august_2023")
)
ps_mex_rm_22_23 <- prune_taxa(taxa_sums(ps_mex_rm_22_23) > 0, ps_mex_rm_22_23)

meta_mex_rm_22_23 <- subset(
  metadata_decontam,
  species == "mexicanus" &
    caste == "replete" &
    organ == "midgut" &
    collection_time %in% c("july_2022", "august_2023")
)
meta_mex_rm_22_23 <- meta_mex_rm_22_23[match(sample_names(ps_mex_rm_22_23), meta_mex_rm_22_23$Sample), ]

table(meta_mex_rm_22_23$collection_time)

wuf_mex_rm_22_23 <- UniFrac(
  physeq = ps_mex_rm_22_23,
  weighted = TRUE,
  normalized = TRUE,
  parallel = TRUE,
  fast = TRUE
)
#PERMDISP
disp_mex_rm_22_23 <- betadisper(wuf_mex_rm_22_23,group = meta_mex_rm_22_23$collection_time, type = "median", bias.adjust = TRUE)
permutest(disp_mex_rm_22_23, permutations = 999)

adonis2(wuf_mex_rm_22_23 ~ collection_time, data = meta_mex_rm_22_23, permutations = 1000)
anosim(wuf_mex_rm_22_23, grouping = meta_mex_rm_22_23$collection_time, permutations = 999)


#E. july_2022 vs july_2025 replete midgut
ps_mex_rm_22_25 <- subset_samples(
  ps_all,
  species == "mexicanus" &
    caste == "replete" &
    organ == "midgut" &
    collection_time %in% c("july_2022", "july_2025")
)
ps_mex_rm_22_25 <- prune_taxa(taxa_sums(ps_mex_rm_22_25) > 0, ps_mex_rm_22_25)

meta_mex_rm_22_25 <- subset(
  metadata_decontam,
  species == "mexicanus" &
    caste == "replete" &
    organ == "midgut" &
    collection_time %in% c("july_2022", "july_2025")
)
meta_mex_rm_22_25 <- meta_mex_rm_22_25[match(sample_names(ps_mex_rm_22_25), meta_mex_rm_22_25$Sample), ]

table(meta_mex_rm_22_25$collection_time)

wuf_mex_rm_22_25 <- UniFrac(
  physeq = ps_mex_rm_22_25,
  weighted = TRUE,
  normalized = TRUE,
  parallel = TRUE,
  fast = TRUE
)
#PERMDISP
disp_mex_rm_22_25 <- betadisper(wuf_mex_rm_22_25,group = meta_mex_rm_22_25$collection_time, type = "median", bias.adjust = TRUE)
permutest(disp_mex_rm_22_25, permutations = 999)

adonis2(wuf_mex_rm_22_25 ~ collection_time, data = meta_mex_rm_22_25, permutations = 1000)
anosim(wuf_mex_rm_22_25, grouping = meta_mex_rm_22_25$collection_time, permutations = 999)


#F. august_2023 vs july_2025 replete midgut
ps_mex_rm_23_25 <- subset_samples(
  ps_all,
  species == "mexicanus" &
    caste == "replete" &
    organ == "midgut" &
    collection_time %in% c("august_2023", "july_2025")
)
ps_mex_rm_23_25 <- prune_taxa(taxa_sums(ps_mex_rm_23_25) > 0, ps_mex_rm_23_25)

meta_mex_rm_23_25 <- subset(
  metadata_decontam,
  species == "mexicanus" &
    caste == "replete" &
    organ == "midgut" &
    collection_time %in% c("august_2023", "july_2025")
)
meta_mex_rm_23_25 <- meta_mex_rm_23_25[match(sample_names(ps_mex_rm_23_25), meta_mex_rm_23_25$Sample), ]

table(meta_mex_rm_23_25$collection_time)

wuf_mex_rm_23_25 <- UniFrac(
  physeq = ps_mex_rm_23_25,
  weighted = TRUE,
  normalized = TRUE,
  parallel = TRUE,
  fast = TRUE
)

#PERMDISP
disp_mex_rm_23_25 <- betadisper(wuf_mex_rm_23_25,group = meta_mex_rm_23_25$collection_time, type = "median", bias.adjust = TRUE)
permutest(disp_mex_rm_23_25, permutations = 999)

adonis2(wuf_mex_rm_23_25 ~ collection_time, data = meta_mex_rm_23_25, permutations = 1000)
anosim(wuf_mex_rm_23_25, grouping = meta_mex_rm_23_25$collection_time, permutations = 999)

#COLONY COMPARISONS CONT...

#3. Within M. mexicanus crops, do colonies differ?
ps_mex_col_crop <- subset_samples(ps_all, species == "mexicanus" & organ == "crop" & caste != "queen" & caste != "alate" & caste != "brood")
ps_mex_col_crop <- prune_taxa(taxa_sums(ps_mex_col_crop) > 0, ps_mex_col_crop)
metadata_mex_col_crop <- subset(metadata_decontam, species == "mexicanus" & organ == "crop" & caste != "queen" & caste != "alate" & caste != "brood")
metadata_mex_col_crop <- metadata_mex_col_crop[match(sample_names(ps_mex_col_crop), metadata_mex_col_crop$Sample), ]
wuf_mex_col_crop <- UniFrac(physeq = ps_mex_col_crop, weighted = TRUE, normalized = TRUE, parallel = TRUE, fast = TRUE)
# PERMDISP
disp_mex_col_crop <- betadisper(wuf_mex_col_crop, group = metadata_mex_col_crop$colony, type = "median", bias.adjust = TRUE)
permutest(disp_mex_col_crop, permutations = 999)

adonis2(wuf_mex_col_crop ~ colony, data = metadata_mex_col_crop, permutations = 1000) 
anosim(wuf_mex_col_crop, metadata_mex_col_crop$colony, permutations = 999)

#4. Within M. mexicanus midguts, do colonies differ?
ps_mex_col_mid <- subset_samples(ps_all, species == "mexicanus" & organ == "midgut" & caste != "queen" & caste != "alate" & caste != "brood")
ps_mex_col_mid <- prune_taxa(taxa_sums(ps_mex_col_mid) > 0, ps_mex_col_mid)
metadata_mex_col_mid <- subset(metadata_decontam, species == "mexicanus" & organ == "midgut" & caste != "queen" & caste != "alate" & caste != "brood")
metadata_mex_col_mid <- metadata_mex_col_mid[match(sample_names(ps_mex_col_mid), metadata_mex_col_mid$Sample), ]
wuf_mex_col_mid <- UniFrac(physeq = ps_mex_col_mid, weighted = TRUE, normalized = TRUE, parallel = TRUE, fast = TRUE)
#PERMDISP
disp_mex_col_mid <- betadisper(wuf_mex_col_mid, metadata_mex_col_mid$colony, type = "median", bias.adjust = TRUE)
permutest(disp_mex_col_mid, permutations = 999)

adonis2(wuf_mex_col_mid ~ colony, data = metadata_mex_col_mid, permutations = 1000) 
anosim(wuf_mex_col_mid, metadata_mex_col_mid$colony, permutations = 999)

#5. Within M. depilis crops, do colonies differ?
ps_dep_col_crop <- subset_samples(ps_all, species == "depilis" & organ == "crop" & caste != "queen" & caste != "alate" & caste != "brood")
ps_dep_col_crop <- prune_taxa(taxa_sums(ps_dep_col_crop) > 0, ps_dep_col_crop)
metadata_dep_col_crop <- subset(metadata_decontam, species == "depilis" & organ == "crop" & caste != "queen" & caste != "alate" & caste != "brood")
metadata_dep_col_crop <- metadata_dep_col_crop[match(sample_names(ps_dep_col_crop), metadata_dep_col_crop$Sample), ]
wuf_dep_col_crop <- UniFrac(physeq = ps_dep_col_crop, weighted = TRUE, normalized = TRUE, parallel = TRUE, fast = TRUE)

# PERMDISP
disp_dep_col_crop <- betadisper(
  wuf_dep_col_crop,
  group = metadata_dep_col_crop$colony,
  type = "median",
  bias.adjust = FALSE)

permutest(disp_dep_col_crop, permutations = 999)

adonis2(wuf_dep_col_crop ~ colony, data = metadata_dep_col_crop, permutations = 1000) 
anosim(wuf_dep_col_crop, metadata_dep_col_crop$colony, permutations = 999)

#6. Within M. depilis midguts, do colonies differ?
ps_dep_col_mid <- subset_samples(ps_all, species == "depilis" & organ == "midgut" & caste != "queen" & caste != "alate" & caste != "brood")
ps_dep_col_mid <- prune_taxa(taxa_sums(ps_dep_col_mid) > 0, ps_dep_col_mid)
metadata_dep_col_mid <- subset(metadata_decontam, species == "depilis" & organ == "midgut" & caste != "queen" & caste != "alate" & caste != "brood")
metadata_dep_col_mid <- metadata_dep_col_mid[match(sample_names(ps_dep_col_mid), metadata_dep_col_mid$Sample), ]
wuf_dep_col_mid <- UniFrac(physeq = ps_dep_col_mid, weighted = TRUE, normalized = TRUE, parallel = TRUE, fast = TRUE)
# PERMDISP
disp_dep_col_mid <- betadisper(wuf_dep_col_mid, group = metadata_dep_col_mid$colony, type = "median", bias.adjust = TRUE)
permutest(disp_dep_col_mid, permutations = 999)

adonis2(wuf_dep_col_mid ~ colony, data = metadata_dep_col_mid, permutations = 1000) 
anosim(wuf_dep_col_mid, metadata_dep_col_mid$colony, permutations = 999)

#7. Within M. flaviceps crops, do colonies differ?
ps_flav_col_crop <- subset_samples(ps_all, species == "flaviceps" & organ == "crop" & caste != "queen" & caste != "alate" & caste != "brood")
ps_flav_col_crop <- prune_taxa(taxa_sums(ps_flav_col_crop) > 0, ps_flav_col_crop)
metadata_flav_col_crop <- subset(metadata_decontam, species == "flaviceps" & organ == "crop" & caste != "queen" & caste != "alate" & caste != "brood")
metadata_flav_col_crop <- metadata_flav_col_crop[match(sample_names(ps_flav_col_crop), metadata_flav_col_crop$Sample), ]
wuf_flav_col_crop <- UniFrac(physeq = ps_flav_col_crop, weighted = TRUE, normalized = TRUE, parallel = TRUE, fast = TRUE)
# PERMDISP
disp_flav_col_crop <- betadisper(wuf_flav_col_crop, group = metadata_flav_col_crop$colony, type = "median", bias.adjust = TRUE)
permutest(disp_flav_col_crop, permutations = 999)

adonis2(wuf_flav_col_crop ~ colony, data = metadata_flav_col_crop, permutations = 1000) 
anosim(wuf_flav_col_crop, metadata_flav_col_crop$colony, permutations = 999)

#8. Within M. flaviceps midguts, do colonies differ?
ps_flav_col_mid <- subset_samples(ps_all, species == "flaviceps" & organ == "midgut" & caste != "queen" & caste != "alate" & caste != "brood")
ps_flav_col_mid <- prune_taxa(taxa_sums(ps_flav_col_mid) > 0, ps_flav_col_mid)
metadata_flav_col_mid <- subset(metadata_decontam, species == "flaviceps" & organ == "midgut" & caste != "queen" & caste != "alate" & caste != "brood")
metadata_flav_col_mid <- metadata_flav_col_mid[match(sample_names(ps_flav_col_mid), metadata_flav_col_mid$Sample), ]
wuf_flav_col_mid <- UniFrac(physeq = ps_flav_col_mid, weighted = TRUE, normalized = TRUE, parallel = TRUE, fast = TRUE)
# PERMDISP not evaluated because one colony was represented by only one sample (V2, n = 1).
#disp_flav_col_mid <- betadisper(wuf_flav_col_mid, group = metadata_flav_col_mid$colony, type = "median", bias.adjust = TRUE)
#permutest(disp_flav_col_mid, permutations = 999)

adonis2(wuf_flav_col_mid ~ colony, data = metadata_flav_col_mid, permutations = 1000) 
anosim(wuf_flav_col_mid, metadata_flav_col_mid$colony, permutations = 999)

#9. Within M. wheeleri crops, do colonies differ?
ps_whe_col_crop <- subset_samples(ps_all, species == "wheeleri" & organ == "crop" & caste != "queen" & caste != "alate" & caste != "brood")
ps_whe_col_crop <- prune_taxa(taxa_sums(ps_whe_col_crop) > 0, ps_whe_col_crop)
metadata_whe_col_crop <- subset(metadata_decontam, species == "wheeleri" & organ == "crop" & caste != "queen" & caste != "alate" & caste != "brood")
metadata_whe_col_crop <- metadata_whe_col_crop[match(sample_names(ps_whe_col_crop), metadata_whe_col_crop$Sample), ]
wuf_whe_col_crop <- UniFrac(physeq = ps_whe_col_crop, weighted = TRUE, normalized = TRUE, parallel = TRUE, fast = TRUE)
# PERMDISP
disp_whe_col_crop <- betadisper(wuf_whe_col_crop, group = metadata_whe_col_crop$colony, type = "median", bias.adjust = TRUE)
permutest(disp_whe_col_crop, permutations = 999)

adonis2(wuf_whe_col_crop ~ colony, data = metadata_whe_col_crop, permutations = 1000) 
anosim(wuf_whe_col_crop, metadata_whe_col_crop$colony, permutations = 999)

#10. Within M. wheeleri midguts, do colonies differ?
ps_whe_col_mid <- subset_samples(ps_all, species == "wheeleri" & organ == "midgut" & caste != "queen" & caste != "alate" & caste != "brood")
ps_whe_col_mid <- prune_taxa(taxa_sums(ps_whe_col_mid) > 0, ps_whe_col_mid)
metadata_whe_col_mid <- subset(metadata_decontam, species == "wheeleri" & organ == "midgut" & caste != "queen" & caste != "alate" & caste != "brood")
metadata_whe_col_mid <- metadata_whe_col_mid[match(sample_names(ps_whe_col_mid), metadata_whe_col_mid$Sample), ]
wuf_whe_col_mid <- UniFrac(physeq = ps_whe_col_mid, weighted = TRUE, normalized = TRUE, parallel = TRUE, fast = TRUE)
# PERMDISP
disp_whe_col_mid <- betadisper(wuf_whe_col_mid, group = metadata_whe_col_mid$colony, type = "median", bias.adjust = TRUE)
permutest(disp_whe_col_mid, permutations = 999)

adonis2(wuf_whe_col_mid ~ colony, data = metadata_whe_col_mid, permutations = 1000) 
anosim(wuf_whe_col_mid, metadata_whe_col_mid$colony, permutations = 999)

#11. Within M. arenarius crops, do colonies differ?
ps_are_col_crop <- subset_samples(ps_all, species == "arenarius" & organ == "crop" & caste != "queen" & caste != "alate" & caste != "brood")
ps_are_col_crop <- prune_taxa(taxa_sums(ps_are_col_crop) > 0, ps_are_col_crop)
metadata_are_col_crop <- subset(metadata_decontam, species == "arenarius" & organ == "crop" & caste != "queen" & caste != "alate" & caste != "brood")
metadata_are_col_crop <- metadata_are_col_crop[match(sample_names(ps_are_col_crop), metadata_are_col_crop$Sample), ]
wuf_are_col_crop <- UniFrac(physeq = ps_are_col_crop, weighted = TRUE, normalized = TRUE, parallel = TRUE, fast = TRUE)
# PERMDISP
disp_are_col_crop <- betadisper(wuf_are_col_crop, group = metadata_are_col_crop$colony, type = "median", bias.adjust = TRUE)
permutest(disp_are_col_crop, permutations = 999)

adonis2(wuf_are_col_crop ~ colony, data = metadata_are_col_crop, permutations = 1000) 
anosim(wuf_are_col_crop, metadata_are_col_crop$colony, permutations = 999)

#12. Within M. arenarius midguts, do colonies differ?
ps_are_col_mid <- subset_samples(ps_all, species == "arenarius" & organ == "midgut" & caste != "queen" & caste != "alate" & caste != "brood")
ps_are_col_mid <- prune_taxa(taxa_sums(ps_are_col_mid) > 0, ps_are_col_mid)
metadata_are_col_mid <- subset(metadata_decontam, species == "arenarius" & organ == "midgut" & caste != "queen" & caste != "alate" & caste != "brood")
metadata_are_col_mid <- metadata_are_col_mid[match(sample_names(ps_are_col_mid), metadata_are_col_mid$Sample), ]
wuf_are_col_mid <- UniFrac(physeq = ps_are_col_mid, weighted = TRUE, normalized = TRUE, parallel = TRUE, fast = TRUE)
# PERMDISP
disp_are_col_mid <- betadisper(wuf_are_col_mid, group = metadata_are_col_mid$colony, type = "median", bias.adjust = TRUE)
permutest(disp_are_col_mid, permutations = 999)

adonis2(wuf_are_col_mid ~ colony, data = metadata_are_col_mid, permutations = 1000) 
anosim(wuf_are_col_mid, metadata_are_col_mid$colony, permutations = 999)

#13. Within M. mimicus crops, do colonies differ?
ps_mim_col_crop <- subset_samples(ps_all, species == "mimicus" & organ == "crop" & caste != "queen" & caste != "alate" & caste != "brood")
ps_mim_col_crop <- prune_taxa(taxa_sums(ps_mim_col_crop) > 0, ps_mim_col_crop)
metadata_mim_col_crop <- subset(metadata_decontam, species == "mimicus" & organ == "crop" & caste != "queen" & caste != "alate" & caste != "brood")
metadata_mim_col_crop <- metadata_mim_col_crop[match(sample_names(ps_mim_col_crop), metadata_mim_col_crop$Sample), ]
wuf_mim_col_crop <- UniFrac(physeq = ps_mim_col_crop, weighted = TRUE, normalized = TRUE, parallel = TRUE, fast = TRUE)
# PERMDISP
disp_mim_col_crop <- betadisper(wuf_mim_col_crop, group = metadata_mim_col_crop$colony, type = "median", bias.adjust = TRUE)
permutest(disp_mim_col_crop, permutations = 999)

adonis2(wuf_mim_col_crop ~ colony, data = metadata_mim_col_crop, permutations = 1000) 
anosim(wuf_mim_col_crop, metadata_mim_col_crop$colony, permutations = 999)

#14. Within M. mimicus midguts, do colonies differ?
ps_mim_col_mid <- subset_samples(ps_all, species == "mimicus" & organ == "midgut" & caste != "queen" & caste != "alate" & caste != "brood")
ps_mim_col_mid <- prune_taxa(taxa_sums(ps_mim_col_mid) > 0, ps_mim_col_mid)
metadata_mim_col_mid <- subset(metadata_decontam, species == "mimicus" & organ == "midgut" & caste != "queen" & caste != "alate" & caste != "brood")
metadata_mim_col_mid <- metadata_mim_col_mid[match(sample_names(ps_mim_col_mid), metadata_mim_col_mid$Sample), ]
wuf_mim_col_mid <- UniFrac(physeq = ps_mim_col_mid, weighted = TRUE, normalized = TRUE, parallel = TRUE, fast = TRUE)
# PERMDISP
disp_mim_col_mid <- betadisper(wuf_mim_col_mid, group = metadata_mim_col_mid$colony, type = "median", bias.adjust = TRUE)
permutest(disp_mim_col_mid, permutations = 999)

adonis2(wuf_mim_col_mid ~ colony, data = metadata_mim_col_mid, permutations = 1000) 
anosim(wuf_mim_col_mid, metadata_mim_col_mid$colony, permutations = 999)
##################
# Across caste
#1. Do crop microbiomes differ by caste across species?
ps_all_crops = subset_samples(ps_all,
                              organ == 'crop' &
                                species %in% c('mexicanus','depilis','flaviceps','wheeleri','arenarius','mimicus') &
                                caste != 'queen' & caste != 'alate')

all_crops <- subset(metadata_decontam,
                    organ == 'crop' &
                      species %in% c('mexicanus','depilis','flaviceps','wheeleri','arenarius','mimicus') &
                      caste != 'queen' & caste != 'alate')

wuf_all=UniFrac(physeq=ps_all_crops,weighted=T,normalized=T, parallel=T, fast=T)
# PERMDISP
disp_all_crop_caste <- betadisper(wuf_all, group = all_crops$caste, type = "median", bias.adjust = TRUE)

permutest(disp_all_crop_caste, permutations = 999)

adonis2(wuf_all ~ caste, data = all_crops, permutations = 1000) 
anosim(wuf_all, all_crops$caste, permutations = 999)


#2. Do midgut microbiomes differ by caste across species?
ps_all_mid = subset_samples(ps_all,
                            organ == 'midgut' &
                              species %in% c('mexicanus','depilis','flaviceps','wheeleri','arenarius','mimicus') &
                              caste != 'queen' & caste != 'alate')

all_mid <- subset(metadata_decontam,
                  organ == 'midgut' &
                    species %in% c('mexicanus','depilis','flaviceps','wheeleri','arenarius','mimicus') &
                    caste != 'queen' & caste != 'alate')

wuf_allmid=UniFrac(physeq=ps_all_mid,weighted=T,normalized=T, parallel=T, fast=T)
#PERMDISP 
disp_all_mid_caste <- betadisper(wuf_allmid, group = all_mid$caste, type = "median", bias.adjust = TRUE)

permutest(disp_all_mid_caste, permutations = 999)

adonis2(wuf_allmid ~ caste, data = all_mid, permutations = 1000) 
anosim(wuf_allmid, all_mid$caste, permutations = 999)


#3. Within M. mexicanus replete crops, do they differ depending on whether it had 'particulates'?
ps_mexicanus_replete_crop=subset_samples(ps_all, species == "mexicanus" & caste == 'replete' & organ =='crop')
metadata_mex <- subset(metadata_decontam, species == 'mexicanus'& caste =='replete' & organ == 'crop')

wuf_mex=UniFrac(physeq=ps_mexicanus_replete_crop,weighted=T,normalized=T, parallel=T, fast=T)

# PERMDISP
disp_mex_particulates <- betadisper(wuf_mex, group = metadata_mex$particulates, type = "median", bias.adjust = TRUE)
permutest(disp_mex_particulates,permutations = 999)

adonis2(wuf_mex ~ particulates, data = metadata_mex, permutations = 1000) 
anosim(wuf_mex, metadata_mex$particulates, permutations = 999)


#4. Within M. depilis midgut, do workers and repletes differ?

# Subset to ONLY workers and repletes
ps_depilis <- subset_samples(ps_all, species == "depilis" & organ == "midgut" & caste %in% c("worker", "replete"))

# Remove empty samples/taxa
ps_depilis <- prune_samples(sample_sums(ps_depilis) > 0, ps_depilis)

ps_depilis <- prune_taxa(taxa_sums(ps_depilis) > 0, ps_depilis)

# Metadata
metadata_dep <- subset(metadata_decontam, species == "depilis" & organ == "midgut" & caste %in% c("worker", "replete"))

# Weighted UniFrac
wuf_dep <- UniFrac(physeq = ps_depilis, weighted = TRUE, normalized = TRUE, parallel = TRUE, fast = TRUE)

# Match metadata order to distance matrix
metadata_dep <- metadata_dep[match(labels(wuf_dep), metadata_dep$Sample),,drop = FALSE]

# Verify matching
stopifnot(identical(labels(wuf_dep), as.character(metadata_dep$Sample)))

# Check sample sizes
table(metadata_dep$caste, useNA = "ifany")

# PERMDISP — worker vs replete
disp_dep_caste <- betadisper(wuf_dep, group = metadata_dep$caste, type = "median", bias.adjust = TRUE)

set.seed(123)
permutest(disp_dep_caste, permutations = 999)
# PERMANOVA
set.seed(123)
adonis2(wuf_dep ~ caste, data = metadata_dep, permutations = 999)
# ANOSIM
set.seed(123)
anosim(wuf_dep, metadata_dep$caste, permutations = 999)


#5. Within M. flaviceps midgut, do workers and repletes differ?
ps_flaviceps <- subset_samples(ps_all, species == "flaviceps" & organ == "midgut" & caste %in% c("worker", "replete"))
ps_flaviceps <- prune_samples(sample_sums(ps_flaviceps) > 0, ps_flaviceps)
ps_flaviceps <- prune_taxa(taxa_sums(ps_flaviceps) > 0, ps_flaviceps)

metadata_flav <- subset(metadata_decontam, species == "flaviceps" & organ == "midgut" & caste %in% c("worker", "replete"))

wuf_flav <- UniFrac(physeq = ps_flaviceps, weighted = TRUE, normalized = TRUE, parallel = TRUE, fast = TRUE)

# Match metadata order to distance matrix
metadata_flav <- metadata_flav[match(labels(wuf_flav), metadata_flav$Sample),,drop = FALSE]

stopifnot(
  identical(
    labels(wuf_flav),
    as.character(metadata_flav$Sample)
  )
)

# Check sample sizes
table(metadata_flav$caste, useNA = "ifany")


# PERMDISP
disp_flav_caste <- betadisper(wuf_flav,group = metadata_flav$caste, type = "median", bias.adjust = TRUE)

set.seed(123)
permutest(disp_flav_caste,permutations = 999)


# PERMANOVA
set.seed(123)
adonis2(wuf_flav ~ caste, data = metadata_flav, permutations = 999)


# ANOSIM
set.seed(123)
anosim(wuf_flav, metadata_flav$caste, permutations = 999)


#6. Within M. wheeleri midgut, do workers and repletes differ?
ps_wheeleri <- subset_samples(ps_all, species == "wheeleri" & organ == "midgut" & caste %in% c("worker", "replete"))
ps_wheeleri <- prune_samples(sample_sums(ps_wheeleri) > 0, ps_wheeleri)
ps_wheeleri <- prune_taxa(taxa_sums(ps_wheeleri) > 0, ps_wheeleri)
metadata_whe <- subset(metadata_decontam, species == "wheeleri" & organ == "midgut" & caste %in% c("worker", "replete"))
wuf_whe <- UniFrac(physeq = ps_wheeleri, weighted = TRUE, normalized = TRUE, parallel = TRUE, fast = TRUE)

# Match metadata to distance matrix
metadata_whe <- metadata_whe[match(labels(wuf_whe), metadata_whe$Sample),, drop = FALSE]

stopifnot(
  identical(
    labels(wuf_whe),
    as.character(metadata_whe$Sample)
  )
)

# Check sample sizes
table(metadata_whe$caste, useNA = "ifany")
# PERMDISP — worker vs replete
disp_whe_caste <- betadisper(wuf_whe, group = metadata_whe$caste, type = "median", bias.adjust = TRUE)

set.seed(123)
permutest(disp_whe_caste, permutations = 999)

# PERMANOVA
set.seed(123)
adonis2(wuf_whe ~ caste, data = metadata_whe, permutations = 999)
# ANOSIM
set.seed(123)
anosim(wuf_whe, metadata_whe$caste, permutations = 999)

#7. Within M. mexicanus midgut, do workers and repletes differ?
ps_mex_midgut_caste <- subset_samples(ps_all, species == "mexicanus" & organ == "midgut" & caste %in% c("worker","replete"))
metadata_mex_midgut_caste <- subset(metadata_decontam, species == "mexicanus" & organ == "midgut" & caste %in% c("worker","replete"))

wuf_mex_midgut_caste <- UniFrac(physeq = ps_mex_midgut_caste, weighted = TRUE, normalized = TRUE,parallel = TRUE, fast = TRUE)

disp_mex_midgut_caste <- betadisper(wuf_mex_midgut_caste, group = metadata_mex_midgut_caste$caste, type = "median", bias.adjust = TRUE)
permutest(disp_mex_midgut_caste, permutations = 999)

adonis2(wuf_mex_midgut_caste ~ caste, data = metadata_mex_midgut_caste, permutations = 1000)
anosim(wuf_mex_midgut_caste, grouping = metadata_mex_midgut_caste$caste, permutations = 999)


#8. Within M. depilis crop, do workers and repletes differ?
ps_dep_crop_caste <- subset_samples(ps_all, species == "depilis" & organ == "crop" & caste %in% c("worker", "replete"))
meta_dep_crop <- subset(metadata_decontam, species == "depilis" & organ == "crop" & caste %in% c("worker", "replete"))

wuf_dep_crop <- UniFrac(ps_dep_crop_caste, weighted=TRUE, normalized=TRUE,parallel=TRUE, fast=TRUE)

disp_dep_crop_caste <- betadisper(
  wuf_dep_crop,
  group = meta_dep_crop$caste,
  type = "median",
  bias.adjust = TRUE)
permutest(disp_dep_crop_caste, permutations = 999)

adonis2(wuf_dep_crop ~ caste, data = meta_dep_crop, permutations = 1000)
anosim(wuf_dep_crop, meta_dep_crop$caste, permutations = 999)


#9. Within M. flaviceps crop, do workers and repletes differ?
ps_fla_crop_caste <- subset_samples(ps_all, species == "flaviceps" & organ == "crop" & caste %in% c("worker", "replete"))
meta_fla_crop <- subset(metadata_decontam, species == "flaviceps" & organ == "crop" & caste %in% c("worker", "replete"))

wuf_fla_crop <- UniFrac(ps_fla_crop_caste, weighted=TRUE, normalized=TRUE,parallel=TRUE, fast=TRUE)

disp_fla_crop_caste <- betadisper(
  wuf_fla_crop,
  group = meta_fla_crop$caste,
  type = "median",
  bias.adjust = TRUE
)
permutest(disp_fla_crop_caste, permutations = 999)

adonis2(wuf_fla_crop ~ caste, data = meta_fla_crop, permutations = 1000)
anosim(wuf_fla_crop, meta_fla_crop$caste, permutations = 999)


#10. Within M. wheeleri crop, do workers and repletes differ?
ps_whe_crop_caste <- subset_samples(ps_all, species == "wheeleri" & organ == "crop" & caste %in% c("worker", "replete"))
meta_whe_crop <- subset(metadata_decontam, species == "wheeleri" & organ == "crop" & caste %in% c("worker", "replete"))

wuf_whe_crop <- UniFrac(ps_whe_crop_caste, weighted=TRUE, normalized=TRUE, parallel=TRUE, fast=TRUE)

disp_whe_crop_caste <- betadisper(
  wuf_whe_crop,
  group = meta_whe_crop$caste,
  type = "median",
  bias.adjust = TRUE
)
permutest(disp_whe_crop_caste, permutations = 999)

adonis2(wuf_whe_crop ~ caste, data = meta_whe_crop, permutations = 1000)
anosim(wuf_whe_crop, meta_whe_crop$caste, permutations = 999)


#11. Within M. mexicanus crop, do workers and repletes differ?
ps_mex_crop_caste <- subset_samples(ps_all, species == "mexicanus" & organ == "crop" & caste %in% c("worker", "replete"))
meta_mex_crop <- subset(metadata_decontam, species == "mexicanus" & organ == "crop" & caste %in% c("worker", "replete"))

wuf_mex_crop <- UniFrac(physeq = ps_mex_crop_caste,weighted = TRUE, normalized = TRUE, parallel = TRUE,fast = TRUE)

disp_mex_crop_caste <- betadisper(
  wuf_mex_crop,
  group = meta_mex_crop$caste,
  type = "median",
  bias.adjust = TRUE
)
permutest(disp_mex_crop_caste, permutations = 999)
adonis2(wuf_mex_crop ~ caste, data = meta_mex_crop, permutations = 1000)
anosim(wuf_mex_crop, grouping = meta_mex_crop$caste, permutations = 999)


#12. Within M. arenarius midgut, do workers and repletes differ?
ps_are_midgut_caste <- subset_samples(ps_all, species == "arenarius" & organ == "midgut" & caste %in% c("worker","replete"))
metadata_are_midgut_caste <- subset(metadata_decontam, species == "arenarius" & organ == "midgut" & caste %in% c("worker","replete"))

wuf_are_midgut_caste <- UniFrac(physeq = ps_are_midgut_caste, weighted = TRUE, normalized = TRUE, parallel = TRUE, fast = TRUE)

disp_are_midgut_caste <- betadisper(
  wuf_are_midgut_caste,
  group = metadata_are_midgut_caste$caste,
  type = "median",
  bias.adjust = TRUE
)
permutest(disp_are_midgut_caste, permutations = 999)

adonis2(wuf_are_midgut_caste ~ caste, data = metadata_are_midgut_caste, permutations = 1000)
anosim(wuf_are_midgut_caste, grouping = metadata_are_midgut_caste$caste, permutations = 999)


#13. Within M. mimicus midgut, do workers and repletes differ?
ps_mim_midgut_caste <- subset_samples(ps_all, species == "mimicus" & organ == "midgut" & caste %in% c("worker","replete"))
metadata_mim_midgut_caste <- subset(metadata_decontam, species == "mimicus" & organ == "midgut" & caste %in% c("worker","replete"))

wuf_mim_midgut_caste <- UniFrac(physeq = ps_mim_midgut_caste, weighted = TRUE, normalized = TRUE, parallel = TRUE, fast = TRUE)

disp_mim_midgut_caste <- betadisper(
  wuf_mim_midgut_caste,
  group = metadata_mim_midgut_caste$caste,
  type = "median",
  bias.adjust = TRUE
)
permutest(disp_mim_midgut_caste, permutations = 999)

adonis2(wuf_mim_midgut_caste ~ caste, data = metadata_mim_midgut_caste, permutations = 1000)
anosim(wuf_mim_midgut_caste, grouping = metadata_mim_midgut_caste$caste, permutations = 999)


#14. Within M. arenarius crop, do workers and repletes differ?
ps_are_crop_caste <- subset_samples(ps_all, species == "arenarius" & organ == "crop" & caste %in% c("worker", "replete"))
meta_are_crop <- subset(metadata_decontam, species == "arenarius" & organ == "crop" & caste %in% c("worker", "replete"))

wuf_are_crop <- UniFrac(ps_are_crop_caste, weighted=TRUE, normalized=TRUE, parallel=TRUE, fast=TRUE)

disp_are_crop_caste <- betadisper(
  wuf_are_crop,
  group = meta_are_crop$caste,
  type = "median",
  bias.adjust = TRUE
)
permutest(disp_are_crop_caste, permutations = 999)

adonis2(wuf_are_crop ~ caste, data = meta_are_crop, permutations = 1000)
anosim(wuf_are_crop, meta_are_crop$caste, permutations = 999)


#15. Within M. mimicus crop, do workers and repletes differ?
ps_mim_crop_caste <- subset_samples(ps_all, species == "mimicus" & organ == "crop" & caste %in% c("worker", "replete"))
meta_mim_crop <- subset(metadata_decontam, species == "mimicus" & organ == "crop" & caste %in% c("worker", "replete"))

wuf_mim_crop <- UniFrac(ps_mim_crop_caste, weighted=TRUE, normalized=TRUE, parallel=TRUE, fast=TRUE)

disp_mim_crop_caste <- betadisper(
  wuf_mim_crop,
  group = meta_mim_crop$caste,
  type = "median",
  bias.adjust = TRUE
)
permutest(disp_mim_crop_caste, permutations = 999)

adonis2(wuf_mim_crop ~ caste, data = meta_mim_crop, permutations = 1000)
anosim(wuf_mim_crop, meta_mim_crop$caste, permutations = 999)

##################
# Across organ
##################

#Are crop and midgut significantly different overall?
ps_all_organ <- subset_samples(ps_all,
                               organ %in% c("crop","midgut") &
                                 caste %in% c("worker","replete") &
                                 species %in% focal_species)

ps_all_organ <- prune_samples(sample_sums(ps_all_organ) > 0, ps_all_organ)
ps_all_organ <- prune_taxa(taxa_sums(ps_all_organ) > 0, ps_all_organ)

dist_all_organ <- UniFrac(ps_all_organ, weighted = TRUE, normalized = TRUE, parallel = TRUE, fast = TRUE)

meta_all_organ <- data.frame(sample_data(ps_all_organ))
meta_all_organ$Sample <- rownames(meta_all_organ)
meta_all_organ <- meta_all_organ[match(labels(dist_all_organ), meta_all_organ$Sample), ]
# PERMDISP
disp_all_organ <- betadisper(dist_all_organ, group = meta_all_organ$organ, type = "median", bias.adjust = TRUE)

permutest(disp_all_organ, permutations = 999)

adonis2(dist_all_organ ~ species + organ,
        data = meta_all_organ,
        permutations = 1000,
        by = "margin")

#1. Within M. mexicanus, do crop and midgut communities differ?
ps_mex_organ=subset_samples(ps_all, species == "mexicanus" & caste != 'queen' & caste != 'alate' & caste != 'brood' & organ %in% c('crop','midgut'))
metadata_mex_organ <- subset(metadata_decontam, species == 'mexicanus' & caste != 'queen' & caste != 'alate' & caste != 'brood' & organ %in% c('crop','midgut'))
metadata_mex_organ <- metadata_mex_organ[match(sample_names(ps_mex_organ), metadata_mex_organ$Sample),]

wuf_mex_organ=UniFrac(physeq=ps_mex_organ,weighted=T,normalized=T, parallel=T, fast=T)

disp_mex_organ <- betadisper(wuf_mex_organ, group = metadata_mex_organ$organ, type = "median", bias.adjust = TRUE)

permutest(disp_mex_organ, permutations = 999)

adonis2(wuf_mex_organ ~ organ, data = metadata_mex_organ, permutations = 1000) 
anosim(wuf_mex_organ, metadata_mex_organ$organ, permutations = 999)


#2. Within M. depilis, do crop and midgut communities differ?
ps_dep_organ=subset_samples(ps_all, species == "depilis" & caste != 'queen' & caste != 'alate' & caste != 'brood' & organ %in% c('crop','midgut'))
metadata_dep_organ <- subset(metadata_decontam, species == 'depilis' & caste != 'queen' & caste != 'alate' & caste != 'brood' & organ %in% c('crop','midgut'))
metadata_dep_organ <- metadata_dep_organ[match(sample_names(ps_dep_organ), metadata_dep_organ$Sample),]

wuf_dep_organ=UniFrac(physeq=ps_dep_organ,weighted=T,normalized=T, parallel=T, fast=T)

disp_dep_organ <- betadisper(wuf_dep_organ,group = metadata_dep_organ$organ, type = "median", bias.adjust = TRUE)
permutest(disp_dep_organ, permutations = 999)

adonis2(wuf_dep_organ ~ organ, data = metadata_dep_organ, permutations = 1000) 
anosim(wuf_dep_organ, metadata_dep_organ$organ, permutations = 999)


#3. Within M. flaviceps, do crop and midgut communities differ?
ps_flav_organ=subset_samples(ps_all, species == "flaviceps" & caste != 'queen' & caste != 'alate' & caste != 'brood' & organ %in% c('crop','midgut'))
metadata_flav_organ <- subset(metadata_decontam, species == 'flaviceps' & caste != 'queen' & caste != 'alate' & caste != 'brood' & organ %in% c('crop','midgut'))
metadata_flav_organ <- metadata_flav_organ[match(sample_names(ps_flav_organ), metadata_flav_organ$Sample),]

wuf_flav_organ=UniFrac(physeq=ps_flav_organ,weighted=T,normalized=T, parallel=T, fast=T)

disp_flav_organ <- betadisper(wuf_flav_organ,group = metadata_flav_organ$organ, type = "median", bias.adjust = TRUE)
permutest(disp_flav_organ, permutations = 999)

adonis2(wuf_flav_organ ~ organ, data = metadata_flav_organ, permutations = 1000) 
anosim(wuf_flav_organ, metadata_flav_organ$organ, permutations = 999)


#4. Within M. wheeleri, do crop and midgut communities differ?
ps_whe_organ=subset_samples(ps_all, species == "wheeleri" & caste != 'queen' & caste != 'alate' & caste != 'brood' & organ %in% c('crop','midgut'))
metadata_whe_organ <- subset(metadata_decontam, species == 'wheeleri' & caste != 'queen' & caste != 'alate' & caste != 'brood' & organ %in% c('crop','midgut'))
metadata_whe_organ <- metadata_whe_organ[match(sample_names(ps_whe_organ), metadata_whe_organ$Sample),]

wuf_whe_organ=UniFrac(physeq=ps_whe_organ,weighted=T,normalized=T, parallel=T, fast=T)

disp_whe_organ <- betadisper(wuf_whe_organ,group = metadata_whe_organ$organ, type = "median", bias.adjust = TRUE)
permutest(disp_whe_organ, permutations = 999)

adonis2(wuf_whe_organ ~ organ, data = metadata_whe_organ, permutations = 1000) 
anosim(wuf_whe_organ, metadata_whe_organ$organ, permutations = 999)


#5. Within M. arenarius, do crop and midgut communities differ?
ps_are_organ=subset_samples(ps_all, species == "arenarius" & caste != 'queen' & caste != 'alate' & caste != 'brood' & organ %in% c('crop','midgut'))
metadata_are_organ <- subset(metadata_decontam, species == 'arenarius' & caste != 'queen' & caste != 'alate' & caste != 'brood' & organ %in% c('crop','midgut'))
metadata_are_organ <- metadata_are_organ[match(sample_names(ps_are_organ), metadata_are_organ$Sample),]

wuf_are_organ=UniFrac(physeq=ps_are_organ,weighted=T,normalized=T, parallel=T, fast=T)

disp_are_organ <- betadisper(wuf_are_organ,group = metadata_are_organ$organ, type = "median", bias.adjust = TRUE)
permutest(disp_are_organ, permutations = 999)

adonis2(wuf_are_organ ~ organ, data = metadata_are_organ, permutations = 1000) 
anosim(wuf_are_organ, metadata_are_organ$organ, permutations = 999)


#6. Within M. mimicus, do crop and midgut communities differ?
ps_mim_organ=subset_samples(ps_all, species == "mimicus" & caste != 'queen' & caste != 'alate' & caste != 'brood' & organ %in% c('crop','midgut'))
metadata_mim_organ <- subset(metadata_decontam, species == 'mimicus' & caste != 'queen' & caste != 'alate' & caste != 'brood' & organ %in% c('crop','midgut'))
metadata_mim_organ <- metadata_mim_organ[match(sample_names(ps_mim_organ), metadata_mim_organ$Sample),]

wuf_mim_organ=UniFrac(physeq=ps_mim_organ,weighted=T,normalized=T, parallel=T, fast=T)

disp_mim_organ <- betadisper(wuf_mim_organ,group = metadata_mim_organ$organ, type = "median", bias.adjust = TRUE)
permutest(disp_mim_organ, permutations = 999)

adonis2(wuf_mim_organ ~ organ, data = metadata_mim_organ, permutations = 1000) 
anosim(wuf_mim_organ, metadata_mim_organ$organ, permutations = 999)


#depilis by collection year 

#August 2023 vs July 2025

# subset phyloseq object
ps_dep_crop_years <- subset_samples(
  ps_all,
  species == "depilis" &
    caste == "replete" &
    organ == "crop" &
    collection_time %in% c("august_2023", "july_2025")
)

ps_dep_crop_years <- prune_samples(sample_sums(ps_dep_crop_years) > 0, ps_dep_crop_years)
ps_dep_crop_years <- prune_taxa(taxa_sums(ps_dep_crop_years) > 0, ps_dep_crop_years)

# matching metadata
dep_crop_met <- subset(
  metadata_decontam,
  species == "depilis" &
    caste == "replete" &
    organ == "crop" &
    collection_time %in% c("august_2023", "july_2025")
)

dep_crop_met <- dep_crop_met[match(sample_names(ps_dep_crop_years), dep_crop_met$Sample), ]

table(dep_crop_met$collection_year)

wuf_dep_crop_years <- UniFrac(
  physeq = ps_dep_crop_years,
  weighted = TRUE,
  normalized = TRUE,
  parallel = FALSE,
  fast = TRUE
)

# PERMDISP
disp_dep_crop_years <- betadisper(wuf_dep_crop_years, group = dep_crop_met$collection_time, type = "median", bias.adjust = TRUE)
permutest(disp_dep_crop_years, permutations = 999)

# PERMANOVA
adonis2(wuf_dep_crop_years ~ collection_time, data = dep_crop_met, permutations = 1000)

# ANOSIM
anosim(wuf_dep_crop_years, dep_crop_met$collection_time, permutations = 999)

#depilis midgut between years 
#PERMDISP was not evaluated because the July 2025 group contained only one sample (n = 1), preventing estimation of within-group dispersion.
ps_dep_mid_years <- subset_samples(
  ps_all,
  species == "depilis" &
    caste == "replete" &
    organ == "midgut" &
    collection_time %in% c("august_2023", "july_2025")
)

ps_dep_mid_years <- prune_samples(
  sample_sums(ps_dep_mid_years) > 0,
  ps_dep_mid_years
)

ps_dep_mid_years <- prune_taxa(
  taxa_sums(ps_dep_mid_years) > 0,
  ps_dep_mid_years
)

dep_mid_met <- subset(
  metadata_decontam,
  species == "depilis" &
    caste == "replete" &
    organ == "midgut" &
    collection_time %in% c("august_2023", "july_2025")
)

dep_mid_met <- dep_mid_met[
  match(sample_names(ps_dep_mid_years), dep_mid_met$Sample),
]

table(dep_mid_met$collection_time, useNA = "ifany")
