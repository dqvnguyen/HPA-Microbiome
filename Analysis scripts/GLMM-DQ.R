# =============================================================
# GLMM analyses for the Myrmecocystus gut microbiome
# Bianca N.
################################
# Packages ----
library(phyloseq)    # microbiome data
library(vegan)       # diversity indices
library(glmmTMB)     # fits the GLMMs
library(car)         # Anova() gives p-values for each fixed effect
library(emmeans)     # pairwise comparisons between groups
library(DHARMa)      # checks model residuals
library(performance) # R2 for mixed models
library(mvabund)     # multivariate GLM


# Objects you need ----
# "ps" here should be your phyloseq object after DADA2 and decontam (ASV table, taxonomy, tree, sample data)
# "meta" here should be your sample data as a data frame, one row per sample, with these columns
#   sample_id = sample name, same as in ps
#   host_sp  --> species = ant species
#   colony    = colony ID
#   ant  --> sample     = individual ant ID, same for its crop and midgut, unique across colonies
#   organ     = crop or midgut
#   caste     = replete or worker
#   year  --> collection_time    = collection year as a factor, not a number

#saveRDS(ps_nona, "/Volumes/NGUYEN/HPA-Microbiome!/phyloseqobt.rds")
#saveRDS(meta, "/Volumes/NGUYEN/HPA-Microbiome!/meta.rds")
#saveRDS(meta2, "/Volumes/NGUYEN/HPA-Microbiome!/meta2.rds")


meta <- data.frame(sample_data(ps_nona))                    # sample data from ps
meta2 <- subset(meta, species != "neg" & organ != "neg") # remove negative controls
meta2 <- droplevels(meta2) # drop the empty "neg" levels[11:32 AM]table(meta$species, meta$collection_time)    # is November 2024 only one species?
table(meta2$species, meta2$caste) # do workers exist for more than one species?
table(meta2$organ, meta2$caste) # do workers have both organs?

meta2$sample_id <- rownames(meta2)                       # sample names as a column
meta2$log_lib <- log(sample_sums(ps_nona)[meta2$sample_id])   # log number of reads per sample
meta2$shannon <- estimate_richness(ps_nona, measures = "Shannon")[meta2$sample_id, "Shannon"]  # Shannon per sample, you can change if you're using comething else

# some tests won't run if you don't have enough colonies or collection years per species, run these before to check
table(meta2$host_sp, meta2$year)
table(meta2$colony, meta2$caste)

#X4R1CNov2023 and X4R1MNov2023 represent the crop and midgut from the 
#same individual, so I need to create an individual ant ID

# Create ant ID by removing the organ letter
meta2$ant_id <- sub(
  "([CM])(?=(?:Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec))",
  "", meta2$sample_id, perl = TRUE, ignore.case = TRUE)

# Look at the results
head(meta2[, c("sample_id", "ant_id", "organ")], 20)

#W1R3CMar2025 was incorrectly labeled as midgut in the metadat... fixing it here!
meta2["W1R3CMar2025", "organ"] <- "crop"

# Verify correction
meta2[meta2$ant_id == "W1R3Mar2025", c("sample_id", "ant_id", "organ")]

# Keep crop and midgut samples only (not including whole gaster in analysis)
meta2 <- subset(meta2, organ %in% c("crop", "midgut"))

# Remove unused factor levels
meta2 <- droplevels(meta2)

# Check sample sizes
table(meta2$species, meta2$organ)

# Check collection times
table(meta2$species, meta2$collection_time)

# Shannon GLMM, you can use other indexes if you want here ----
# This test is to compare Shannon diversity between species and organs, accounting for colony, and ant
# It replaces the Kruskal-Wallis and Wilcoxon tests, which treat crop and midgut of the same ant as independent
#dispformula = ~ species allows differences in residual variance among species... in other words, without dispformula = ~ species the model assumed that all six species had the same amount of variability in Shannon diversity.
#(1 | colony) accounts for differences among colonies 
#(1 | ant_id) accounts for paried crop and midgut samples from the same ant 
m_sh <- glmmTMB(shannon ~ species * organ + caste + (1 | colony) + (1 | ant_id),
                #dispformula = ~ species, 
                family = gaussian(), data = meta2)
head(meta2)
summary(m_sh) # View model summary

plot(simulateResiduals(m_sh))  

Anova(m_sh, type = "II")               # p-value for species, organ, caste, and their interaction 
r2_nakagawa(m_sh)                      # marginal R2 (fixed only) and conditional R2 (fixed + random)
icc(m_sh, by_group = TRUE)             # share of variance explained by colony and by ant
#Does microbial alpha diversity differ among ant species, gut organ, or castes?
emmeans(m_sh, pairwise ~ organ | species)   # crop vs midgut within each species
emmeans(m_sh, pairwise ~ species | organ)   # species vs species within each organ
plot(simulateResiduals(m_sh))          # Compare models with and without colony random effects. residual check. Look for no pattern
 

# Colony effect in Shannon diversity ----
# This test is to compare models with and without colony, to see if colonies differ in diversity
m_sh_nocol <- glmmTMB(shannon ~ species * organ + caste + (1 | ant_id),
                      family = gaussian, data = meta2)
anova(m_sh_nocol, m_sh)                # small p = colony matters. Halve the p-value (boundary test)


# Abundance of one genus ----
# This test is to compare the abundance of one microbial genus between species and organs, accounting for colony, ant and year
# Complements ANCOM-BC2 by including colony and ant variation
# "gen" here should be a genus count table with samples as rows and genus names as columns
ps_gen <- tax_glom(ps_nona, taxrank = "Genus")                              # sum ASVs into genera
gen <- as(otu_table(ps_gen), "matrix")                                 # genus table
if (taxa_are_rows(ps_gen)) gen <- t(gen)                               # samples as rows
colnames(gen) <- sub("^g__", "", tax_table(ps_gen)[colnames(gen), "Genus"])  # genus names as column labels

meta2$fructi <- gen[meta2$sample_id, "Fructilactobacillus"]              # reads of the genus. Change the name to test another genus

m_fr <- glmmTMB(fructi ~ species * organ + caste + offset(log_lib) + (1 | colony) + (1 | ant_id),
                family = nbinom2, data = meta2)
Anova(m_fr, type = "II")                           # p-value for each fixed effect
emmeans(m_fr, pairwise ~ organ | species)          # crop vs midgut within each species (log fold change)
testZeroInflation(simulateResiduals(m_fr))         # small p = too many zeros. Then add ziformula = ~ 1 to the model

