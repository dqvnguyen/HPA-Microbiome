#Sample Size for figures 
nsamples(ps_rare) # total of samples in rarefied dataset -- 324
table(sample_data(ps_rare)$species) # count the samples by species
#to count samples by spp. caste and organ 
table(
  sample_data(ps_rare)$species,
  sample_data(ps_rare)$caste,
  sample_data(ps_rare)$organ)


#Figure 2 NMDS comparison of spp caste and organ 
# Total number of samples
nsamples(ps_repletes_wr)

# Number of samples per species
table(sample_data(ps_repletes_wr)$species)

# Number per species, caste, and organ
with(data.frame(sample_data(ps_repletes_wr)), table(species, caste, organ))

#Figure 3 Bubble plots of replete crops 
# Subset to replete crops
ps_fig3 <- subset_samples(
  ps_rare,
  caste == "replete" &
    organ == "crop" &
    species %in% c(
      "arenarius", "depilis", "flaviceps",
      "mexicanus", "mimicus", "wheeleri"
    )
)

ps_fig3 <- prune_samples(
  sample_sums(ps_fig3) > 0,
  ps_fig3
)

# Total n
nsamples(ps_fig3)

# Sample sizes for each species
table(sample_data(ps_fig3)$species)

#Figures 4 "5" and S3 crop Alpha diversity 
# Total sample size
nsamples(ps_alpha)

# Sample size per species and organ
table(
  sample_data(ps_alpha)$species,
  sample_data(ps_alpha)$organ
)

#Figure S4 Replete vs worker alpha diversity 
ps_alpha <- subset_samples(
  ps_all,
  caste %in% c("replete", "worker")
)

table(
  sample_data(ps_alpha)$species,
  sample_data(ps_alpha)$caste
)

#Figure 5 "6" ANCOMBC 
# Total samples
nsamples(ps_mexicanus_replete) #make sure the ps_mexicanus_replete is in the R environment before running

# Crop vs. midgut samples
table(
  sample_data(ps_mexicanus_replete)$organ
)

sd <- data.frame(
  sample_data(ps_mexicanus_replete)
)

sd$reads <- sample_sums(ps_mexicanus_replete)

table(
  sd$organ[sd$reads >= 1000]
)

#Create a sample size table 
library(phyloseq)
library(dplyr)
library(tidyr)

# Extract metadata
sample_metadata <- data.frame(
  sample_data(ps_rare)
)

# Keep the six study species and two castes/organs
sample_metadata <- sample_metadata %>%
  filter(
    species %in% c(
      "arenarius", "depilis", "flaviceps",
      "mexicanus", "mimicus", "wheeleri"
    ),
    caste %in% c("replete", "worker"),
    organ %in% c("crop", "midgut")
  )

# Count samples for each combination
sample_sizes <- sample_metadata %>%
  count(species, caste, organ, name = "n") %>%
  arrange(species, caste, organ)

# View sample sizes
print(sample_sizes, n = Inf)

# Export to CSV
write.csv(
  sample_sizes,
  "Microbiome_Sample_Sizes.csv",
  row.names = FALSE
)
