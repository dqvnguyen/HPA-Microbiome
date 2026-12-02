#Top 3 ASV -- mexicanus crop, depilis crop, flaviceps crop (showed signficant difference between replete and worker crop)
##Identify the “top 3” ASVs overall in this subset
#using ps_nona and not ps_rare bc we are working with relative abundance and not doing an alpha/beta diversity test
#subset the group I want 
ps_rc <- subset_samples(ps_nona,
                        species == "depilis" &
                          caste == "worker" &
                          organ == "crop" &
                          collection_time == "july_2025")
#Drop taxa that became empty after subsetting
ps_rc <- prune_taxa(taxa_sums(ps_rc) > 0, ps_rc)
#Convert counts to relative abundance within each sample
ps_rc_rel <- transform_sample_counts(ps_rc, function(x) x/sum(x))
otu <- as(otu_table(ps_rc_rel), "matrix")
if(taxa_are_rows(ps_rc_rel)) otu <- t(otu)
#Pull the OTU table out as a matrix and ensure rows = samples
otu_pct <- otu * 100
#Convert proportions to percent
top_asvs <- names(sort(colSums(otu_pct), decreasing = TRUE))[1:3] #change 3 to 5 if I want to see top 5
#Identify the “top 3” ASVs overall in this subset
dominance <- data.frame(
  ASV = top_asvs,
  min = apply(otu_pct[, top_asvs], 2, min),
  max = apply(otu_pct[, top_asvs], 2, max),
  mean = apply(otu_pct[, top_asvs], 2, mean)
)

dominance


tax <- as.data.frame(tax_table(ps_rc_rel))

dominance$Genus <- tax[dominance$ASV, "Genus"]
dominance$Genus <- gsub("^g__", "", dominance$Genus)

dominance

dominance$prevalence <- apply(otu_pct[, top_asvs] > 0, 2, mean) * 100
dominance



#to figure out higher taxonomy of specific ASV 
tax <- as.data.frame(tax_table(ps_rc_rel))

tax[c("ASV0009", "ASV0224"), ]



##Present family across all collection sample rather than genus...? microbiome
