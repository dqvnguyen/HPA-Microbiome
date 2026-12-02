library(dada2); packageVersion("dada2")
library(phyloseq); packageVersion("phyloseq")
library(Biostrings); packageVersion("Biostrings")
library(ShortRead)
library(ggplot2); packageVersion("ggplot2")
library(readxl)
library(vegan)
library(decontam); packageVersion("decontam")
library(tidyr)
library(dplyr)

#input path with all files
path <- "./all_combined_files/"
list.files(path)

# Forward and reverse fastq filenames have format: SAMPLENAME_R1_001.fastq and SAMPLENAME_R2_001.fastq
fnFs <- sort(list.files(path, pattern="_R1_001.fastq.gz", full.names = TRUE))
fnRs <- sort(list.files(path, pattern="_R2_001.fastq.gz", full.names = TRUE))

# Extract sample names, assuming filenames have format: SAMPLENAME_XXX.fastq
sample.names <- sapply(strsplit(basename(fnFs), "_"), `[`, 1)

#Inspect read quality
plotQualityProfile(fnFs[1:2])
plotQualityProfile(fnRs[1:2])

# Place filtered files in filtered/ subdirectory
filtFs <- file.path(path, "filtered", paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path(path, "filtered", paste0(sample.names, "_R_filt.fastq.gz"))
names(filtFs) <- sample.names
names(filtRs) <- sample.names

out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs, truncLen=c(240,160), minLen=10,
                     maxN=0, maxEE=c(2,2), truncQ=2, rm.phix=TRUE,
                     compress=TRUE, multithread=TRUE) # On Windows set multithread=FALSE
#added minLen to remove zero-length sequences error, I don't know why truncLen wasn't enough

#remove filenames where after filtering, all reads were removed
filtFs <- filtFs[file.exists(filtFs)]
filtRs <- filtRs[file.exists(filtRs)]
head(out)
print(out) #to see all

#error rates
errF <- learnErrors(filtFs, multithread=TRUE)
errR <- learnErrors(filtRs, multithread=TRUE)
plotErrors(errF, nominalQ=TRUE)
plotErrors(errR, nominalQ=TRUE)

#sample inference
dadaFs <- dada(filtFs, err=errF, multithread=TRUE)
dadaRs <- dada(filtRs, err=errR, multithread=TRUE)
dadaFs[[1]]

#merge paired reads
mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs, verbose=TRUE)

#Inspect the merger data.frame from the first sample
head(mergers[[1]])

#construct sequence table
seqtab <- makeSequenceTable(mergers)
dim(seqtab)

# Inspect distribution of sequence lengths
table(nchar(getSequences(seqtab)))

#remove chimeras
seqtab.nochim <- removeBimeraDenovo(seqtab, method="consensus", multithread=TRUE, verbose=TRUE)
dim(seqtab.nochim)
sum(seqtab.nochim)/sum(seqtab)

#track reads through the pipeline
getN <- function(x) sum(getUniques(x))
track <- cbind(out, sapply(dadaFs, getN), sapply(dadaRs, getN), sapply(mergers, getN), rowSums(seqtab.nochim))
#If processing a single sample, remove the sapply calls: e.g. replace sapply(dadaFs, getN) with getN(dadaFs)
colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
rownames(track) <- sample.names
head(track)
#write.csv(track, "./reads.csv", row.names=TRUE)

#assign taxonomy
#taxa <- assignTaxonomy(seqtab.nochim, "./silva_nr99_v138.1_train_set.fa.gz", multithread=TRUE,tryRC=TRUE) #SILVA DATABASE
taxa_gg <- assignTaxonomy(seqtab.nochim, "./gg2_2024_09_toGenus_trainset.fa.gz", multithread=TRUE, tryRC=TRUE) #GREENGENES (DADA2 release)

taxa.gg.print <- taxa_gg
rownames(taxa.gg.print)
head(taxa.gg.print)

save.image(file = "dada2_workspace.RData") #to save progress


#ASV phylogentic tree 
#export ASV as a FASTA for MAFFT and IQtree https://microucph.github.io/amplicon_data_analysis/html/dada2.html#tree
    #This video tutorial for IQtree was really helpful too: https://www.youtube.com/watch?v=jvVJLemaQl8 
#GOAL: make sure seqtab.nochim colnames == FASTA headers == CSV map ASV column (so no mismatch later)

library(Biostrings)

#keep all tree-related files in one folder
out_dir <- "./ASV_phylogenetic_tree"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

#Pull ASV sequences (these are the *current* column names of seqtab.nochim)
asv_seqs <- getSequences(seqtab.nochim)

# New ASV names (rather than ACGTTGCTAGGTTGATCCTGCCAGT renaming it to ASV1)
# (use zero-padding so ASV002 < ASV010 sorts correctly if you ever sort as strings)
pad <- nchar(length(asv_seqs))
asv_headers <- sprintf(paste0("ASV%0", pad, "d"), seq_along(asv_seqs))

#rename the seqtab.nochim columns NOW (this is what keeps everything consistent downstream)
#Because getSequences(seqtab.nochim) returns colnames in-order, this mapping is 1:1
colnames(seqtab.nochim) <- asv_headers

# Write FASTA (names = ASV headers, sequences = actual DNA strings)
asv_dna <- DNAStringSet(asv_seqs)
names(asv_dna) <- asv_headers
writeXStringSet(asv_dna, filepath = file.path(out_dir, "ASVs.fasta"), format = "fasta")

# Save map (ASV + actual DNA sequence) fromt the exact object we wrote to FASTA (prevents CSV/FASTA mismatch)
asv_map <- data.frame(ASV = names(asv_dna), Sequence = as.character(asv_dna), stringsAsFactors = FALSE)
write.csv(asv_map, file.path(out_dir, "ASV_sequences_map.csv"), row.names = FALSE)

#This should create an ASVs.fasta file that I should be able to align with MAFFT through terminal
#MAFFT is only needed to be installed once with 'Homebrew'
#In terminal, make sure you are in the working directory of your ASVs.fasta file
#then run: mafft --thread -1 --auto ASVs.fasta > ASVs_aligned.fasta.
#After running mafft, you should see 'ASVs_aligned.fasta'

#In terminal, make sure that IQtree is in your directory: ./iqtree2 -version
#Then go to my working directory cd /Volumes/NGUYEN/KhadLab/HPA
#Then run (example):
    #/Volumes/NGUYEN/Khadlab/HPA/iqtree-2.4.0-macOS/bin/iqtree2 -s ASVs_aligned.fasta -m GTR+G -nt AUTO
    #-s ASVs_aligned.fasta \ #(location of the ASVs_aligned.fasta file)
    #-m GTR+G \ #(the ML model I am using )
    #-nt AUTO #(the amount of CPU)

# When done you should see these files such as: 
    #ASVs_aligned.fasta.treefile (this is our ML tree)
    #ASVs_aligned.fasta.iqtree
    #ASVs_aligned.fasta.log
    #ASVs_aligned.fasta.contree

#To read the tree into R
library(phangorn)

treefile <- file.path(out_dir, "ASVs_aligned.fasta.treefile")
tree <- phangorn::read.tree(treefile)

tree_mid <- midpoint(tree) #Root tree at the midpoint
write.tree(tree_mid, file.path(out_dir, "ASV_tree_midpoint_rooted.nwk")) # Save rooted tree
plot(tree_mid, cex = 0.3) #quick plot

#Double check (these should be TRUE if everything is consistent)
#1) FASTA headers == map ASV column
fasta <- readDNAStringSet(file.path(out_dir, "ASVs.fasta"))
m <- read.csv(file.path(out_dir, "ASV_sequences_map.csv"), stringsAsFactors = FALSE)

ids_ok  <- identical(names(fasta), m$ASV)
seqs_ok <- identical(unname(as.character(fasta)), m$Sequence)

ids_ok && seqs_ok

#2) Tree tips should match your ASV IDs (or be a subset if IQtree dropped some)
all(tree_mid$tip.label %in% colnames(seqtab.nochim))
setequal(tree_mid$tip.label, colnames(seqtab.nochim))

#If taxa_gg rownames are still DNA sequences (common), convert them to ASV IDs using the CSV map
#Make a lookup: Sequence -> ASV
seq_to_asv <- setNames(m$ASV, m$Sequence)

# Rename taxonomy rows from sequences to ASVs (only if needed)
# (this line is safe even if taxa_gg already has ASV rownames; unmatched will become NA so we check after)
new_taxa_names <- seq_to_asv[rownames(taxa_gg)]
if (any(!is.na(new_taxa_names))) rownames(taxa_gg) <- new_taxa_names

# Check we didn’t create NAs (should be 0 after a successful rename)
sum(is.na(rownames(taxa_gg)))

# Now reorder taxonomy to match seqtab.nochim (only if taxa_gg rownames are ASVs)
taxa_gg <- taxa_gg[colnames(seqtab.nochim), , drop = FALSE]
identical(rownames(taxa_gg), colnames(seqtab.nochim))

#Save these objects
saveRDS(seqtab.nochim, file.path(out_dir, "seqtab.nochim_ASVnamed.rds"))
saveRDS(taxa_gg,      file.path(out_dir, "taxa_gg_ASVnamed.rds"))


#prepare metadata for phyloseq (must match rownames(seqtab.nochim))
metadata <- read_excel("./metadata.xlsx")
metadata <- as.data.frame(metadata)

#use SampleID as rownames (choose ONE)
#A) if first column is SampleID
rownames(metadata) <- metadata[[1]]

#B) if you have an explicit SampleID column (recommended)
#rownames(metadata) <- metadata$SampleID

# X1, X2, and X3 was missing in metada2 but present in metadata because of file naming (has 16Scombined at the end). Had to add a line of text before metadata2
#fix metadata rownames so they match seqtab.nochim sample names
rownames(metadata) <- ifelse(
  grepl("^X[123].*16S$", rownames(metadata)),
  paste0(rownames(metadata), "combined"),
  rownames(metadata))

#subset + reorder metadata to match seqtab.nochim sample order
metadata2 <- metadata[rownames(seqtab.nochim), , drop = FALSE]

#check (should be TRUE)
identical(rownames(metadata2), rownames(seqtab.nochim))



# build phyloseq including sample_data
ps_gg <- phyloseq(
  otu_table(seqtab.nochim, taxa_are_rows = FALSE),
  tax_table(as.matrix(taxa_gg)),
  sample_data(metadata2),
  phy_tree(tree_mid))

# check
identical(sample_names(ps_gg), rownames(sample_data(ps_gg)))

# check
all(sample_names(ps_gg) == rownames(sample_data(ps_gg)))

table(metadata2$type)


####DECONTAM https://benjjneb.github.io/decontam/vignettes/decontam_intro.html
#inspect library sizes
df <- as.data.frame(sample_data(ps_gg)) # Put sample_data into a ggplot-friendly data.frame
df$LibrarySize <- sample_sums(ps_gg)
df <- df[order(df$LibrarySize),]
df$Index <- seq(nrow(df))
ggplot(data=df, aes(x=Index, y=LibrarySize, color=type)) + geom_point()
ggplot(data=df, aes(x=Index, y=LibrarySize, color=caste)) + geom_point()  + scale_y_continuous(trans='log10') + facet_wrap(~species, 5)

#identify contaminants - prevalence method
sample_data(ps_gg)$is.neg <- sample_data(ps_gg)$type == "control"
contamdf.prev <- isContaminant(ps_gg, method="prevalence", neg="is.neg", threshold=0.1)
table(contamdf.prev$contaminant)

# Make phyloseq object of presence-absence in negative controls and true samples
ps.pa <- transform_sample_counts(ps_gg, function(abund) 1*(abund>0))
ps.pa.neg <- prune_samples(sample_data(ps.pa)$type == "control", ps.pa)
ps.pa.pos <- prune_samples(sample_data(ps.pa)$type == "sample", ps.pa)
# Make data.frame of prevalence in positive and negative samples
df.pa <- data.frame(pa.pos=taxa_sums(ps.pa.pos), pa.neg=taxa_sums(ps.pa.neg),
                    contaminant=contamdf.prev$contaminant)
ggplot(data=df.pa, aes(x=pa.neg, y=pa.pos, color=contaminant)) + geom_point() + xlab("Prevalence (Negative Controls)") + ylab("Prevalence (True Samples)")

#prune ASVs identified as contaminants
ps.noncontam.gg <- prune_taxa(!contamdf.prev$contaminant, ps_gg)

# Remove samples with less than MINREADS from phyloseq object
ps_over100 <- prune_samples(sample_sums(ps.noncontam.gg) >= 100, ps.noncontam.gg)

#Remove taxa with only domain-level classification
ps_nona <- subset_taxa(ps_over100, !is.na(Phylum))

# Remove romainei colonies HERE
ps_nona <- subset_samples(ps_nona,!(species == "romainei"))

# Drop empty taxa/samples after subsetting
ps_nona <- prune_samples(sample_sums(ps_nona) > 0, ps_nona)
ps_nona <- prune_taxa(taxa_sums(ps_nona) > 0, ps_nona)

#write new metadata file that only has samples/taxa that passed everything (necessary for stats)
sd = as(sample_data(ps_nona), "matrix")
sd_df <- as.data.frame(sd)
write.csv(sd_df, './decontam_over100_nophylumNA.csv', row.names=TRUE)

#To save progress (You can import this to environment to not have to rerun the code above each time you open RStudio/project)
save.image(file = "dada2_MAFFT_decontam_workspace.RData") 


#Rarefaction and sequencing depth check 
#start by looking at the sequencing depths 
sort(sample_sums(ps_nona))
summary(sample_sums(ps_nona)) # my sequenxing depths are very uneven with some stretching > 700,000 reads 

# Creating the rarefaction curves
OTU <- as(otu_table(ps_nona), "matrix")

if(taxa_are_rows(ps_nona)){
  OTU <- t(OTU)
}

rarecurve(OTU, step = 100, sample = min(rowSums(OTU)), label = FALSE, ylab = "Observed ASVs", xlab = "Sequencing depth")
# Since there are some that are more than 700,000 reads...  (112 is the minimum library size -- on the plot this is noted by the vertical line I'm seeing near zero)
#Here is a rarefaction plot zoomed in to shee what is biological relevant 
#0 - 50,000
rarecurve(
  OTU,
  step = 250,
  label = FALSE,
  ylab = "Observed ASVs",
  xlab = "Sequencing depth",
  xlim = c(0, 50000)
)

#0-20,000
rarecurve(
  OTU,
  step = 100, 
  label = FALSE,
  ylab = "Observed ASVs",
  xlab = "Sequencing depth",
  xlim = c(0, 10000) #changed 20,000 to 10,000
)

# Next we need to find how many samples we lose at different depths
depths <- c(500, 1000, 2000, 3000, 4000, 5000,
            7500, 10000, 15000, 20000)

data.frame(
  depth = depths,
  samples_retained = sapply(
    depths,
    function(x) sum(sample_sums(ps_nona) >= x)
  ),
  samples_lost = sapply(
    depths,
    function(x) sum(sample_sums(ps_nona) < x)
  ),
  percent_retained = sapply(
    depths,
    function(x) mean(sample_sums(ps_nona) >= x) * 100 ))

# Decide where to cut off sample depth 3000 or 5000 -- where the plot appears somewhat to flatten. Looking at what samples we lose
# Get sequencing depth for every sample
sample_depths <- sample_sums(ps_nona)

# Samples lost at 3000
lost_3000 <- names(sample_depths[sample_depths < 3000])

# Samples lost at 5000
lost_5000 <- names(sample_depths[sample_depths < 5000])

lost_3000
lost_5000

# To calc. the percentage of the samples I lose per species
sd <- data.frame(sample_data(ps_nona))
sd$reads <- sample_sums(ps_nona)

species_loss_3000 <- sd %>%
  group_by(species) %>%
  summarise(
    total_samples = n(),
    samples_lost = sum(reads < 3000),
    samples_retained = sum(reads >= 3000),
    percent_lost = (samples_lost / total_samples) * 100,
    percent_retained = (samples_retained / total_samples) * 100
  )

species_loss_3000

#I decided to go with 3000 reads / samples as the seq. depth
rarefy_depth <- 3000

# Remove samples with fewer than 3000 reads
ps_rare <- prune_samples(
  sample_sums(ps_nona) >= rarefy_depth,
  ps_nona
)

# Remove taxa that are now absent
ps_rare <- prune_taxa(
  taxa_sums(ps_rare) > 0,
  ps_rare)

# Rarefy remaining samples to exactly 3000 reads
set.seed(123)

ps_rare <- rarefy_even_depth(
  ps_rare,
  sample.size = rarefy_depth,
  rngseed = 123,
  replace = FALSE,
  verbose = TRUE)

# check
summary(sample_sums(ps_rare))
table(sample_sums(ps_rare))

saveRDS(ps_rare, "./ps_rare_3000.rds") # can open this workspace to not have to rerun rarefactions 
ps_rare <- readRDS("./ps_rare_3000.rds") # run this for workspace :)

#USE ps_rare for alpha and beta diversity (samples after decontam and rarefactions!)






#The average relative abundance of Fructilactobacillus in the mexicanus crop microbiomes? 
library(phyloseq)

# Identify all Fructilactobacillus ASVs
fructi_asvs <- taxa_names(ps_mex_crop)[
  as.character(tax_table(ps_mex_crop)[, "Genus"]) ==
    "g__Fructilactobacillus"
]

cat("Number of Fructilactobacillus ASVs:",
    length(fructi_asvs), "\n")

# Convert all sample counts to relative abundance
ps_mex_rel <- transform_sample_counts(
  ps_mex_crop,
  function(x) x / sum(x)
)

# Keep only Fructilactobacillus ASVs
ps_fructi <- prune_taxa(fructi_asvs, ps_mex_rel)

# Sum the relative abundances of ALL
# Fructilactobacillus ASVs within each sample
fructi_percent <- sample_sums(ps_fructi) * 100

# Calculate the mean
mean_fructi <- mean(fructi_percent)

cat("Number of samples:", length(fructi_percent), "\n")
cat("Mean Fructilactobacillus relative abundance:",
    round(mean_fructi, 2), "%\n")
cat("Standard deviation:",
    round(sd(fructi_percent), 2), "%\n")

# View individual sample percentages
print(round(fructi_percent, 2))

# Create summary table
fructi_summary <- data.frame(
  Species = "M. mexicanus",
  Caste = "replete",
  Organ = "crop",
  Number_of_Samples = length(fructi_percent),
  Number_of_Fructilactobacillus_ASVs = length(fructi_asvs),
  Mean_Relative_Abundance_Percent = round(mean_fructi, 2),
  SD_Percent = round(sd(fructi_percent), 2)
)

# Create individual sample table
fructi_individual <- data.frame(
  SampleID = names(fructi_percent),
  Fructilactobacillus_Relative_Abundance_Percent =
    round(as.numeric(fructi_percent), 2)
)

# Export summary
write.csv(
  fructi_summary,
  "Fructilactobacillus_mexicanus_crop_summary.csv",
  row.names = FALSE
)

# Export individual samples
write.csv(
  fructi_individual,
  "Fructilactobacillus_mexicanus_crop_individual.csv",
  row.names = FALSE
)



