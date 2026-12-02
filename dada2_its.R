
library(dada2); packageVersion("dada2")
library(phyloseq); packageVersion("phyloseq")
library(Biostrings); packageVersion("Biostrings")
library(ShortRead)
library(ggplot2); packageVersion("ggplot2")
library(readxl)
library(vegan)
library(decontam); packageVersion("decontam")


path <- "./fastq/"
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

out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs,
                     maxN=0, maxEE=c(3,5), truncQ=0, minLen=40, rm.phix = TRUE,
                     compress=TRUE, multithread=FALSE) # On Windows set multithread=FALSE


##remove filenames where after filtering, all reads were removed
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
# Inspect the merger data.frame from the first sample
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
# If processing a single sample, remove the sapply calls: e.g. replace sapply(dadaFs, getN) with getN(dadaFs)
colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
rownames(track) <- sample.names
head(track)
write.csv(track, "./reads.csv", row.names=TRUE)
#assign taxonomy
taxa <- assignTaxonomy(seqtab.nochim, "./fastq/sh_general_release_dynamic_25.07.2023.fasta", multithread=TRUE,tryRC=TRUE)



taxa.print <- taxa # Removing sequence rownames for display only
rownames(taxa.print) <- NULL
head(taxa.print)

#phyloseq
theme_set(theme_bw())
metadata <- read_excel("./metadata.xlsx")
# use first column for row names
metadata <- data.frame(metadata, row.names = 1)

ps <- phyloseq(otu_table(seqtab.nochim, taxa_are_rows=FALSE), 
                  sample_data(metadata), 
                  tax_table(taxa))

dna <- Biostrings::DNAStringSet(taxa_names(ps))
names(dna) <- taxa_names(ps)
ps <- merge_phyloseq(ps, dna)
taxa_names(ps) <- paste0("ASV", seq(ntaxa(ps)))
ps

####DECONTAM https://benjjneb.github.io/decontam/vignettes/decontam_intro.html
#inspect library sizes
df_gg <- as.data.frame(sample_data(ps)) # Put sample_data into a ggplot-friendly data.frame
df_gg$LibrarySize <- sample_sums(ps)
df_gg <- df_gg[order(df_gg$LibrarySize),]
df_gg$Index <- seq(nrow(df_gg))
ggplot(data=df_gg, aes(x=Index, y=LibrarySize, color=type)) + geom_point()
ggplot(data=df_gg, aes(x=Index, y=LibrarySize, color=organ)) + geom_point()  +
  scale_y_continuous(trans='log10') + facet_wrap(~caste, 5)

#identify contaminants - prevalence method
sample_data(ps)$is.neg <- sample_data(ps)$type == "control"
contamdf.prev <- isContaminant(ps, method="prevalence", neg="is.neg", threshold=0.5)
table(contamdf.prev$contaminant)

# Make phyloseq object of presence-absence in negative controls and true samples
ps.pa <- transform_sample_counts(ps, function(abund) 1*(abund>0))
ps.pa.neg <- prune_samples(sample_data(ps.pa)$type == "control", ps.pa)
ps.pa.pos <- prune_samples(sample_data(ps.pa)$type == "sample", ps.pa)
# Make data.frame of prevalence in positive and negative samples
df.pa <- data.frame(pa.pos=taxa_sums(ps.pa.pos), pa.neg=taxa_sums(ps.pa.neg),
                    contaminant=contamdf.prev$contaminant)
ggplot(data=df.pa, aes(x=pa.neg, y=pa.pos, color=contaminant)) + geom_point() +
  xlab("Prevalence (Negative Controls)") + ylab("Prevalence (True Samples)")

#prune ASVs identified as contaminants
ps.noncontam.gg <- prune_taxa(!contamdf.prev$contaminant, ps)

# Remove samples with less than MINREADS from phyloseq object
# Remove samples with fewer than 500 reads
ps_over500 <- prune_samples(
  sample_sums(ps.noncontam.gg) >= 500,
  ps.noncontam.gg)

# Remove taxa that now have zero reads after sample filtering
ps_nozeroes.gg <- prune_taxa(
  taxa_sums(ps_over500) > 0,
  ps_over500
)

ps_nozeroes.gg
#Total ITS reads per sample 
reads_ITS <- data.frame(
  sample = sample_names(ps_nozeroes.gg),
  reads = sample_sums(ps_nozeroes.gg),
  marker = "ITS"
)

reads_ITS
write.csv(
  reads_ITS,
  "ITS_read_counts.csv",
  row.names = FALSE)

ps_over500

#ITS plot by itself 
ggplot(reads_ITS, aes(x = sample, y = reads)) +
  geom_col() +
  labs(
    x = "ITS sample",
    y = "Total number of reads"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )
#write.csv(sample_data(ps_nozeroes.gg), "./decontam.csv", row.names=TRUE) ##use to alter metadata file 

#Remove taxa with only domain-level classification
ps_nona<- subset_taxa(ps_over500, !is.na(Phylum))
ps_na_f_removed <- subset_taxa(ps_over500, !is.na(Family))

#alpha-diversity
plot_richness(ps_nona, x="organ", measures=c("Shannon", "Simpson"), color="caste")
alpha_meas = c("Observed", "Chao1", "ACE", "Shannon", "Simpson", "InvSimpson")
rich <- plot_richness(ps_nona, x="organ", measures=alpha_meas,color="caste")
rich+geom_boxplot(data=rich$metadata, aes(x=organ, y=value, color=NULL, alpha=0.05))
richness_values=estimate_richness(ps, split=TRUE, measures=alpha_meas)

##ordinate
# Transform data to proportions as appropriate for Bray-Curtis distanceshttp://127.0.0.1:44685/graphics/plot_zoom_png?width=965&height=900
ps.prop.gg <- transform_sample_counts(ps_nona, function(otu) otu/sum(otu))
#bray
ord.nmds.bray <- ordinate(ps.prop.gg, method="NMDS", distance="bray")
p1 <- plot_ordination(ps.prop.gg, ord.nmds.bray, color="organ", title="Bray NMDS") #+ facet_wrap(~organ, 5)
p1+ stat_ellipse(type = "norm", linetype = 1)  + theme_bw()

#PCoA
ord.nmds.pcoa <- ordinate(ps.prop.gg, method="PCoA", distance="bray")
p2=plot_ordination(ps.prop.gg, ord.nmds.pcoa, color="caste", title="Bray PCoA")+ facet_wrap(~organ, scales="free_x")
p2+ stat_ellipse(type = "norm", linetype = 1)  + theme_bw()

p3=plot_ordination(ps.prop.gg, ord.nmds.pcoa, color="colony", shape="caste", title="Bray PCoA")+ facet_wrap(~organ, scales="free_x")
p3+ stat_ellipse(type = "norm", linetype = 1)  + theme_bw()

#barplots
top50 <- names(sort(taxa_sums(ps), decreasing=TRUE))[1:50]
ps.top50 <- transform_sample_counts(ps, function(OTU) OTU/sum(OTU))
ps.top50 <- prune_taxa(top50, ps.top50)
p = plot_bar(ps.top50, x="samples", fill="Genus") + facet_wrap(~species, 2, scales="free_x")
p

p$data$sample <- factor(levels=p$data$sample(p$data$colony))

#order x axis by organ
p$data$samples <- as.character(p$data$samples)
p$data$samples <- factor(x= p$data$samples, levels= unique(p$data$samples[order(as.character(p$data$organ))]))

p
#order x axis by caste
p$data$samples <- as.character(p$data$samples)
p$data$samples <- factor(x = p$data$samples, 
                         levels = unique(p$data$samples[order(as.character(p$data$caste))]))

p

###STATS

#get OTU table
OTU1=as(otu_table(ps_nona),"matrix")
if(taxa_are_rows(ps_nona)){OTU1<-t(OTU1)}
OTUdf=as.data.frame(OTU1)

#permanova using vegan
metadata_decontam <- read_excel("H:/My Drive/Khadempour_Lab/Projects/Honeypot_ant/Amplicon_Seq/FASTQ/analyses_with_new_seq/DADA2_combinedseq/metadata_decontam_over500.xlsx")

#remove negative control
metadata_decontam <- subset(metadata_decontam, caste != 'neg-pc')
BC.dist=vegdist(OTUdf, distance="bray")
adonis2(BC.dist ~ caste*organ, data = metadata_decontam, permutations = 1000) 
adonis2(BC.dist ~ organ*caste, data = metadata_decontam, permutations = 1000)
adonis2(BC.dist ~ organ, data = metadata_decontam, permutations = 1000)
adonis2(BC.dist ~ caste, data = metadata_decontam, permutations = 1000)
adonis2(BC.dist ~ colony, data = metadata_decontam, permutations = 1000)
adonis2(BC.dist ~ genus*organ, data = metadata_decontam, permutations = 1000)

###subsetsamples
ps_nobrood=subset_samples(ps_nona, caste !="brood")
ps_nolasius=subset_samples(ps_nona, caste!='worker-lasius')
new_ps.gg=subset_samples(ps_nona, caste != "worker-lasius" & caste != "brood" & caste != 'neg-pc')
midgut_ps.gg=subset_samples(new_ps.gg, organ != "crop")
crop_ps.gg=subset_samples(new_ps.gg, organ != "midgut")
worker_ps=subset_samples(new_ps.gg, caste != "replete")
worker_crop_ps=subset_samples(worker_ps, organ != "midgut")
replete_crop_ps=subset_samples(crop_ps.gg, caste != "worker")
amber_replete_ps=subset_samples(replete_crop_ps, crop_color2 == "amber")
x1=subset_samples(replete_crop_ps, colony=="X1")

#get OTU table
OTUgg=as(otu_table(new_ps.gg),"matrix")
if(taxa_are_rows(new_ps.gg)){OTUgg<-t(OTUgg)}
OTUnew.gg=as.data.frame(OTUgg)
BC.dist2=vegdist(OTUnew.gg, distance="bray")

OTUm=as(otu_table(midgut_ps.gg),"matrix")
if(taxa_are_rows(midgut_ps.gg)){OTUm<-t(OTUm)}
OTUmid=as.data.frame(OTUm)
BC.dist3=vegdist(OTUmid, distance="bray")

OTUc=as(otu_table(crop_ps.gg),"matrix")
if(taxa_are_rows(crop_ps.gg)){OTUc<-t(OTUc)}
OTUcrop=as.data.frame(OTUc)
BC.dist4=vegdist(OTUcrop, distance="bray")

OTU_rc=as(otu_table(replete_crop_ps), "matrix")
if(taxa_are_rows(replete_crop_ps)){OTU_rc<-t(OTU_rc)}
OTUrcrop=as.data.frame(OTU_rc)
BC.dist5=vegdist(OTUrcrop, distance="bray")

OTU_amber=as(otu_table(amber_replete_ps), "matrix")
if(taxa_are_rows(amber_replete_ps)){OTU_amber<-t(OTU_amber)}
OTUa=as.data.frame(OTU_amber)
BC.dist6=vegdist(OTUa, distance="bray")

OTU_worker=as(otu_table(worker_crop_ps), "matrix")
if(taxa_are_rows(worker_crop_ps)){OTU_worker<-t(OTU_worker)}
OTUw=as.data.frame(OTU_worker)
BC.dist7=vegdist(OTUw, distance="bray")

OTUnb=as(otu_table(ps_nobrood), "matrix")
if(taxa_are_rows(new_ps.gg)){OTUnb<-t(OTUnb)}
OTUnb.gg=as.data.frame(OTUnb)
BC.dist8=vegdist(OTUnb.gg, distance="bray")

#transform
ps.prop_new <- transform_sample_counts(new_ps.gg, function(otu) otu/sum(otu))

#permanova
##subsets of all possible metadata combinations
metadata_nz_nb <- subset(metadata_decontam, caste!='brood')
metadata_nz_nlb <- subset(metadata_decontam, caste != "worker-lasius" & caste != "brood")
metadata_nz_nlb_mid <- subset(metadata_nz_nlb, organ == 'midgut')
metadata_nz_nlb_crop <- subset(metadata_nz_nlb, organ == 'crop')
metadata_nz_nlb_replete_crop <- subset(metadata_nz_nlb_crop, caste == 'replete')
#metadata_nz_nlb_amber_crop <- read_excel("H:/My Drive/Khadempour_Lab/Projects/Honeypot_ant/Amplicon_Seq/FASTQ/without_qiagen/metadata/metadata_decontam_nolasius_orbrood_amber_crop.xlsx")
metadata_nz_nlb_worker <-subset(metadata_nz_nlb, caste == 'worker')
metadata_nz_nlb_worker_crop <- subset(metadata_nz_nlb_crop, caste == 'worker')
x1r1c <- subset(metadata_nz_nlb_crop, sample =="X1R1C16Scombined")

##permanova - no brood or lasius
adonis2(BC.dist2 ~ caste, data = metadata_nz_nlb, permutations = 1000)
adonis2(BC.dist2 ~ organ, data = metadata_nz_nlb, permutations = 1000)
adonis2(BC.dist2 ~ colony, data = metadata_nz_nlb, permutations = 1000)
adonis2(BC.dist2 ~ organ*colony, data = metadata_nz_nlb, permutations = 1000)

#midguts only
adonis2(BC.dist3 ~ colony, data = metadata_nz_nlb_mid, permutations = 1000)
adonis2(BC.dist3 ~ caste, data = metadata_nz_nlb_mid, permutations = 1000)
#crops only
adonis2(BC.dist4 ~ colony, data = metadata_nz_nlb_crop, permutations = 1000)
adonis2(BC.dist4 ~ caste, data = metadata_nz_nlb_crop, permutations = 1000)
#replete crops
adonis2(BC.dist5 ~ crop_color, data = metadata_nz_nlb_replete_crop, permutations = 1000)
adonis2(BC.dist5 ~ crop_color2, data = metadata_nz_nlb_replete_crop, permutations = 1000)
adonis2(BC.dist5 ~ colony, data = metadata_nz_nlb_replete_crop, permutations = 1000)
#amber only
adonis2(BC.dist6 ~ colony, data = metadata_nz_nlb_amber_crop, permutations = 1000)
#worker only
adonis2(BC.dist7 ~ colony, data = metadata_nz_nlb_worker_crop, permutations = 1000)
#no brood
adonis2(BC.dist8 ~ organ*genus, data=metadata_nz_nb,permutations=1000 )



#pcoa
ps.prop2gg <- transform_sample_counts(new_ps.gg, function(otu) otu/sum(otu))  #new_ps.gg = no lasius, brood, or neg ctrl
ord.nmds.pcoa2 <- ordinate(ps.prop2gg, method="PCoA", distance="bray")
p4=plot_ordination(ps.prop2gg, ord.nmds.pcoa2, color="colony", title="Bray PCoA") + facet_wrap(~organ,scales="free_x")
#p4=plot_ordination(ps.prop2gg, ord.nmds.pcoa2, color="organ", title="Bray PCoA")+ facet_wrap(~caste,scales="free_x")
p4+ stat_ellipse(type = "norm", linetype = 1)  + theme_bw()


#crop pcoa
ps.prop.c.gg <- transform_sample_counts(replete_crop_ps, function(otu) otu/sum(otu))
ord.nmds.pcoa2 <- ordinate(ps.prop.c.gg, method="PCoA", distance="bray")
p4=plot_ordination(ps.prop2gg, ord.nmds.pcoa2, color="colony", title="Bray PCoA")#+ facet_wrap(~organ,scales="free_x")
#p4=plot_ordination(ps.prop.c.gg, ord.nmds.pcoa2, color="crop_color2", title="Bray PCoA") + facet_wrap(~organ, scales="free_x")
p4+ stat_ellipse(type = "norm", linetype = 1)  + theme_bw()

##rarefaction - vegan
rarecurve(OTUnew.gg,step=100, lwd=2, ylab="ASVs", label=F)

##barplot just replete crops
top50 <- names(sort(taxa_sums(new_ps.gg), decreasing=TRUE))[1:50]
ps.top50 <- transform_sample_counts(new_ps.gg, function(OTU) OTU/sum(OTU))
ps.top50 <- prune_taxa(top50, ps.top50)
p2=plot_bar(ps.top50, x="samples", fill="Genus") + facet_wrap(~caste~organ, 2, scales="free_x", labeller=labeller(.multi_line=FALSE))
p2 + theme(strip.text.x = element_text(size = 15))


#order x axis by caste
p2$data$samples <- as.character(p2$data$samples)
p2$data$samples <- factor(x = p2$data$samples, 
                          levels = unique(p2$data$samples[order(as.character(p2$data$caste))]))

#order x axis by caste
p2$data$samples <- factor(x = p2$data$samples, 
                          levels = unique(p2$data$samples[order(as.character(p2$data$colony))]))
p2

##qPCR data
#new_ps.gg only myrmecocystus
qpcr_data <- read_excel("H:/My Drive/Khadempour_Lab/Projects/Honeypot_ant/Amplicon_Seq/FASTQ/analyses_with_new_seq/DADA2_combinedseq/qpcr.xlsx")
myrme_qpcr <- subset(qpcr_data, caste != "lasius"& caste != 'brood' & status != 'no')
myrme_qpcr <- data.frame(myrme_qpcr)
#transpose OTU tables so that ASVs are rows not columns (because that creates a name mismatch error)
otu_table(new_ps.gg)<-t(otu_table(new_ps.gg))
# https://search.r-project.org/CRAN/refmans/HTSSIP/html/OTU_qPCR_trans.html
transformed_new_ps <- OTU_qPCR_trans(new_ps.gg, myrme_qpcr, sample_idx = "Sample", value_idx = "Average")


#plot
library(ggbreak)
top50 <- names(sort(taxa_sums(transformed_new_ps), decreasing=TRUE))[1:50]
ps.top50 <- prune_taxa(top50, transformed_new_ps)
p2=plot_bar(transformed_new_ps, x="samples", fill="Genus") + scale_y_break(c(1e+06, 5e+06)) + scale_y_break(c(5.1e+06, 1e+07))
p2 + facet_wrap(~caste~organ, 2, scales="free_x", labeller=labeller(.multi_line=FALSE))
p2 + theme(strip.text.x = element_text(size = 15), legend.position = "none") 
p2
