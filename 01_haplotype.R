### 

pacman::p_load(pegas,ape,phylotools,dplyr,Biostrings,insect,magrittr)

# rm.sequence.fasta("em_alignments.fas", outfile = "em_alignments.fas", to.rm = "YH79-WA_USA_Washington_Whidbey_Island")

# resources 
# file:///Users/yasminehentati/Downloads/haplotypenetworks_v2(2).html
# https://cran.r-project.org/web/packages/pegas/vignettes/PlotHaploNet.pdf
cox1 <- read.FASTA("EM all sequences COX1.fas", type = "DNA") 
cob <- read.FASTA("EM all sequences COB.fas", type = "DNA")
nad2 <- read.FASTA("EM all sequences NAD2.fas", type = "DNA")

# remove gene names from labels
names(cob) <- gsub("_COB$", "", names(cob))
names(cox1) <- gsub("_COX1$", "", names(cox1))
names(cox1) <- gsub("_cox1_", "", names(cox1))
names(cob) <- gsub("_cob_", "", names(cob))
names(nad2) <- gsub("_NAD2$", "", names(nad2))
names(nad2) <- gsub("_nad2_", "", names(nad2))

names(nad2)

# find ones that exist in both
matching_labels <- intersect(names(cob), names(cox1))

print(matching_labels)
matching_labels <- intersect(matching_labels, names(nad2))

# subset both DNAbin objects to keep only matching labels
dna_cob_matched <- cob[matching_labels]
dna_cox1_matched <- cox1[matching_labels]
dna_nad2_matched <- nad2[matching_labels]

# turn into DNAStringSet
dna_cob_matched <- dna_cob_matched %>% as.character %>% 
  lapply(.,paste0,collapse="") %>% unlist %>% DNAStringSet

dna_cox1_matched <- dna_cox1_matched %>% as.character %>% 
  lapply(.,paste0,collapse="") %>% unlist %>% DNAStringSet

dna_nad2_matched <- dna_nad2_matched %>% as.character %>% 
  lapply(.,paste0,collapse="") %>% unlist %>% DNAStringSet

# Concatenate sequences
dna_combined <- paste0(dna_cob_matched, dna_cox1_matched,
                       dna_nad2_matched)

# Convert back to DNAbin
em_alignments <- as.DNAbin(DNAStringSet(dna_combined))
names(em_alignments) <- matching_labels

# we only want one sequence per haplotype so lets remove some 
sequences_to_remove <- c(1:3,# only keep YH130 from Whidbey
  7:10,19:79,81:97,103:128,130:135,139:143,146:153,155:156,
  158:159,161:178,180:184,186:189)

# remove sequences by filtering out names we specified 
em_alignments <- em_alignments[setdiff(seq_along(em_alignments), 
                                       sequences_to_remove)] 

seg.sites(em_alignments, trailingGapsAsN = TRUE)

head(em_alignments)
names <- labels(em_alignments)
names(em_alignments)

# em_alignments %>% 
loc <- sample(c("north","south"),22,replace=T)
meta <- data.frame(cbind(names,loc))

hap <- haplotype(em_alignments,strict = TRUE)
?haplotype
hapInfo <- utils::stack(setNames(attr(hap,"index"),rownames(hap)))
names(hapInfo) <- c("index","haplotype")

merged <- data.frame(cbind(hapInfo,meta[hapInfo$index,]))

net <- haploNet(hap)
class(net)

# look at steps between haplotypes
View(table(names(em_alignments)))

names(em_alignments)

ind.hap<-with(
  utils::stack(setNames(attr(hap, "index"), rownames(hap))), 
  table(hap=ind, pop=names(em_alignments)[values])
)

colnames(ind.hap)
class(ind.hap)
print(ind.hap)

# Filter rows where freq == 1
# df_filtered <- subset(ind.hap, freq == 1)
str(ind.hap)

# Convert the table to a data frame
df <- as.data.frame(ind.hap)


# Filter to only rows where the freq (Freq) is 1
df_filtered <- subset(df, Freq == 1)
# reorder haplotypes before plotting 

(sz <- summary(hap))
library(here)
pdf(file = here("haploplot2.pdf"))
plot(net, size = 8)
dev.off()
library(readr)
write_csv(merged, "merged.csv")
# Convert the table to a data frame
df <- as.data.frame(ind.hap)

# Filter to only rows where the freq (Freq) is 1
df_filtered <- subset(df, Freq == 1)

# calclate distance

d <- dist.dna(hap, "K80")
nt <- rmst(d, quiet = TRUE)
sz <- summary(hap)
nt.labs <- attr(nt, "labels")
sz <- sz[nt.labs]
plot(nt)
plot(nt, size = sz)


# check haplotype plot options
names(getHaploNetOptions())
setHaploNetOptions(show.mutation = 1, labels = TRUE)

plot(net,size=4)
merged

plot(nt, size=attr(net, "freq"), scale.ratio = 2, cex = 0.8, pie=ind.hap) 

legend(50,50, colnames(ind.hap), col=rainbow(ncol(ind.hap)), pch=20)


#View(diffHaplo(hap, a = "I", b = "II", strict = TRUE))

hapnet <- haploNet(hap)
print.default(hapnet)
# View(hapnet)

alview(em_alignments, showpos = FALSE)
base.freq(em_alignments)
image(em_alignments)

class(em_alignments)

# export alignments
write.dna(em_alignments, file = "yh_em_alignments.fasta", format = "fasta", nbcol = -1, colw = 10000)
em_alignments <- read.FASTA("yh_em_alignments.fasta", type = "DNA")

# calcuate frequences
# need population/region for this function

class(em_alignments)
head(em_alignments)
haploFreq(em_alignments, split = "_", haplo = hap)
          

### Plot with network
library(network)
xy <- plot(as.network(em_alignments))
?as.network
xy <- list(x = xy[, 1], y = xy[, 2])
size <- round(sqrt(attr(net3, "freq")))
plot(net3, size = size, xy = xy, pie = ind.hap3, legend = TRUE, threshold = 0)


ind.hap<-with(
  stack(setNames(attr(h, "index"), rownames(h))), 
  table(hap=ind, pop=rownames(x)[values])
)


# let's try useing geneHapR


library(devtools)
library(remotes)

# options(buildtools.check = function(action) TRUE )
# remotes::install_github("Bioconductor/Biostrings")
# if (!require("BiocManager", quietly = TRUE))
#   install.packages("BiocManager")
BiocManager::install("rtracklayer")
library(Biostrings)
library(GenomicRanges)
library(rtracklayer)
library(geneHapR)
install.packages("msa")
library(msa)


# calculate
em_hapr <- import_seqs("em_alignments.fas")

hapResult <- seqs2hap(seqs = em_hapr, #,
                      Ref = names(em_hapr)[1],
                      hapPrefix = "H",
                      hetero_remove = FALSE,
                   na_drop = FALSE,
                      maxGapsPerSeq = 0.25
                   )

sites(hapResult)
values <- paste0("newInfo",c(1:2011))


hapResult <- addINFO(hapResult, values = values,replace = TRUE)

hapSummary <- hap_summary(hapResult)
plotHapTable(hapSummary)

hapNet <- get_hapNet(hapSummary# ,
                   #   AccINFO = AccINFO,
                  #    groupName = "Type"
                   )

plotHapNet(hapNet,
           size = "freq",                   # circle size
           scale = "log2",                 # scale circle with 'log10(size + 1)'
           cex = 0.8,                       # size of hap symbol
           col.link = 2,                    # link colors
           link.width = 2,                  # link widths
           show.mutation = 2,               # mutation types one of c(0,1,2,3)
           legend = c(-12.5, 7))        # legend position
