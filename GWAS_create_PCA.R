### Written by Dr Pirita Paajanen

library(tidyverse)
library(readxl)
library(dplyr)

#pop structure is always the same, needs to be read in and so does the phenotypes


########
### THis time only for phenotyped lines the population structure

kmer <- read_tsv("200K.first.tsv", col_names=FALSE)
#accessions <- read_tsv("200.accessions.txt", col_names=FALSE)
bl_phenotyped <- read_tsv("modified_unified_list.txt", col_names=FALSE)
bl_phenotyped
accessions <- bl_phenotyped %>% pull(Line)
accession <- bl_phenotyped %>% pull(X1)

kmer_phen <- kmer %>% select(all_of(accessions))


data.pca <- princomp(kmer)
summary(data.pca)

comps <- data.pca$loadings[, 1:1062]
comps
data_names <- cbind(bl_phenotyped, comps)
View(data_names)
write_tsv(data_names,"PCA_full.tsv")
## THIS IS NEEDED




######
wheat_blast <- read_tsv("watkins_wheatblast_phenotypes.txt", col_names=TRUE)
wheat_blast_filtered  <- wheat_blast %>% filter(Accession %in% accession)
write_tsv(wheat_blast_filtered,"watkins_wheatblast_phenotypes_311.txt")

