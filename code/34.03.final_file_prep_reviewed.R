library(tidyverse)

# Set the paths below to the corresponding locations on your system
pathWD<-"/path/to/1000G_GRCh37/1000G_harmonized/"

grch37_loading_raw<-read_tsv(paste0(pathWD,"grch37_pca_bangladesh.eigenvec.allele"))
grch37_loading<-grch37_loading_raw %>%
  dplyr::select(-c(REF, ALT, `#CHROM`)) %>%
  mutate(ID_raw=ID) %>%
  separate(ID_raw, c("chr_raw", "pos", "REF", "ALT"), ":") %>%
  dplyr::select(-c(chr_raw,pos)) %>%
  relocate(ID, ALT, REF) %>%
  filter(A1==ALT) %>%
  dplyr::select(-c(REF,A1))

grch37_freq_raw<-read_csv(paste0(pathWD, "grch37_freq_bangladesh.frq.csv"), col_names=TRUE)
grch37_freq<- grch37_freq_raw %>%
  dplyr::select(-c(CHR, NCHROBS, A2)) %>%
  mutate(`#ID`=SNP) %>%
  separate(SNP, c("chr", "pos", "REF", "ALT")) %>%
  mutate(ALT1_FREQ=ifelse(A1==ALT, MAF, 1-MAF)) %>%
  dplyr::select(`#ID`, REF, ALT, ALT1_FREQ)


#write files
write_tsv(grch37_loading, paste0(pathWD, "grch37_bangladesh_loading.tsv"))
write_tsv(grch37_freq, paste0(pathWD, "grch37_bangladesh_freq.tsv"))
