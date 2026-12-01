#  module load R/4.1.0-foss-2021a


library(vroom)
library(tidyverse)

# Set the paths below to the corresponding locations on your system
pathHLA<-"/path/to/vaccgene/Burkina_Johannesburg_Uganda_allele_aa_dosage_reordered.gen.gz"
pathOut<-"/path/to/bangladesh/african_drb/"

Sys.setenv("VROOM_CONNECTION_SIZE"=131072*10)
dat<-vroom(pathHLA, col_names=FALSE, delim=" ")
colnames(dat)<-c("CHROM", "ID", "POS", "REF", "ALT", paste0(rep(paste0("sample_",c(1:((ncol(dat)-5)/3))),each=3), c("_1", "_2", "_3")))

dat<-dat %>%
  filter(CHROM=="6") %>%
  mutate(QUAL=".") %>%
  mutate(FILTER="PASS") %>%
  mutate(FORMAT="GT") %>%
  mutate(INFO=".") %>%
  mutate(REF=ifelse(REF=="P", "C", "REF")) %>%
  relocate(c(CHROM,POS,ID,REF,ALT,QUAL,FILTER,INFO,FORMAT))

for(i in 1:((ncol(dat)-9)/3)){
  print(i)
  dat<-dat %>%
    mutate(!!paste0("sample_",i):=ifelse(!!as.name(paste0("sample_", i, "_1")) > !!as.name(paste0("sample_",i,"_2")),
                                         ifelse(!!as.name(paste0("sample_", i, "_1")) > !!as.name(paste0("sample_", i, "_3")),
                                                "1/1",
                                                "0/0"),
                                         ifelse(!!as.name(paste0("sample_", i, "_2")) > !!as.name(paste0("sample_", i, "_3")),
                                                "0/1",
                                                "0/0"))) %>%
    dplyr::select(-c(paste0(rep(paste0("sample_",i),3),c("_1", "_2", "_3"))))
}

dat<-dat  %>%
  arrange(CHROM, POS) %>%
  rename(`#CHROM`=CHROM)

vroom_write(dat, paste0(pathOut, "hla_alleles_pre_vcf.tsv.gz"))
