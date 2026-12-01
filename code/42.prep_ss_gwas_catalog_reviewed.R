# Set the paths below to the corresponding locations on your system
pathShare<-"/path/to/bangladesh/gwas_summ_stats_for_sharing/"
pathSummStats<-"/path/to/bangladesh/regenie_output/"

setwd(pathShare)

library(tidyverse)
library(vroom)

phenodf<-data.frame(name=c("Anti_HBs","Dtxd","FHA","HiB","Measles","Prn","Ptx","Ttx"),
                    pheno=c("antiHBs","antiDT","antiFHA","antiHiB","antiMeasles","antiPRN","antiPT","antiTT"))

for(i in 1:nrow(phenodf)){
  ss<-vroom(paste0(pathSummStats, "bangladesh_step2_qq_", phenodf$name[i], ".txt.gz")) %>%
  rename(chromosome=Chr) %>%
  rename(base_pair_location=Pos) %>%
  rename(effect_allele=Alt) %>%
  rename(other_allele=Ref) %>%
  rename(beta=Effect) %>%
  mutate(standard_error=str_replace(str_extract(Info,"REGENIE_SE=[0-9\\-\\.]*"),"REGENIE_SE=","")) %>%
  rename(effect_allele_frequency=AAF) %>%
  rename(p_value=Pval) %>%
  rename(n=Num_Cases) %>%
  dplyr::select(c(chromosome,
                  base_pair_location,
                  effect_allele,
                  other_allele,
                  beta,
                  standard_error,
                  effect_allele_frequency,
                  p_value,
                  n))
  vroom_write(ss,paste0("gwas_catalog_",phenodf$pheno[i],".tsv.gz"))
}
