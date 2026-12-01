#module load R/4.1.0-foss-2021a

# Set the paths below to the corresponding locations on your system
pathSummStats<-"/path/to/bangladesh/regenie_output/"
pathOut<-"/path/to/bangladesh/gwas_summ_stats_for_sharing/"
pathLZ<-"/path/to/bangladesh/locuszoom/"

setwd(pathSummStats)

library(tidyverse)
library(vroom)


pheno<-list.files() %>%
  data.frame(pheno=.) %>%
  filter(str_detect(pheno, "bangladesh_step2_qq_")) %>%
  filter(str_detect(pheno, "gz")) %>%
  mutate(pheno=str_replace(pheno, "bangladesh_step2_qq_", "")) %>%
  mutate(pheno=str_replace(pheno, ".txt.gz", ""))


for(i in 1:nrow(pheno)){
  summ_stats<-vroom(paste0("bangladesh_step2_qq_", pheno$pheno[i], ".txt.gz")) %>%
    filter(Chr==6 & Pos > 27510120 & Pos < 34480577) %>%
    filter(AAF>0.005 & AAF<0.995) %>%
    filter(!is.na(Pval)) %>%
    dplyr::select(c(Name,Pval)) %>%
    rename(MarkerName=Name) %>%
    rename(`P-value`=Pval)
  vroom_write(summ_stats, paste0(pathOut, "metal_locus_zoom_summ_stats_", pheno$pheno[i],".txt.gz"))
}

my_snp_pos_file<-c()
for(i in 1:nrow(pheno)){
  my_snp_pos_file <-vroom(paste0("bangladesh_step2_qq_", pheno$pheno[i], ".txt.gz")) %>%
    filter(Chr==6 & Pos > 27510120 & Pos < 34480577) %>%
    filter(AAF>0.005 & AAF<0.995) %>%
    dplyr::select(c(Name, Chr, Pos)) %>%
    rename(snp=Name,chr=Chr,pos=Pos) %>%
    bind_rows(.,my_snp_pos_file)
}
my_snp_pos_file<-my_snp_pos_file %>% arrange(chr,pos) %>% distinct() #%>% mutate(chr=paste0("chr",chr))
refsnp_trans<-data.frame(rs_orig=my_snp_pos_file$snp,rs_current=my_snp_pos_file$snp)
vroom_write(my_snp_pos_file, paste0(pathLZ,"my_snp_pos_file.txt"))
vroom_write(refsnp_trans, paste0(pathLZ,"refsnp_trans.txt"))

for(i in 1:nrow(pheno)){
  summ_stats<-vroom(paste0("bangladesh_step2_qq_", pheno$pheno[i], ".txt.gz")) %>%
    filter(Chr==6 & Pos > 27510120 & Pos < 34480577) %>%
    filter(AAF>0.005 & AAF<0.995) %>%
    filter(!is.na(Pval)) %>%
    separate(col=Info, into=c("SE", "MAC"), sep=";") %>%
    mutate(SE=as.numeric(str_replace(SE, "REGENIE_SE=",""))) %>%
    mutate(MAC=as.numeric(str_replace(MAC, "MAC=","")))
  vroom_write(summ_stats, paste0(pathOut, "locus_zoom_summ_stats_", pheno$pheno[i],".txt.gz"))
}


for(i in 1:nrow(pheno)){
  summ_stats<-vroom(paste0("bangladesh_step2_qq_", pheno$pheno[i], ".txt.gz")) %>%
    filter(AAF>0.005 & AAF<0.995) %>%
    filter(!is.na(Pval)) %>%
    separate(col=Info, into=c("SE", "MAC"), sep=";") %>%
    mutate(SE=as.numeric(str_replace(SE, "REGENIE_SE=",""))) %>%
    mutate(MAC=as.numeric(str_replace(MAC, "MAC=",""))) %>%
    rename(Hom_Ref=Cases_Ref) %>%
    rename(Het=Cases_Het) %>%
    rename(Hom_Alt=Cases_Alt) %>%
    rename(effect_allele=Alt) %>%
    rename(non_effect_allele=Ref) %>%
    rename(Beta=Effect) %>%
    rename(lower_95ci=LCI_Effect) %>%
    rename(upper_95ci=UCI_Effect) %>%
    rename(effect_allele_freq=AAF) %>%
    dplyr::select(-c("Model", "Num_Cases", "Num_Controls", "Controls_Ref", "Controls_Het", "Controls_Alt"))
  vroom_write(summ_stats, paste0(pathOut, "shareable_summ_stats_", pheno$pheno[i],".txt.gz"))
}
