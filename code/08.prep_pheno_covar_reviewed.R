library(tidyverse)
library(readxl)

# Set the paths below to the corresponding locations on your system
pathPheno<-"/path/to/bangladesh/phenotype_data/"
pathRegenie<-"/path/to/bangladesh/regenie_files/"
pathProvide<-"/path/to/provide_genotypes/"
pathCrypto<-"/path/to/crypto_genotypes/"
pathQC<-"/path/to/bangladesh/hla_qc_files/"

#PCs
providePC<-read_delim(paste0(pathRegenie, "topmed_regenie_step1_pca.eigenvec"),
                      col_names = c("FID", "IID", paste0("PC", c(1:10))),
                      delim=" ") %>%
  filter(str_detect(IID, "PROVIDE"))

cryptoPC<-read_delim(paste0(pathRegenie, "topmed_regenie_step1_pca.eigenvec"),
                     col_names = c("FID", "IID", paste0("PC", c(1:10))),
                     delim=" ") %>%
  filter(str_detect(IID, "crypto"))

#provide cohort
provideKey<-read_xlsx(paste0(pathPheno, "provide_master_id_key_020719.xlsx"),
                      col_names = c("provide_name", "ID", "IID")) %>%
  dplyr::select(-provide_name) %>%
  mutate(FID=IID) %>%
  relocate(FID, IID, ID)

provideHB<-read_xlsx(paste0(pathPheno, "master_PROVIDE_hbsag_Sept15.xlsx")) %>%
  dplyr::select(c(ID, ResultTrans)) %>%
  mutate(Anti_HBs=gsub("[><]*", "", ResultTrans)) %>%
  mutate(Anti_HBs=ifelse(Anti_HBs=="NA", NA, Anti_HBs)) %>%
  dplyr::select(-ResultTrans) %>%
  filter(!is.na(Anti_HBs)) %>%
  mutate(Anti_HBs=as.numeric(Anti_HBs)) %>%
  group_by(ID) %>%
  summarise(Anti_HBs=mean(Anti_HBs)) %>%
  ungroup() %>%
  merge(provideKey, .) %>%
  dplyr::select(-ID)

providePheno<-read_xlsx(paste0(pathPheno, "Final results Bangladesh.xlsx"),
                        range="B1:I583") %>%
  mutate(Patient_ID=gsub("-", "", Patient_ID)) %>%
  mutate(Patient_ID=str_extract(Patient_ID,"BVC[0-9]{4}")) %>%
  rename(ID=Patient_ID,
         Measles=`Measles (IU/ml)`,
         Ptx=`Ptx (EU/ml)`,
         FHA=`FHA (EU/ml)`,
         Prn=`Prn (EU/ml)`,
         Dtxd=`Dtxd (IU/ml)`,
         Ttx=`Ttx (IU/ml)`,
         HiB=`HiB (ng/ml)`) %>%
  mutate_all(gsub, pattern="empty", replacement=NA) %>%
  mutate_at(.tbl=., .vars=vars(Measles, Ptx, FHA, Prn, Dtxd, Ttx, HiB), .funs=as.numeric) %>%
  merge(provideKey, ., all=TRUE) %>% 
  dplyr::select(-ID) %>%
  filter(!is.na(IID)) %>%
  merge(.,provideHB, all=TRUE) %>% 
  filter(!is.na(IID)) %>%
  filter(!is.na(Measles) |
           !is.na(Ptx) |
           !is.na(FHA) |
           !is.na(Prn) |
           !is.na(Dtxd) |
           !is.na(Ttx) |
           !is.na(HiB) |
           !is.na(Anti_HBs))

provideCovar<-read_delim(paste0(pathProvide, "provide_chr1.fam"),
                         col_names=FALSE,
                         delim=" ") %>%
  dplyr::select(c(X1, X5)) %>%
  rename(IID=X1) %>%
  rename(Sex=X5) %>%
  merge(providePC, ., all=TRUE) %>% 
  filter(!is.na(IID)) %>%
  filter(IID %in% providePheno$IID)

providePheno<-providePheno %>%
  filter(IID %in% provideCovar$IID)

#crypto cohort
cryptoKey<-read_xlsx(paste0(pathPheno, "Tial_HepB_Ab_020719.xlsx"),
                      range="K1:P693") %>%
  rename(FID=Vlookup_FID) %>%
  rename(IID=Vlookup_FID_numbers) %>%
  rename(ID=AccNumber) %>%
  dplyr::select(c(FID, IID, ID)) %>%
  filter(!is.na(FID) & !is.na(IID))

cryptoHB<-read_xls(paste0(pathPheno, "Tial_HepB_Ab.xls"),
                   range="E1:H693") %>%
  rename(ID=AccNumber,
         Anti_HBs=ResultTrans) %>%
  dplyr::select(c(ID, Anti_HBs)) %>%
  mutate(Anti_HBs=gsub("[a-zA-Z<>() ;]", "", Anti_HBs)) %>%
  mutate(Anti_HBs=as.numeric(Anti_HBs)) %>%
  filter(!is.na(Anti_HBs)) %>%
  group_by(ID) %>%
  summarise(Anti_HBs=mean(Anti_HBs)) %>%
  ungroup() %>%
  merge(cryptoKey,.) %>%
  dplyr::select(-ID)

cryptoPheno<-read_xlsx(paste0(pathPheno, "final data MDTaPHiB.xlsx"),
                       range="B1:L693") %>%
  dplyr::select(-c(Block, Position, Remarks)) %>%
  rename(ID=sample,
         Measles=`Measles (IU/ml)`,
         Ptx=`Ptx (IU/ml)`,
         FHA=`FHA (IU/ml)`,
         Prn=`Prn (IU/ml)`,
         Dtxd=`Dtox (IU/ml)`,
         Ttx=`Ttx (IU/ml)`,
         HiB=`Hib ug/ml`) %>%
  mutate_all(gsub, pattern="empty", replacement=NA) %>%
  mutate_at(.tbl=., .vars=vars(Measles, Ptx, FHA, Prn, Dtxd, Ttx, HiB), .funs=as.numeric) %>%
  merge(cryptoKey, ., all=TRUE) %>% 
  dplyr::select(-ID) %>%
  filter(!is.na(IID)) %>%
  merge(.,cryptoHB, all=TRUE) %>% 
  filter(!is.na(IID)) %>%
  filter(!is.na(Measles) |
           !is.na(Ptx) |
           !is.na(FHA) |
           !is.na(Prn) |
           !is.na(Dtxd) |
           !is.na(Ttx) |
           !is.na(HiB))

cryptoCovar<-read_delim(paste0(pathCrypto, "crypto_chr1.fam"),
                         col_names=FALSE,
                         delim=" ") %>%
  dplyr::select(c(X1, X5)) %>%
  rename(IID=X1) %>%
  rename(Sex=X5) %>%
  merge(cryptoPC, ., all=TRUE) %>% 
  filter(!is.na(IID)) %>%
  filter(IID %in% cryptoPheno$IID)

cryptoPheno<-cryptoPheno %>%
  filter(IID %in% cryptoCovar$IID)

#plots
boxplots<-cryptoPheno %>%
  mutate(Cohort="Crypto") %>%
  bind_rows(., providePheno %>% mutate(Cohort="Provide")) %>%
  dplyr::select(-c(FID,IID)) %>%
  gather(Test, Measurement, Measles:Anti_HBs, factor_key = TRUE) %>%
  mutate(Log_Measurement=log10(Measurement)) %>%
  ggplot(aes(Test, Log_Measurement)) +
  geom_boxplot() +
  facet_wrap(.~Cohort)+
  theme_bw()+
  xlab("")

ggsave(paste0(pathPheno, "boxplots.pdf"), boxplots, height=7, width=12)

#save files for regenie
pheno<-cryptoPheno %>%
  bind_rows(., providePheno) %>%
  mutate(log_measles=log10(Measles)) %>%
  mutate(log_ptx=log10(Ptx)) %>%
  mutate(log_FHA=log10(FHA)) %>%
  mutate(log_Prn=log10(Prn)) %>%
  mutate(log_Dtxd=log10(Dtxd)) %>%
  mutate(log_Ttx=log10(Ttx)) %>%
  mutate(log_HiB=log10(HiB)) %>%
  mutate(log_Anti_HBs=log10(Anti_HBs)) %>%
  mutate(qq_measles=qqnorm(Measles, plot.it=F)$x) %>%
  mutate(qq_ptx=qqnorm(Ptx, plot.it=F)$x) %>%
  mutate(qq_FHA=qqnorm(FHA, plot.it=F)$x) %>%
  mutate(qq_Prn=qqnorm(Prn, plot.it=F)$x) %>%
  mutate(qq_Dtxd=qqnorm(Dtxd, plot.it=F)$x) %>%
  mutate(qq_Ttx=qqnorm(Ttx, plot.it=F)$x) %>%
  mutate(qq_HiB=qqnorm(HiB, plot.it=F)$x) %>%
  mutate(qq_Anti_HBs=qqnorm(Anti_HBs, plot.it=F)$x) %>%
  relocate(FID)

covar<-cryptoCovar %>%
  mutate(Cohort="Crypto") %>%
  bind_rows(., provideCovar %>% mutate(Cohort="Provide")) %>%
  relocate(FID)

write_tsv(pheno, paste0(pathRegenie, "pheno.tsv.gz"))
write_tsv(covar, paste0(pathRegenie, "covar.tsv.gz"))
write_tsv(provideKey, paste0(pathQC, "provide_key.tsv"))

#FOR THE analysis stratified in provide and crypto, need two files for pheno and covar

pheno_provide<-pheno %>% filter(str_detect(IID, "PROVIDE"))
covar_provide<-covar %>% filter(str_detect(IID, "PROVIDE"))
pheno_crypto<-pheno %>% filter(str_detect(IID, "crypto"))
covar_crypto<-covar %>% filter(str_detect(IID, "crypto"))

write_tsv(pheno_provide, paste0(pathRegenie, "pheno_provide.tsv.gz"))
write_tsv(covar_provide, paste0(pathRegenie, "covar_provide.tsv.gz"))
write_tsv(pheno_crypto, paste0(pathRegenie, "pheno_crypto.tsv.gz"))
write_tsv(covar_crypto, paste0(pathRegenie, "covar_crypto.tsv.gz"))
