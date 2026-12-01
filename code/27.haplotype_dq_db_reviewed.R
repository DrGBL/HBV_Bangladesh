
library(tidyverse)
library(vroom)

# Set the paths below to the corresponding locations on your system
pathHap<-"/path/to/bangladesh/final_hla_calls/dqa1_dqb1_complex_count.tsv.gz"
pathPheno<-"/path/to/bangladesh/regenie_files/pheno.tsv.gz"
pathCovar<-"/path/to/bangladesh/regenie_files/covar.tsv.gz"
pathLoco<-"/path/to/bangladesh/regenie_output/bangladesh_step1_21.loco.gz"

hap<-vroom(pathHap)
pheno<-vroom(pathPheno, col_select=c(IID,qq_Dtxd))
covar<-vroom(pathCovar, col_select=-c(FID))
loco<-vroom(pathLoco, col_types = cols(.default = "c")) %>% 
  dplyr::select(-`...1098`) %>%
  t() %>% 
  as.data.frame()

colnames(loco)<-loco[1,]
loco<-loco[-1,]

loco<-loco %>%
  mutate(tmp=row.names(.)) %>%
  separate(tmp, c("IID", "FID"), "_urn") %>%
  dplyr::select(-c(`6`,FID))

colnames(loco)[1:22]<-paste0("chr",colnames(loco)[1:22])
rownames(loco)<- NULL

covar<-left_join(covar,loco)

#now the linear regressions
summ_stats<-data.frame(haplotype=colnames(hap)[2:ncol(hap)],
                        beta=NA,
                        se=NA,
                        p=NA)

for(a in colnames(hap)[2:ncol(hap)]){
  data<-hap %>%
    dplyr::select(c("IID",all_of(a))) %>%
    left_join(.,pheno) %>%
    left_join(.,covar) %>%
    dplyr::select(-IID) %>%
    relocate(qq_Dtxd) %>%
    mutate(across(-c(Cohort), as.numeric)) %>%
    mutate(Cohort=as.factor(Cohort))

  mod<-lm(formula(data), data=data)
  summ_stats$beta[which(summ_stats$haplotype==a)]<-as.numeric(mod$coefficients[which(names(mod$coefficients)==a)])
  summ_stats$se[which(summ_stats$haplotype==a)]<-as.numeric(summary(mod)$coefficients[which(rownames(summary(mod)$coefficients)==a),2])
  summ_stats$p[which(summ_stats$haplotype==a)]<-as.numeric(summary(mod)$coefficients[which(rownames(summary(mod)$coefficients)==a),4])
}
