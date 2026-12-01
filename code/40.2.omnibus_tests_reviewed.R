#module load R/4.3.2-gfbf-2023a

library(tidyverse)
library(vroom)

not_all_na <- function(x) any(!is.na(x))

# Set the paths below to the corresponding locations on your system
pathRegenie<-"/path/to/bangladesh/regenie_files/"
pathHLA<-"/path/to/bangladesh/regenie_output/hla_imputed_final_for_omnibus.raw"
pathAA<-"/path/to/bangladesh/regenie_output/full_hla_aa_for_omnibus.raw"
pathOut<-"/path/to/bangladesh/omnibus/"
pathPGS<-"/path/to/bangladesh/regenie_output/bangladesh_step1_"

covar<-vroom(paste0(pathRegenie,"covar.tsv.gz"))
pheno<-vroom(paste0(pathRegenie,"pheno.tsv.gz"))

#load pgs
locphe<-data.frame(pheno=c("measles","ptx","fha","prn","dtxd","ttx","hib","anti_hbs"),
                    loc=c(17:24),
                    name_pheno=c("qq_measles", "qq_ptx", "qq_FHA", "qq_Prn", "qq_Dtxd","qq_Ttx", "qq_HiB", "qq_Anti_HBs"))

pgs<-list()

for(i in 1:8){
  locn<-locphe$loc[i]
  phen<-locphe$pheno[i]

  #first load
  tmp_col<-read_delim(paste0(pathPGS,locn,".loco.gz"),n_max=1,col_names=FALSE)
  tmp<-vroom(paste0(pathPGS,locn,".loco.gz"), col_names=FALSE,skip=1)
  colnames(tmp)<-c("chr",c(tmp_col[1,-c(1)]))
  tmp<-tmp %>% select(where(not_all_na))

  #now transpose
  n <- colnames(tmp)[-1]
  tmp<-t(tmp[,-1])
  rownames(tmp)<-NULL
  tmp<-as.data.frame(tmp)
  colnames(tmp)<-paste0("chr",c(1:23))
  tmp$cnames<-n

  tmp<-tmp %>%
    separate(cnames,into=c("FID","IID"),sep="_urn") %>%
    mutate(IID=paste0("urn",IID)) %>%
    relocate(c(FID,IID))

  pgs[[phen]]<-tmp
}

#load HLA and aa
aa<-vroom(pathAA)
aa_list<-data.frame(single_aa=colnames(aa)[-c(1:6)]) %>%
  mutate(pos_aa=str_extract(single_aa,"^[A-Z0-9]*\\_*\\-*[0-9]*")) %>%
  group_by(pos_aa) %>%
  mutate(count=n()) %>%
  ungroup() %>%
  filter(count>2) 
pos_aa_list<-aa_list %>% dplyr::select(pos_aa) %>% distinct() %>% pull(pos_aa)

hla<-vroom(pathHLA)
hla_list<-data.frame(allele=colnames(hla)[-c(1:6)]) %>%
  mutate(gene=str_extract(allele,"^[A-Z0-9]*\\_*\\-*[0-9]*")) %>%
  group_by(gene) %>%
  mutate(count=n()) %>%
  ungroup() %>%
  filter(count>2) 
gene_list<-hla_list %>% dplyr::select(gene) %>% distinct() %>% pull(gene)

omnibus_aa<-c()
omnibus_hla<-c()

for(i in 1:8){
  name_pheno<-locphe$pheno[i]
  name_gwas<-locphe$name_pheno[i]

  tmp_comb<-pheno[,c("FID","IID",name_gwas)] %>%
    inner_join(covar,.) %>%
    inner_join(.,pgs[[name_pheno]]) %>%
    dplyr::select(-chr6)

  null_form<-"PC1+PC2+PC3+PC4+PC5+PC6+PC7+PC8+PC9+PC10+Sex+Cohort+chr1+chr2+chr3+chr4+chr5+chr7+chr8+chr9+chr10+chr11+chr12+chr13+chr14+chr15+chr16+chr17+chr18+chr19+chr20+chr21+chr22+chr23"
  null_mod<-lm(as.formula(paste(name_gwas, "~", null_form)),data=tmp_comb)

  for(j in 1:length(pos_aa_list)){
    tmp_aa<-aa_list %>% 
      filter(pos_aa==pos_aa_list[j]) %>%
      pull(single_aa)
    add_form<-paste0("`",tmp_aa[1],"`")
    for(k in 2:length(tmp_aa)){
      add_form<-paste0(add_form,"+","`",tmp_aa[k],"`")
    }
    add_form<-paste0(null_form,"+",add_form)

    tmp<-inner_join(tmp_comb,aa %>% dplyr::select(c(FID,IID,all_of(tmp_aa))))
    full_mod<-lm(as.formula(paste(name_gwas, "~", add_form)),data=tmp)

    an_res<-anova(null_mod,full_mod)

    omnibus_aa<-data.frame(pheno=name_pheno, aa_position=pos_aa_list[j], n_aa=an_res[2,3], F=an_res[2,5],p=an_res[2,6]) %>%
      bind_rows(omnibus_aa,.)
  }

  for(j in 1:length(gene_list)){
    tmp_hla<-hla_list %>% 
      filter(gene==gene_list[j]) %>%
      pull(allele)
    add_form<-paste0("`",tmp_hla[1],"`")
    for(k in 2:length(tmp_hla)){
      add_form<-paste0(add_form,"+","`",tmp_hla[k],"`")
    }
    add_form<-paste0(null_form,"+",add_form)

    tmp<-inner_join(tmp_comb,hla %>% dplyr::select(c(FID,IID,all_of(tmp_hla))))
    full_mod<-lm(as.formula(paste(name_gwas, "~", add_form)),data=tmp)

    an_res<-anova(null_mod,full_mod)

    omnibus_hla<-data.frame(pheno=name_pheno, gene=gene_list[j], n_allele=an_res[2,3], F=an_res[2,5],p=an_res[2,6]) %>%
      bind_rows(omnibus_hla,.)
  }
}

write_tsv(omnibus_aa,paste0(pathOut,"omnibus_aa.tsv.gz"))
write_tsv(omnibus_hla,paste0(pathOut,"omnibus_hla.tsv.gz"))
