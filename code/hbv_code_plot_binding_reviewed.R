# Set the paths below to the corresponding locations on your system
pathBinding<-"/path/to/binding_pred/"
pathHLAregenie<-"/path/to/hla_regenie/"
pathAfterWetLab<-"/path/to/paper/after_wet_lab/"

setwd(pathBinding)


#the original Valenzuela HBV adw2 strain is HBSAG_HBVA3
#https://pubmed.ncbi.nlm.nih.gov/7045698/
#https://pubmed.ncbi.nlm.nih.gov/471053/


library(tidyverse)
library(readxl)
library(scales)
library(betareg)
library(vroom)
library(glue)
library(ggtext)
library(ggpubr)
library(seqinr)
library(ggh4x)
library(brunnermunzel)
library(effects)

summ_stats<-c()

for(a in c("aa", "hla")){
  for(p in c("Anti_HBs", "Dtxd", "FHA", "HiB", "measles", "Prn", "ptx", "Ttx")){
    summ_stats<-vroom(paste0(pathHLAregenie, "bangladesh_step2_", a, "_qq_", p, ".regenie.gz"), 
                      col_types = cols(.default = "c"),
                      col_select = -c("Num_Controls", "Controls_Ref", "Controls_Het", "Controls_Alt")) %>%
      separate(col=Info, into=c("se", "mac"), sep = ";") %>%
      mutate(se=gsub("REGENIE_SE=","", se)) %>%
      mutate(mac=gsub("MAC=", "", mac)) %>%
      mutate(analysis=a) %>%
      mutate(across(-c(Name, Ref, Alt, Trait, Cohort, Model, analysis), as.numeric)) %>%
      mutate(gene=str_extract(Name, "^[A-Z0-9]*")) %>%
      mutate(need_to_switch=ifelse(Ref=="A", TRUE, FALSE)) %>%
      mutate(Ref=ifelse(need_to_switch, "C", Ref)) %>%
      mutate(Alt=ifelse(need_to_switch, "A", Alt)) %>%
      mutate(Effect=ifelse(need_to_switch, -Effect, Effect)) %>%
      mutate(AAF=ifelse(need_to_switch, 1-AAF, AAF)) %>%
      mutate(ac=ifelse(need_to_switch, 2*Num_Cases-mac, mac)) %>%
      mutate(Cases_Reftmp=ifelse(need_to_switch, Cases_Alt, Cases_Ref)) %>%
      mutate(Cases_Alttmp=ifelse(need_to_switch, Cases_Ref, Cases_Alt)) %>%
      dplyr::select(-c(Cases_Ref, Cases_Alt)) %>%
      rename(Cases_Ref=Cases_Reftmp)%>%
      rename(Cases_Alt=Cases_Alttmp) %>%
      mutate(aa_pos=ifelse(analysis!="aa", NA, str_extract(Name, "[\\-]*[0-9]+"))) %>%
      bind_rows(summ_stats, .)

  }
}


#check frequency of dimers
dpa1<-read_delim("extracted_alleles_dpa1.raw")
colnames(dpa1)<-gsub("_A", "", colnames(dpa1)) %>% gsub("\\*", "_", .) %>% gsub(":", "", .)
dpa1_a<-colnames(dpa1)[-c(1:6)]
dpb1<-read_delim("extracted_alleles_dpb1.raw")
colnames(dpb1)<-gsub("_A", "", colnames(dpb1)) %>% gsub("\\*", "_", .) %>% gsub(":", "", .)
dpb1_a<-colnames(dpb1)[-c(1:6)]


dpa1_dpb1_simple_count<-left_join(dpa1, dpb1)
for(a in dpa1_a){
  for(b in dpb1_a){
    dpa1_dpb1_simple_count<-dpa1_dpb1_simple_count %>%
      mutate(!!sym(paste0(a,"_",b)):=ifelse(!!sym(a)==1 & !!sym(b)==1,1,0))
  }
}

count_dimers<-colSums(dpa1_dpb1_simple_count[54:ncol(dpa1_dpb1_simple_count)])
names(count_dimers[which(count_dimers>0.01*nrow(dpa1_dpb1_simple_count))]) #these are common enough dimers


###### now binding ######
details<-read_excel("uniprot-compressed_true_download_true_fields_accession_2Creviewed_2C-2022.11.11-14.07.40.57.xlsx") %>%
  dplyr::select(c(Entry, `Entry Name`, Length)) %>%
  rename(Entry_Name=`Entry Name`)

binding_nc<-c()

#dimers with AF > 1%
alleles<-c("HLA-DPA10103-DPB10101",  "HLA-DPA10103-DPB10201",  "HLA-DPA10103-DPB10301",  "HLA-DPA10103-DPB10401",  "HLA-DPA10103-DPB10402",  "HLA-DPA10103-DPB10901",  "HLA-DPA10103-DPB11001", 
           "HLA-DPA10103-DPB11301",  "HLA-DPA10103-DPB11401",  "HLA-DPA10103-DPB12601",  "HLA-DPA10201-DPB10101",  "HLA-DPA10201-DPB10201",  "HLA-DPA10201-DPB10301", 
           "HLA-DPA10201-DPB10401",  "HLA-DPA10201-DPB10402",  "HLA-DPA10201-DPB10901",  "HLA-DPA10201-DPB11001",  "HLA-DPA10201-DPB11301",  "HLA-DPA10201-DPB11401",  "HLA-DPA10201-DPB12601", 
           "HLA-DPA10202-DPB10201",  "HLA-DPA10202-DPB10401",  "HLA-DPA10202-DPB11301")

dpb1_alleles<-c("DPB1*01:01",  "DPB1*02:01",  "DPB1*03:01",  "DPB1*04:01",  "DPB1*04:02",  "DPB1*09:01",  "DPB1*10:01", 
                "DPB1*13:01",  "DPB1*14:01",  "DPB1*26:01",  "DPB1*01:01",  "DPB1*02:01",  "DPB1*03:01", 
                "DPB1*04:01",  "DPB1*04:02",  "DPB1*09:01",  "DPB1*10:01",  "DPB1*13:01",  "DPB1*14:01",  "DPB1*26:01", 
                "DPB1*02:01",  "DPB1*04:01",  "DPB1*13:01") %>% unique()


#dimers with AF>5% (see above)
alleles_five<-c("HLA-DPA10103-DPB10201", "HLA-DPA10103-DPB10401", "HLA-DPA10103-DPB10402",
                "HLA-DPA10103-DPB11301", "HLA-DPA10103-DPB12601", "HLA-DPA10201-DPB10201",
                "HLA-DPA10201-DPB10401", "HLA-DPA10201-DPB11301",
                "HLA-DPA10201-DPB12601")

dpb1_alleles_five<-c("DPB1*02:01", "DPB1*04:01", "DPB1*04:02",
                     "DPB1*13:01", "DPB1*26:01", "DPB1*02:01",
                     "DPB1*04:01", "DPB1*13:01",
                     "DPB1*26:01") %>% unique()

k<-15
strength<-5
binding_nc<-c()

for(i in 1:length(alleles)){

  binding_nc<-read_tsv(paste0("results/binding_", alleles[i] , "_", k, "aa_no_context_full_protein.xls"), skip=2, col_names=c("Pos", "Peptide", "ID", "Target", paste0("X", c(1:8)))) %>%
    rename_all(~c("Pos", "Peptide", "ID", "Target", "Core", "Score", "Rank", "Score_BA", "nM", "Rank_BA", "Ave", "NB")) %>%
    mutate(alleles=alleles[i]) %>%
    separate(col=ID, into=c("prefix", "Entry", "Entry_Name"), sep="\\|") %>%
    dplyr::select(-prefix) %>%
    left_join(., details) %>%
    mutate(Pos=as.numeric(Pos)) %>%
    mutate(Length=as.numeric(Length)) %>%
    mutate(Pos=Pos+400-Length) %>%
    mutate(Binding_EL=ifelse(Rank<=1, 
                             "Strong",
                             ifelse(Rank<=strength,
                                    "Weak",
                                    "None"))) %>%
    mutate(Binding_BA=ifelse(Rank_BA<=1, 
                             "Strong",
                             ifelse(Rank_BA<=strength,
                                    "Weak",
                                    "None"))) %>%
    mutate(core_removed=str_remove(Peptide, paste0(Core, ".*"))) %>%
    mutate(pos_first_core=Pos+nchar(core_removed)) %>%
    mutate(pos_mid_core=Pos+nchar(core_removed)+nchar(Core)/2) %>%
    mutate(DPB1=str_extract(alleles, "DPB1[0-9]*")) %>%
    mutate(hbvsag="full") %>%
    mutate(context=FALSE) %>%
    bind_rows(binding_nc,.)


  binding_nc<-read_tsv(paste0("results/binding_", alleles[i] , "_", k, "aa_no_context_only_S.xls"), skip=2, col_names=c("Pos", "Peptide", "ID", "Target", paste0("X", c(1:8)))) %>%
    rename_all(~c("Pos", "Peptide", "ID", "Target", "Core", "Score", "Rank", "Score_BA", "nM", "Rank_BA", "Ave", "NB")) %>%
    mutate(alleles=alleles[i]) %>%
    separate(col=ID, into=c("prefix", "Entry", "Entry_Name"), sep="\\|") %>%
    dplyr::select(-prefix) %>%
    left_join(., details) %>%
    mutate(Pos=as.numeric(Pos)) %>%
    mutate(Length=as.numeric(Length)) %>%
    mutate(Pos=Pos+400-Length) %>%
    mutate(Binding_EL=ifelse(Rank<=1, 
                             "Strong",
                             ifelse(Rank<=strength,
                                    "Weak",
                                    "None"))) %>%
    mutate(Binding_BA=ifelse(Rank_BA<=1, 
                             "Strong",
                             ifelse(Rank_BA<=strength,
                                    "Weak",
                                    "None"))) %>%
    mutate(core_removed=str_remove(Peptide, paste0(Core, ".*"))) %>%
    mutate(pos_first_core=Pos+nchar(core_removed)) %>%
    mutate(pos_mid_core=Pos+nchar(core_removed)+nchar(Core)/2) %>%
    mutate(DPB1=str_extract(alleles, "DPB1[0-9]*")) %>%
    mutate(hbvsag="only_S") %>%
    mutate(context=FALSE) %>%
    bind_rows(binding_nc,.)
}

#compare the alleles binding affinity counts
binding_nc %>%
  filter(alleles %in% c("HLA-DPA10103-DPB10401",
                        "HLA-DPA10103-DPB12601",
                        "HLA-DPA10201-DPB12601")) %>%
  dplyr::select(c(Peptide,Core,Rank,alleles,pos_mid_core,hbvsag)) %>%
  distinct() %>%
  group_by(alleles,hbvsag) %>%
  filter(Rank<=10) %>%
  mutate(count_rank10=n()) %>%
  ungroup() %>%
  dplyr::select(c(alleles,hbvsag,count_rank10)) %>%
  distinct()


#forest plot from summ_stats
ss_forest<-summ_stats %>%
  filter(gene=="DPB1") %>%
  filter(analysis=="hla") %>%
  filter(Trait=="qq_Anti_HBs") %>%
  filter(Name %in% dpb1_alleles_five) %>%
  mutate(upper=1.96*se+Effect) %>%
  mutate(lower=Effect-1.96*se) %>%
  arrange(Effect) %>%
  mutate(BoldLabel=ifelse(Name == "DPB1*04:01",
                          TRUE, FALSE)) %>%
  mutate(
    Prot = if_else(BoldLabel, glue("<b>{Name}</b>"), glue("<i>{Name}</i>"))
  ) %>%
  mutate(Prot=factor(Prot, levels=Prot)) %>%
  ggplot(aes(y=Prot, x=Effect, xmin=lower, xmax=upper))+
  geom_point() +
  geom_errorbarh(height=0.1)+
  theme_bw()+
  theme(axis.text.y = ggtext::element_markdown())+
  ylab("")+
  xlab(expression(paste(symbol('\254'), " Less antibodies      More antibodies ", symbol('\256'))))


pred_df_full<-binding_nc %>%
  filter(alleles %in% alleles_five) %>%
  filter(context==FALSE) %>%
  filter(hbvsag=="full") %>%
  dplyr::select(c(pos_mid_core, Peptide, Rank, alleles)) %>%
  distinct() %>%
  mutate(alleles=factor(alleles)) %>%
  mutate(Rank=Rank/100) %>%
  mutate(Rank=ifelse(Rank==0, Rank+0.00005, Rank))

pred_mod_full<-betareg(Rank~alleles, data=pred_df_full)

pred_df_S<-binding_nc %>%
  filter(alleles %in% alleles_five) %>%
  filter(context==FALSE) %>%
  filter(hbvsag=="only_S") %>%
  dplyr::select(c(pos_mid_core, Peptide, Rank, alleles)) %>%
  distinct() %>%
  mutate(alleles=factor(alleles)) %>%
  mutate(Rank=Rank/100) %>%
  mutate(Rank=ifelse(Rank==0, Rank+0.00005, Rank))

pred_mod_S<-betareg(Rank~alleles, data=pred_df_S)

pred_res<-as.data.frame(allEffects(pred_mod_full, xlevels=list(x=pred_df_S %>% dplyr::select(alleles) %>% distinct())))$alleles %>%
  mutate(protein="full") %>%
  bind_rows(as.data.frame(allEffects(pred_mod_S, xlevels=list(x=pred_df_S %>% dplyr::select(alleles) %>% distinct())))$alleles %>%
              mutate(protein="only_S")) %>%
  mutate(dimer=str_extract(alleles, "HLA-DPA10[12]0[13]-DPB1[012][2346]0[12]$")) %>%
  mutate(dimer=gsub("HLA-DPA1", "DPA1\\*",dimer)) %>%
  mutate(dimer=gsub("DPA1\\*01", "DPA1\\*01:",dimer)) %>%
  mutate(dimer=gsub("DPA1\\*02", "DPA1\\*02:",dimer)) %>%
  mutate(dimer=gsub("DPB1", "DPB1\\*",dimer)) %>%
  mutate(dimer=gsub("01$", ":01",dimer)) %>%
  mutate(dimer=gsub("02$", ":02",dimer)) %>%
  rename(Binding=fit) %>%
  arrange(desc(Binding))

adw2<-binding_nc %>%
  filter(Entry_Name=="HBSAG_HBVA3") %>%
  filter(hbvsag=="only_S") %>%
  filter(alleles %in% alleles_five) %>%
  dplyr::select(c(pos_mid_core, Peptide, Rank, alleles)) %>%
  distinct() %>%
  mutate(alleles=factor(alleles)) %>%
  mutate(Rank=Rank/100) %>%
  group_by(alleles) %>%
  summarize(Binding=mean(Rank)) %>%
  ungroup() %>%
  mutate(protein="adw2") %>%
  mutate(dimer=str_extract(alleles, "HLA-DPA10[12]0[13]-DPB1[012][2346]0[12]$")) %>%
  mutate(dimer=gsub("HLA-DPA1", "DPA1\\*",dimer)) %>%
  mutate(dimer=gsub("DPA1\\*01", "DPA1\\*01:",dimer)) %>%
  mutate(dimer=gsub("DPA1\\*02", "DPA1\\*02:",dimer)) %>%
  mutate(dimer=gsub("DPB1", "DPB1\\*",dimer)) %>%
  mutate(dimer=gsub("01$", ":01",dimer)) %>%
  mutate(dimer=gsub("02$", ":02",dimer))

beta_forest_distinct<-pred_res %>%
  bind_rows(.,adw2) %>%
  mutate(protein=ifelse(protein=="full", 
                        "Full HBsAg", 
                        ifelse(protein=="only_S",
                               "S antigen",
                               "adw2"))) %>%
  rename(Protein=protein) %>%
  mutate(BoldLabel=ifelse(dimer %in% c("DPA1*02:01-DPB1*04:01","DPA1*01:03-DPB1*04:01"),
                          TRUE, FALSE)) %>%
  mutate(dimer_mod=gsub("-", "-<br>", dimer)) %>%
  mutate(
    Dimer = if_else(BoldLabel, glue("<b>{dimer_mod}</b>"), glue("<i>{dimer_mod}</i>"))
  ) %>%
  mutate(Dimer=factor(Dimer, levels = Dimer[1:(n()/3)])) %>%
  filter(Protein != "Determinant A") %>%
  ggplot(aes(y=Dimer, x=Binding, xmin=lower, xmax=upper, colour=Protein))+
  geom_point() +
  geom_errorbarh(height=0.1)+
  theme_bw()+
  theme(axis.text.y = ggtext::element_markdown())+
  scale_color_manual(values=c("black","#1b9e77", "#d95f02"))+
  labs(color=NULL)+
  ylab("")+
  xlab(expression(paste(symbol('\254'), " More binding      Less binding ", symbol('\256'))))

full_distinct_hbv<-ggarrange(beta_forest_distinct, ss_forest, widths = c(0.6, 0.4), labels="AUTO")

mult<-0.4
ggsave(paste0(pathAfterWetLab, "fig5_hbsag.pdf"), full_distinct_hbv, device=cairo_pdf(), width = 30*mult, height = 10*mult)
ggsave(paste0(pathAfterWetLab, "fig5_hbsag.png"), full_distinct_hbv, width = 30*mult, height = 10*mult)

#spearman correlation by merging DPB1 alleles across their DPA1
dpn<-pred_res %>%
  mutate(dpb1=str_extract(alleles,"DPB1.*"))

dpg<-summ_stats %>%
  filter(gene=="DPB1") %>%
  filter(analysis=="hla") %>%
  filter(Trait=="qq_Anti_HBs") %>%
  filter(Name %in% dpb1_alleles_five) %>%
  mutate(dpb1=str_replace(Name,":","")) %>%
  mutate(dpb1=str_replace(dpb1,"\\*","")) %>%
  rename(se_tmp=se)

dptot<-left_join(dpn,dpg)

cor.test(method="spearman",x=dptot %>% filter(protein=="only_S") %>% pull(Binding), y=dptot %>% filter(protein=="only_S") %>% pull(Effect))
cor.test(method="spearman",x=dptot %>% filter(protein=="full") %>% pull(Binding), y=dptot %>% filter(protein=="full") %>% pull(Effect))

#now for adw2 only
dpadw2<-adw2 %>%
  mutate(dpb1=str_extract(alleles,"DPB1.*"))
dptotadw2<-left_join(dpadw2,dpg)
cor.test(method="spearman",x=dptotadw2 %>% pull(Binding), y=dptotadw2 %>% pull(Effect))


######## now do a plot of the whole protein and "binding density" #######
#combined weak and strong across all peptides possible counted only once, but put on a density map of HBVsAg
wb_dens<-binding_nc %>%
  filter(alleles %in% alleles_five) %>%
  filter(hbvsag=="full") %>%
  filter(context=="FALSE") %>%
  filter(Rank<10 & Rank >= 2) %>%
  dplyr::select(c(pos_mid_core,alleles,Peptide)) %>%
  distinct() %>%
  group_by(pos_mid_core,alleles) %>%
  mutate(N=n()) %>%
  ungroup() %>%
  dplyr::select(c(pos_mid_core,alleles,N)) %>%
  rename(Position=pos_mid_core, Dimer=alleles) %>%
  distinct() %>%
  mutate(binder_type="Weak")

sb_dens<-binding_nc %>%
  filter(alleles %in% alleles_five) %>%
  filter(hbvsag=="full") %>%
  filter(context=="FALSE") %>%
  filter(Rank<2) %>%
  dplyr::select(c(pos_mid_core,alleles,Peptide)) %>%
  distinct() %>%
  group_by(pos_mid_core,alleles) %>%
  mutate(N=n()) %>%
  ungroup() %>%
  dplyr::select(c(pos_mid_core,alleles,N)) %>%
  rename(Position=pos_mid_core, Dimer=alleles) %>%
  distinct() %>%
  mutate(binder_type="Strong")

swb_dens<-bind_rows(wb_dens,sb_dens)

swb_dens_plot<-swb_dens %>%
  rename(`Peptide Binding\nStrength`=binder_type) %>%
  mutate(Dimer=factor(Dimer,levels=c("HLA-DPA10201-DPB10201", "HLA-DPA10103-DPB10201", 
                                     "HLA-DPA10201-DPB10401", "HLA-DPA10103-DPB10401",
                                     "HLA-DPA10103-DPB10402",
                                     "HLA-DPA10201-DPB11301", "HLA-DPA10103-DPB11301",
                                     "HLA-DPA10201-DPB12601", "HLA-DPA10103-DPB12601"))) %>%
  ggplot(aes(x=Position,y=N,fill=`Peptide Binding\nStrength`))+
  geom_bar(stat="identity") +
  xlab("Position of middle of binding core") +
  geom_segment(aes(x=2,y=-1,xend=119,yend=-1), size=2, colour="#e41a1c") +
  geom_segment(aes(x=120,y=-1,xend=174,yend=-1), size=2, colour="#377eb8") +
  geom_segment(aes(x=124+174,y=-1,xend=147+174,yend=-1), size=2, colour="#4daf4a")+
  facet_wrap(~Dimer)+
  theme_bw()
