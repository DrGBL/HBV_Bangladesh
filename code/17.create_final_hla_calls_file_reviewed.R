library(tidyverse)
library(vroom)

# Set the paths below to the corresponding locations on your system
pathFinal<-"/path/to/bangladesh/final_hla_calls/"
r2_threshold<-"30"
pathImpUKB<-paste0("/path/to/bangladesh/hydra_ukb_imputation/imputation_two_fields_MIS_qced_r95_r2_",r2_threshold ,"_hla.raw")
pathGeno<-"/path/to/bangladesh/hla_qc_files/lab_bv_hla_f10.txt"
pathKeyProvide<-"/path/to/bangladesh/hla_qc_files/provide_key.tsv"
pathG<-"/path/to/bangladesh/ggroups_mod.tsv.gz"


hla_alleles<-as.list(c(floor((29941260+29945884)/2),
                       floor((31353872+31367067)/2),
                       floor((31268749+31272130)/2),
                       floor((30489509+30494194)/2),
                       floor((29722775+29738528)/2),
                       floor((29826967+29831125)/2),
                       floor((29887752+29890482)/2),
                       floor((30006606+30009539)/2),
                       floor((29926459+29929232)/2),
                       floor((30259625+30261703)/2),
                       floor((29792234+29793136)/2),
                       floor((29941260+31367067)/2),
                       floor((32948613+32969094)/2),
                       floor((32934629+32941028)/2),
                       floor((33004182+33009591)/2),
                       floor((32812763+32820466)/2),
                       floor((33064569+33080775)/2),
                       floor((33091753+33097295)/2),
                       floor((33075990+33089696)/2),
                       floor((32628179+32647062)/2),
                       floor((32659467+32668383)/2),
                       floor((32439878+32445046)/2),
                       floor((32577902+32589848)/2),
                       floor((32488465+32502952)/2),
                       floor((32449765+32462852)/2),
                       floor((32542598+32557561)/2),
                       floor((32517353+32530287)/2),
                       floor((32552713+32560022)/2),
                       floor((32627102+32646281)/2),
                       floor((32589215+32591752)/2),
                       floor((32459821+32473500)/2)))

names(hla_alleles)<-c("A", "B", "C", "E", "F", "G", "H", "J", "K", "L", "V", "Y",
                      "DMA", "DMB", "DOA", "DOB", "DPA1", "DPA2", "DPB1", "DQA1", 
                      "DQB1", "DRA", "DRB1", "DRB2", "DRB3", "DRB4", "DRB5", "DRB6",
                      "DRB7", "DRB8", "DRB9")  


#check if doubles function
assign_hap<-function(raw_imp){
  raw_imp<-raw_imp %>%
    mutate(across(-c("FID", "IID"), as.numeric))
  raw_imp_freq<-data.frame(alleles=colnames(raw_imp)[-c(1:2)],
                           af=colSums(raw_imp[,-c(1,2)])/nrow(raw_imp)) %>%
    arrange(desc(af))

  genes<-unique(str_extract(colnames(raw_imp)[which(startsWith(colnames(raw_imp), "HLA_"))], "HLA_[0-9A-Z]*"))

  dat_HLA<-as.data.frame(matrix(data=NA, nrow=nrow(raw_imp), ncol=2+2*length(genes)))
  colnames(dat_HLA)<-c("FID", "IID", paste0(rep(genes, each=2), c("_1", "_2")))

  dat_HLA$FID<-raw_imp$FID
  dat_HLA$IID<-raw_imp$IID

  list_too_many_alleles<-c()
  for(gene in genes){
    for(i in 1:nrow(raw_imp)){
      alleles<-raw_imp_freq %>%
        filter(alleles %in% colnames(raw_imp)[which(startsWith(colnames(raw_imp), paste0(gene, "*")))]) %>%
        pull(alleles)


      for(a in alleles){
        if(raw_imp[i, a]==2){
          if(is.na(dat_HLA[i,paste0(gene, "_1")]) & is.na(dat_HLA[i,paste0(gene, "_2")])){
            dat_HLA[i,paste0(gene, "_1")]<-str_extract(a, "[A-Z0-9]*\\*[0-9]*:[0-9]*")
            dat_HLA[i,paste0(gene, "_2")]<-str_extract(a, "[A-Z0-9]*\\*[0-9]*:[0-9]*")
          } else if (is.na(dat_HLA[i,paste0(gene, "_2")])){
            dat_HLA[i,paste0(gene, "_2")]<-str_extract(a, "[A-Z0-9]*\\*[0-9]*:[0-9]*")
          } else {
            list_too_many_alleles<-c(list_too_many_alleles, paste0(raw_imp$FID[i], "___", a, "___twice"))
          }
        }
        if(raw_imp[i, a]==1){
          if(is.na(dat_HLA[i,paste0(gene, "_1")])){
            dat_HLA[i,paste0(gene, "_1")]<-str_extract(a, "[A-Z0-9]*\\*[0-9]*:[0-9]*")
          } else if (is.na(dat_HLA[i,paste0(gene, "_2")])){
            dat_HLA[i,paste0(gene, "_2")]<-str_extract(a, "[A-Z0-9]*\\*[0-9]*:[0-9]*")
          } else {
            list_too_many_alleles<-c(list_too_many_alleles, paste0(raw_imp$FID[i], "___", a, "___once"))
          }
        }
      }
    }
  }
  colnames(dat_HLA)<-gsub("HLA_", "", colnames(dat_HLA))
  return(list(dat_HLA,list_too_many_alleles))
}


###### munge ukb imputation ######
imp_ukb<-vroom(pathImpUKB, col_types = cols(.default = "c")) %>%
  dplyr::select(-c(PAT, SEX, PHENOTYPE, MAT))
imp_ukb_col<-c("FID", "IID",substr(colnames(imp_ukb)[-c(1,2)], 1, nchar(colnames(imp_ukb)[-c(1,2)])-2))
colnames(imp_ukb)<-imp_ukb_col

two_field_ukb<-data.frame(original=colnames(imp_ukb)[-c(1,2)]) %>%
  mutate(order=c(1:nrow(.))+1) %>%
  mutate(two_field=str_extract(original, "HLA_[A-Z0-9]*\\*[0-9]*:[0-9]*")) %>%
  mutate(one_field=str_extract(original, "HLA_[A-Z0-9]*\\*[0-9]*")) %>%
  mutate(same_original_one= original==one_field) %>%
  group_by(one_field) %>%
  mutate(unique_one_field= n()==1) %>%
  ungroup() %>%
  mutate(keep=ifelse(unique_one_field==TRUE,
                     TRUE,
                     ifelse(is.na(two_field),
                            FALSE,
                            TRUE))) %>%
  ungroup() %>%
  filter(keep) %>%
  pull(original)

imp_ukb<-imp_ukb[,c("FID", "IID", two_field_ukb)] %>%
  dplyr::select_if(! names(.) %in% c("HLA_DRB3*99:99", "HLA_DRB4*99:99", "HLA_DRB5*99:99"))

#check if doubles
hap_ukb<-assign_hap(imp_ukb)
hap_ukb_calls<-hap_ukb[[1]]
hap_ukb_doubles<-data.frame(res=hap_ukb[[2]]) %>%
  separate(col="res", into=c("id", "allele", "n"), sep="___") %>%
  mutate(gene=str_extract(allele, "HLA_[A-Z0-9]*")) %>%
  mutate(allele=gsub("HLA_", "", allele)) %>%
  mutate(gene=gsub("HLA_", "", gene))

###### munge directly genotyped #######
key<-vroom(pathKeyProvide)
hap_gen_calls<-vroom(pathGeno, col_types = cols(.default = "c"),
                     col_select = -c(specnum, spectype,specseq,vstnum,vstwk,vstdetail, batch, version)) %>%
  mutate(sid=paste0("BVC",sid)) %>%
  rename(ID=sid) %>%
  mutate(across(everything(),gsub,pattern="\"",replacement="")) %>%
  mutate(across(everything(),gsub,pattern="ABSENT",replacement=NA)) %>%
  mutate(across(everything(),gsub,pattern="[0-9]*:NEW",replacement=NA)) %>%
  mutate(across(everything(),gsub,pattern="[0-9]*:new",replacement=NA)) %>%
  mutate(drb3_1=ifelse(startsWith(drb345_1,"3"),paste0(drb345_1), NA)) %>%
  mutate(drb3_2=ifelse(startsWith(drb345_2,"3"),paste0(drb345_2), NA)) %>%
  mutate(drb4_1=ifelse(startsWith(drb345_1,"4"),paste0(drb345_1), NA)) %>%
  mutate(drb4_2=ifelse(startsWith(drb345_2,"4"),paste0(drb345_2), NA)) %>%
  mutate(drb5_1=ifelse(startsWith(drb345_1,"5"),paste0(drb345_1), NA)) %>%
  mutate(drb5_2=ifelse(startsWith(drb345_2,"5"),paste0(drb345_2), NA)) %>%
  dplyr::select(-c(drb345_1, drb345_2)) %>%
  mutate(across(.cols=-c(ID), str_extract, string=, pattern="[0-9]*:[0-9]*")) %>%
  mutate(across(everything(), gsub, pattern=":$", replacement=""))

#now arrange the hap_gen_calls file to additive 0-1-2 model
a_alleles_gen<-unique(c(hap_gen_calls$a_1, hap_gen_calls$a_2))
a_alleles_gen<-paste0("HLA_A*",a_alleles_gen[which(!is.na(a_alleles_gen))])

b_alleles_gen<-unique(c(hap_gen_calls$b_1, hap_gen_calls$b_2))
b_alleles_gen<-paste0("HLA_B*",b_alleles_gen[which(!is.na(b_alleles_gen))])

drb1_alleles_gen<-unique(c(hap_gen_calls$drb1_1, hap_gen_calls$drb1_2))
drb1_alleles_gen<-paste0("HLA_DRB1*",drb1_alleles_gen[which(!is.na(drb1_alleles_gen))])

drb3_alleles_gen<-unique(c(hap_gen_calls$drb3_1, hap_gen_calls$drb3_2))
drb3_alleles_gen<-paste0("HLA_DRB3*",drb3_alleles_gen[which(!is.na(drb3_alleles_gen))])

drb4_alleles_gen<-unique(c(hap_gen_calls$drb4_1, hap_gen_calls$drb4_2))
drb4_alleles_gen<-paste0("HLA_DRB4*",drb4_alleles_gen[which(!is.na(drb4_alleles_gen))])

drb5_alleles_gen<-unique(c(hap_gen_calls$drb5_1, hap_gen_calls$drb5_2))
drb5_alleles_gen<-paste0("HLA_DRB5*",drb5_alleles_gen[which(!is.na(drb5_alleles_gen))])

dqa1_alleles_gen<-unique(c(hap_gen_calls$dqa1_1, hap_gen_calls$dqa1_2))
dqa1_alleles_gen<-paste0("HLA_DQA1*",dqa1_alleles_gen[which(!is.na(dqa1_alleles_gen))])

dqb1_alleles_gen<-unique(c(hap_gen_calls$dqb1_1, hap_gen_calls$dqb1_2))
dqb1_alleles_gen<-paste0("HLA_DQB1*",dqb1_alleles_gen[which(!is.na(dqb1_alleles_gen))])

cols_gen<-c(a_alleles_gen, b_alleles_gen, drb1_alleles_gen, drb3_alleles_gen, drb4_alleles_gen, drb5_alleles_gen, dqa1_alleles_gen, dqb1_alleles_gen)

gen<-as.data.frame(matrix(0,nrow=nrow(hap_gen_calls), ncol=1+length(cols_gen)))
colnames(gen)<-c("ID", cols_gen)
gen$ID<-hap_gen_calls$ID

for(i in 1:length(gen$ID)){
  j<-which(hap_gen_calls$ID==gen$ID[i])

  #A
  if(!is.na(hap_gen_calls$a_1[i])){
    gen[i,paste0("HLA_A*",hap_gen_calls$a_1[i])]<-1
  }

  if(!is.na(hap_gen_calls$a_2[i])){
    if(gen[i,paste0("HLA_A*",hap_gen_calls$a_2[i])]==0){
      gen[i,paste0("HLA_A*",hap_gen_calls$a_2[i])]<-1
    } else {
      gen[i,paste0("HLA_A*",hap_gen_calls$a_2[i])]<-2
    }
  }

  #B
  if(!is.na(hap_gen_calls$b_1[i])){
    gen[i,paste0("HLA_B*",hap_gen_calls$b_1[i])]<-1
  }

  if(!is.na(hap_gen_calls$b_2[i])){
    if(gen[i,paste0("HLA_B*",hap_gen_calls$b_2[i])]==0){
      gen[i,paste0("HLA_B*",hap_gen_calls$b_2[i])]<-1
    } else {
      gen[i,paste0("HLA_B*",hap_gen_calls$b_2[i])]<-2
    }
  }

  #DRB1
  if(!is.na(hap_gen_calls$drb1_1[i])){
    gen[i,paste0("HLA_DRB1*",hap_gen_calls$drb1_1[i])]<-1
  }

  if(!is.na(hap_gen_calls$drb1_2[i])){
    if(gen[i,paste0("HLA_DRB1*",hap_gen_calls$drb1_2[i])]==0){
      gen[i,paste0("HLA_DRB1*",hap_gen_calls$drb1_2[i])]<-1
    } else {
      gen[i,paste0("HLA_DRB1*",hap_gen_calls$drb1_2[i])]<-2
    }
  }

  #DRB3
  if(!is.na(hap_gen_calls$drb3_1[i])){
    gen[i,paste0("HLA_DRB3*",hap_gen_calls$drb3_1[i])]<-1
  }

  if(!is.na(hap_gen_calls$drb3_2[i])){
    if(gen[i,paste0("HLA_DRB3*",hap_gen_calls$drb3_2[i])]==0){
      gen[i,paste0("HLA_DRB3*",hap_gen_calls$drb3_2[i])]<-1
    } else {
      gen[i,paste0("HLA_DRB3*",hap_gen_calls$drb3_2[i])]<-2
    }
  }

  #DRB4
  if(!is.na(hap_gen_calls$drb4_1[i])){
    gen[i,paste0("HLA_DRB4*",hap_gen_calls$drb4_1[i])]<-1
  }

  if(!is.na(hap_gen_calls$drb4_2[i])){
    if(gen[i,paste0("HLA_DRB4*",hap_gen_calls$drb4_2[i])]==0){
      gen[i,paste0("HLA_DRB4*",hap_gen_calls$drb4_2[i])]<-1
    } else {
      gen[i,paste0("HLA_DRB4*",hap_gen_calls$drb4_2[i])]<-2
    }
  }

  #DRB5
  if(!is.na(hap_gen_calls$drb5_1[i])){
    gen[i,paste0("HLA_DRB5*",hap_gen_calls$drb5_1[i])]<-1
  }

  if(!is.na(hap_gen_calls$drb5_2[i])){
    if(gen[i,paste0("HLA_DRB5*",hap_gen_calls$drb5_2[i])]==0){
      gen[i,paste0("HLA_DRB5*",hap_gen_calls$drb5_2[i])]<-1
    } else {
      gen[i,paste0("HLA_DRB5*",hap_gen_calls$drb5_2[i])]<-2
    }
  }

  #DQA1
  if(!is.na(hap_gen_calls$dqa1_1[i])){
    gen[i,paste0("HLA_DQA1*",hap_gen_calls$dqa1_1[i])]<-1
  }

  if(!is.na(hap_gen_calls$dqa1_2[i])){
    if(gen[i,paste0("HLA_DQA1*",hap_gen_calls$dqa1_2[i])]==0){
      gen[i,paste0("HLA_DQA1*",hap_gen_calls$dqa1_2[i])]<-1
    } else {
      gen[i,paste0("HLA_DQA1*",hap_gen_calls$dqa1_2[i])]<-2
    }
  }

  #DQB1
  if(!is.na(hap_gen_calls$dqb1_1[i])){
    gen[i,paste0("HLA_DQB1*",hap_gen_calls$dqb1_1[i])]<-1
  }

  if(!is.na(hap_gen_calls$dqb1_2[i])){
    if(gen[i,paste0("HLA_DQB1*",hap_gen_calls$dqb1_2[i])]==0){
      gen[i,paste0("HLA_DQB1*",hap_gen_calls$dqb1_2[i])]<-1
    } else {
      gen[i,paste0("HLA_DQB1*",hap_gen_calls$dqb1_2[i])]<-2
    }
  }
}

gen<-merge(key, gen) %>%
  dplyr::select(-ID)

#new colnames for hap_gen_calls
hap_gen_calls<-merge(key, hap_gen_calls) %>%
  dplyr::select(-ID)

colnames(hap_gen_calls)[-c(1,2)]<-toupper(colnames(hap_gen_calls)[-c(1,2)])
genes<-unique(str_extract(colnames(hap_gen_calls)[-c(1,2)], "^[A-Z0-9]*"))
for(g in genes){
  hap_gen_calls[,paste0(g, "_1")]<-paste0(g, "*", hap_gen_calls[,paste0(g, "_1")])
  hap_gen_calls[,paste0(g, "_2")]<-paste0(g, "*", hap_gen_calls[,paste0(g, "_2")])
}

hap_gen_calls<-hap_gen_calls %>%
  mutate(across(-c("FID", "IID"), ~ifelse(str_detect(.x,"NA"), NA, .x)))

#QC the many doubles out
for(i in 1:nrow(hap_ukb_doubles)){
  hap_ukb_calls[which(hap_ukb_calls$FID==hap_ukb_doubles$id[i]),paste0(hap_ukb_doubles$gene[i], "_1")]<-NA
  hap_ukb_calls[which(hap_ukb_calls$FID==hap_ukb_doubles$id[i]),paste0(hap_ukb_doubles$gene[i], "_2")]<-NA
}


#check accuracy
genes<-unique(str_extract(colnames(hap_gen_calls)[-c(1,2)], "^[A-Z0-9]*"))

acc_df<-data.frame(Genes=genes,
                   UKB=NA)

compare_haplotypes<-function(a,b){
  a[which(is.na(a))]<-"none"
  b[which(is.na(b))]<-"none"

  if(a[1]==b[1] & a[2]==b[2]){
    return(2)
  }
  if(a[1]==b[2] & a[2]==b[1]){
    return(2)
  }
  if(a[1]==b[1] | a[2]==b[1] | a[1]==b[2] | a[2]==b[2]){
    return(1)
  }
  return(0)

}

id_disc<-c()
for(g in genes){
  acc_ukb<-0
  disc_vec<-c()
  for(i in 1:nrow(hap_gen_calls)){
    if(paste0(g, "_1") %in% colnames(hap_ukb_calls)){
      id<-hap_gen_calls$FID[i]
      pos_ukb<-which(hap_ukb_calls$FID==id)

      res_compare_haplotypes<-compare_haplotypes(a=c(hap_gen_calls[i, paste0(g, "_1")], hap_gen_calls[i, paste0(g, "_2")]),
                                                 b=c(hap_ukb_calls[pos_ukb, paste0(g, "_1")], hap_ukb_calls[pos_ukb, paste0(g, "_2")]))

      acc_ukb<-acc_ukb+res_compare_haplotypes

      if(res_compare_haplotypes!=2){
        disc_vec<-c(disc_vec,id)
      }
    }

  }
  acc_df[which(acc_df$Genes==g),"UKB"]<-acc_ukb
  id_disc[[g]]<-disc_vec
}

#obtain data frames with comparators
df_disc<-c()
for(g in genes){
  if(paste0(g, "_1") %in% colnames(hap_ukb_calls)){
    df_disc[[g]]<-hap_ukb_calls %>%
      dplyr::select(c(FID,IID,paste0(g, "_1"), paste0(g, "_2"))) %>%
      filter(FID %in% id_disc[[g]]) %>%
      rename(!!sym(paste0(g,"_1_ukb")):=paste0(g, "_1")) %>%
      rename(!!sym(paste0(g,"_2_ukb")):=paste0(g, "_2")) %>%
      left_join(.,hap_gen_calls%>%
                  dplyr::select(c(FID,IID,paste0(g, "_1"), paste0(g, "_2"))) %>%
                  filter(FID %in% id_disc[[g]]) %>%
                  rename(!!sym(paste0(g,"_1_gen")):=paste0(g, "_1")) %>%
                  rename(!!sym(paste0(g,"_2_gen")):=paste0(g, "_2")))
  }

}


#now compare the discordants at g-groups

gg<-read_tsv(pathG) %>%
  rename(g1=ggroup, Alleles=alleles)

df_gg<-df_disc
for(g in genes){
  if(g %in% names(df_gg)){
    for(n in 1:nrow(df_gg[[g]])){
      a1_ukb<-df_gg[[g]][n,3]
      a2_ukb<-df_gg[[g]][n,4]
      a1_gen<-df_gg[[g]][n,5]
      a2_gen<-df_gg[[g]][n,6]

      if(!is.na(a1_ukb)){
        df_gg[[g]][n,3]<-gg$g1[which(gg$Alleles==a1_ukb)]
      }
      if(!is.na(a2_ukb)){
        df_gg[[g]][n,4]<-gg$g1[which(gg$Alleles==a2_ukb)]
      }
      if(!is.na(a1_gen)){
        df_gg[[g]][n,5]<-gg$g1[which(gg$Alleles==a1_gen)]
      }
      if(!is.na(a2_gen)){
        df_gg[[g]][n,6]<-gg$g1[which(gg$Alleles==a2_gen)]
      }
    }
  }
}

#check concordance at the g-group levels among the discordant ones at 2-field
acc_gg<-data.frame(Genes=genes,
                   UKB=NA)
for(g in genes){
  acc_ukb<-0
  if(g %in% names(df_gg)){
    for(i in 1:nrow(df_gg[[g]])){
      res_compare_haplotypes<-compare_haplotypes(a=c(df_gg[[g]][i,3], df_gg[[g]][i,4]),
                                                 b=c(df_gg[[g]][i,5], df_gg[[g]][i,6]))
      acc_ukb<-acc_ukb+res_compare_haplotypes
    }
    acc_gg[which(acc_gg$Genes==g),"UKB"]<-acc_ukb
  }
}

#and finally recheck concordance at 2-field without the individuals checked at the g-group level (so that you don't double count some alleles), then add them up for final concordance
acc_df_gg<-data.frame(Genes=genes,
                      UKB=NA)
for(g in genes){
  acc_ukb<-0
  if(g %in% names(df_gg)){
    for(i in 1:nrow(hap_gen_calls)){
      id<-hap_gen_calls$FID[i]
      if(!(id %in% df_gg[[g]]$FID)){
        pos_ukb<-which(hap_ukb_calls$FID==id)

        res_compare_haplotypes<-compare_haplotypes(a=c(hap_gen_calls[i, paste0(g, "_1")], hap_gen_calls[i, paste0(g, "_2")]),
                                                   b=c(hap_ukb_calls[pos_ukb, paste0(g, "_1")], hap_ukb_calls[pos_ukb, paste0(g, "_2")]))

        acc_ukb<-acc_ukb+res_compare_haplotypes
      }
    }
    acc_df_gg[which(acc_df_gg$Genes==g),"UKB"]<-acc_ukb
  }
}

#in the end add cells of acc_df_gg and acc_gg

####### in the end we'll use UKB imputed files ########
#### remove under-imputed genes (except for DRB3,4,5), #### NOT DONE: and do DRB4 at 1 allele only
genes<-str_extract(colnames(hap_ukb_calls)[-c(1,2)], "[A-Z0-9]*") %>% unique() %>% sort()
genes_to_remove<-c()
for(g in genes){
  if(!(g %in% c("DRB3", "DRB4", "DRB5"))){
    mis1<-length(which(is.na(hap_ukb_calls[,paste0(g, "_1")])))
    mis2<-length(which(is.na(hap_ukb_calls[,paste0(g, "_2")])))
    if(mis1+mis2>0.7*2*nrow(hap_ukb_calls)){
      genes_to_remove<-c(genes_to_remove,g)
    }
  }
}

final_imp_qc<-hap_ukb_calls %>%
  dplyr::select(-paste0(rep(genes_to_remove, each=2), c("_1", "_2")))

vroom_write(final_imp_qc, paste0(pathFinal, "final_imputation_table_r2_",r2_threshold , ".tsv.gz"))

##### build the pre-vcf #####
# first obtain all alleles
all_alleles<-stack(final_imp_qc[,-c(1,2)]) %>%
  filter(!is.na(values)) %>%
  dplyr::select(values) %>%
  filter(values!="0") %>%
  distinct() %>%
  arrange(values)

# now build the prefix of the vcf
hla_vcf_tmp<-data.frame(CHROM=rep(6, nrow(all_alleles)),
                        POS=NA,
                        ID=all_alleles$values,
                        REF=rep("C", nrow(all_alleles)),
                        ALT=rep("A", nrow(all_alleles)),
                        QUAL=rep(".", nrow(all_alleles)),
                        FILTER=rep(".", nrow(all_alleles)),
                        INFO=rep(".", nrow(all_alleles)),
                        FORMAT=rep("GT", nrow(all_alleles)))
colnames(hla_vcf_tmp)[1]<-"#CHROM"

gt<-matrix("0/0", nrow=nrow(all_alleles), ncol=nrow(final_imp_qc))
colnames(gt)<-final_imp_qc$FID
rownames(gt)<-all_alleles$values


for(s in 1:nrow(final_imp_qc)){
  for(a in 3:ncol(final_imp_qc)){
    if(!is.na(final_imp_qc[s,a])){
      if(gt[final_imp_qc[s,a],s]=="0/0"){
        gt[final_imp_qc[s,a],s]<-"0/1"
      } else {
        gt[final_imp_qc[s,a],s]<-"1/1"
      }
    } 
  }
}

hla_vcf <- cbind(hla_vcf_tmp, gt) %>%
    mutate(tmp_hla=ID) %>%
    separate(tmp_hla, into=c("tmp_gene", "tmp_allele"), sep="[*]") %>%
    mutate(POS=hla_alleles[tmp_gene]) %>%
    mutate(POS=as.numeric(POS)) %>%
    dplyr::arrange(POS) %>%
    group_by(tmp_gene) %>%
    mutate(POS=POS+c(1:n())) %>%
    ungroup() %>%
    dplyr::select(-c(tmp_gene,tmp_allele)) %>%
  dplyr::arrange(POS)

vroom_write(hla_vcf, paste0(pathFinal, "hla_imputed_r2_", r2_threshold, "_pre_vcf.tsv.gz"))
