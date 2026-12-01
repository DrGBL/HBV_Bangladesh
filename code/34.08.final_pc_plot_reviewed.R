# The UKB sscore file is not provided here. It can be reproduced by projecting the UK Biobank South Asian participants' genotypes onto the 1000G principal components, as done for the cohorts in 34.05-34.07 (requires UK Biobank access).
library(tidyverse)
library(vroom)
library(ggpubr)

# Set the paths below to the corresponding locations on your system
pathOut<-"/path/to/bangladesh/projections_figure_data/"
pathAnc<-"/path/to/1000G_GRCh37/20130606_g1k.ped"
pathFig<-"/path/to/bangladesh/paper_stuff/"

crypto<-vroom(paste0(pathOut, "CRYPTO.Butler-Laporte.20230425.sscore")) %>%
  mutate(Cohort="CBC")

bangladesh<-vroom(paste0(pathOut, "PROVIDE.Butler-Laporte.20230425.sscore")) %>%
  mutate(Cohort="PROVIDE") %>%
  bind_rows(.,crypto)

ancestry<-read.delim(pathAnc) %>%
  rename(IID=Individual.ID)
ancestry$Ancestry <- rep(NA_character_, nrow(ancestry))
ancestry$Ancestry[which(ancestry$Population %in% c("ACB","ASW","ESN","GWD","LWK","MSL","YRI"))]<-"AFR"
ancestry$Ancestry[which(ancestry$Population %in% c("CLM","MXL","PEL","PUR"))]<-"AMR"
ancestry$Ancestry[which(ancestry$Population %in% c("CDX","CHB","CHS","JPT","KHV"))]<-"EAS"
ancestry$Ancestry[which(ancestry$Population %in% c("CEU","FIN","GBR","IBS","TSI"))]<-"EUR"
ancestry$Ancestry[which(ancestry$Population %in% c("BEB","GIH","ITU","PJL","STU"))]<-"SAS"
TG<-vroom(paste0(pathOut, "1000G.Butler-Laporte.20230425.sscore")) %>%
  left_join(.,ancestry) %>%
  mutate(Ancestry=factor(Ancestry, levels=c("AFR", "AMR", "EAS", "EUR", "SAS"))) %>%
  arrange(Ancestry) %>%
  mutate(order_plot=1:nrow(.))

UKB<-vroom(paste0(pathOut, "UKB.Butler-Laporte.20230425.sscore")) %>%
  mutate(Cohort="UKB SAS")


pc_tg<-TG %>%
  rename(`1000G Ancestry`=Ancestry) %>%
  mutate(PC1=PC1_SUM/ALLELE_CT) %>%
  mutate(PC2=PC2_SUM/ALLELE_CT) %>%
  ggplot(aes(x=PC1, y=PC2,order=order_plot))+
  geom_point(aes(colour=`1000G Ancestry`), size=0.75)+
  theme_bw()+
  xlim(c(-0.125,0.075))+
  ylim(c(-0.08,0.1))+
  scale_color_manual(values=c("#1f78b4","#33a02c","#e31a1c","#ff7f00","#6a3d9a"))+
  theme(legend.position = c(0.35,0.75))

pc_bangladesh<-bangladesh %>%
  mutate(PC1=PC1_SUM/ALLELE_CT) %>%
  mutate(PC2=PC2_SUM/ALLELE_CT) %>%
  ggplot(aes(x=PC1, y=PC2))+
  geom_point(aes(colour=Cohort), size=0.75)+
  xlim(c(-0.125,0.075))+
  ylim(c(-0.08,0.1))+
  theme_bw()+
  scale_color_manual(values=c("#33a02c","#e31a1c"))+
  theme(legend.position = c(0.35,0.75))

pc_ukb<-UKB %>%
  mutate(PC1=PC1_SUM/ALLELE_CT) %>%
  mutate(PC2=PC2_SUM/ALLELE_CT) %>%
  ggplot(aes(x=PC1, y=PC2))+
  geom_point(aes(colour=Cohort), size=0.75)+
  xlim(c(-0.125,0.075))+
  ylim(c(-0.08,0.1))+
  theme_bw()+
  scale_color_manual(values=c("#1f78b4"))+
  theme(legend.position = c(0.35,0.75))

pc_plots<-ggarrange(pc_tg,pc_bangladesh,pc_ukb, nrow=1, ncol=3)

alpha<-1.25
ggsave(paste0(pathFig, "fig2_pca.pdf"), width = alpha*11, height=alpha*11/3)
