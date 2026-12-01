# Set the paths below to the corresponding locations on your system
pathBinding<-"/path/to/binding_pred/"
pathPaper<-"/path/to/paper/"
pathAfterWetLab<-"/path/to/paper/after_wet_lab/"

setwd(pathBinding)

library(tidyverse)
library(readxl)


alleles_five<-c("HLA-DPA10103-DPB10201", "HLA-DPA10103-DPB10401", "HLA-DPA10103-DPB10402",
                "HLA-DPA10103-DPB11301", "HLA-DPA10103-DPB12601", "HLA-DPA10201-DPB10201",
                "HLA-DPA10201-DPB10401", "HLA-DPA10201-DPB11301",
                "HLA-DPA10201-DPB12601")

k<-15
strength<-5
binding_nc<-c()

details<-read_excel("uniprot-compressed_true_download_true_fields_accession_2Creviewed_2C-2022.11.11-14.07.40.57.xlsx") %>%
  dplyr::select(c(Entry, `Entry Name`, Length)) %>%
  rename(Entry_Name=`Entry Name`)

for(i in 1:length(alleles_five)){
  binding_nc<-read_tsv(paste0("results/binding_", alleles_five[i] , "_", k, "aa_no_context_full_protein.xls"), skip=2, col_names=c("Pos", "Peptide", "ID", "Target", paste0("X", c(1:8)))) %>%
    rename_all(~c("Pos", "Peptide", "ID", "Target", "Core", "Score", "Rank", "Score_BA", "nM", "Rank_BA", "Ave", "NB")) %>%
    mutate(alleles=alleles_five[i]) %>%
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
    mutate(pos_mid_pep=Pos+7.5) %>%
    bind_rows(binding_nc,.)
}

plot_df<-binding_nc %>%
  dplyr::select(c(Peptide, alleles, pos_mid_core, pos_mid_pep, Rank)) %>%
  distinct() %>% 
  group_by(alleles, pos_mid_pep) %>%
  mutate(min_rank=min(Rank)) %>%
  ungroup() %>%
  dplyr::select(c(alleles, pos_mid_pep, min_rank)) %>%
  distinct()

#plot predicted binding by position

plot_df %>%
  ggplot(aes(x=pos_mid_pep, y=min_rank)) +
  geom_line() +
  ylim(c(0,100)) +
  geom_segment(aes(x=2,y=0,xend=119,yend=0), linewidth=2, colour="#e41a1c") +
  geom_segment(aes(x=120,y=0,xend=174,yend=0), linewidth=2, colour="#377eb8") +
  geom_segment(aes(x=124+174,y=0,xend=147+174,yend=0), linewidth=2, colour="#4daf4a")+
  facet_wrap(~alleles)

#plot difference between best and worst binder
worse_df<-plot_df %>%
  filter(alleles=="HLA-DPA10103-DPB12601") %>%
  rename(worse_allele=alleles) %>%
  rename(min_rank_worse=min_rank)

best_df<-plot_df %>%
  filter(alleles=="HLA-DPA10103-DPB10401") %>%
  rename(best_allele=alleles) %>%
  rename(min_rank_best=min_rank)

diff_df<-full_join(worse_df,best_df) %>%
  filter(!(is.na(worse_allele) & is.na(best_allele))) %>%
  arrange(pos_mid_pep)


diff_df<-diff_df %>%
  mutate(difference=min_rank_worse-min_rank_best) %>%
  mutate(colour=ifelse(difference<=0,min_rank_worse,min_rank_best)) %>%
  mutate(`Binding Strength`=ifelse(colour<=5,"High", "Low")) %>%
  mutate(`Binding\nStrength`=factor(ifelse(colour<=5,
                                        "Top 5%", 
                                        ifelse(colour<=10,
                                               "Top 10%",
                                               "Other")),
                                        levels=c("Other", "Top 10%", "Top 5%")))


alpha<-8
segments_y_pos<--88
offset_y<-2.75
graph<-diff_df %>%
  mutate(pos_mid_pep=pos_mid_pep-0.5) %>%
  ggplot(aes(x=pos_mid_pep, y=difference, fill=`Binding\nStrength`)) +
  geom_col(colour="black", linewidth=0.25) +
  xlim(c(0,400))+
  geom_segment(aes(x=1,y=segments_y_pos,xend=119,yend=segments_y_pos), linewidth=alpha, colour="#ff7f00") +
  geom_segment(aes(x=119,y=segments_y_pos,xend=174,yend=segments_y_pos), linewidth=alpha, colour="#cab2d6") +
  geom_segment(aes(x=124+174,y=segments_y_pos,xend=147+174,yend=segments_y_pos), linewidth=alpha, colour="#4daf4a")+
  geom_segment(aes(x=174,xend=124+174,y=segments_y_pos-offset_y,yend=segments_y_pos-offset_y))+
  geom_segment(aes(x=147+174,xend=400,y=segments_y_pos-offset_y,yend=segments_y_pos-offset_y))+
  scale_fill_manual(values=c("#d73027", "#abd9e9", "#313695")) +
  xlab("Position on HBsAg protein sequence") +
  scale_y_continuous(breaks=seq(-80,80,10))+
  ylab(expression(atop("Difference in 15-mer binding ranks between dimers", paste(symbol('\254 '), "01:03-26:01 - 15-mer of higher rank", "                       ", "01:03-04:01 - 15-mer of higher rank", symbol(' \256')))))+
  theme_bw()+
  theme(plot.margin=unit(c(5.5,5.5,5.5,20), "points")) +
  geom_vline(xintercept=119, linetype="dashed")+
  geom_vline(xintercept=174, linetype="dashed")+
  geom_vline(xintercept=124+174, linetype="dashed")+
  geom_vline(xintercept=147+174, linetype="dashed")+
  annotate("text", x=(1+119)/2, y=segments_y_pos, label="bold(Pre-S1)", parse=TRUE)+
  annotate("text", x=(119+174)/2, y=segments_y_pos, label="bold(Pre-S2)", parse=TRUE)+
  annotate("text", x=(124+174+147+174)/2, y=segments_y_pos, label="bold(a-det.)", parse=TRUE)+
  annotate("text", x=(174+124+174)/2, y=segments_y_pos, label="bold(S)", parse=TRUE)+
  annotate("text", x=(147+174+400)/2, y=segments_y_pos, label="bold(S)", parse=TRUE)


a<-1
ggsave("plot_difference_in_binding_pred.pdf", plot=graph, height = a*8.5, width=a*17, device = cairo_pdf())
ggsave(paste0(pathPaper, "fig6_col_plot_diff_binding.pdf"), plot=graph, height = a*8.5, width=a*17, device = cairo_pdf())

write_tsv(diff_df,paste0(pathAfterWetLab,"diff_A01_B26.tsv"))
