library(tidyverse)
library(vroom)
library(ggtext)
library(ggpubr)

# Set the paths below to the corresponding locations on your system
pathSummStats<-"/path/to/bangladesh/regenie_output/"
pathOut<-"/path/to/bangladesh/summ_stats_munging/"
pathFig<-"/path/to/bangladesh/paper_stuff/"

lambda<- function(Pval){return(median(qchisq(1-Pval,1))/qchisq(0.5,1))}

#now do the munging
pheno<-c("Anti_HBs",
         "Dtxd",
         "Ttx",
         "ptx",
         "Prn",
         "FHA", 
         "HiB",
         "measles")

pheno_title<-c("anti-HBs", "anti-DT", "anti-TT", "anti-PT", "anti-PRN", "anti-FHA", "anti-HiB", "anti-Measles")

for(cohort in c("provide", "crypto")){

  #manhattan plots only for qq norm
  plot_combined<-c()
  for(p in 1:length(pheno)){
    summ_stats<-vroom(paste0(pathSummStats, "bangladesh_step2_", cohort, "_qq_", pheno[p], ".txt.gz"),
                      col_select = c(Chr,Pos,Pval,AAF)) %>%
      filter(!is.na(Pval)) %>%
      filter(AAF>0.005 & AAF<0.995) %>%
      rename(Chromosome=Chr) %>%
      rename(Position=Pos) %>%
      arrange(Chromosome, Position)

    y_lim<-24

    data_cum <- summ_stats %>% 
      group_by(Chromosome) %>% 
      summarise(Position = max(Position)) %>% 
      mutate(bp_add = lag(cumsum(Position), default = 0)) %>% 
      select(Chromosome, bp_add)

    gwas_data <- summ_stats %>% 
      inner_join(data_cum, by = "Chromosome") %>% 
      mutate(bp_cum = Position + bp_add)

    rm(summ_stats)

    axis_set <- gwas_data %>% 
      group_by(Chromosome) %>% 
      summarize(center = mean(bp_cum))

    sig <- 5e-8/8

    infla<-lambda(gwas_data$Pval)

    tit<-paste0(pheno_title[p], ", lambda = ", format(infla, digits=3), ".")

    man_plot<-gwas_data %>%
      ggplot(., aes(x = bp_cum, y = -log10(Pval), 
                    color = as_factor(Chromosome))) +
      geom_hline(yintercept = -log10(sig), color = "grey40", linetype = "dashed") + 
      geom_point(alpha = 0.75) +
      scale_x_continuous(label = axis_set$Chromosome, breaks = axis_set$center) +
      scale_y_continuous(expand = c(0,0), limits = c(0, y_lim)) +
      scale_color_manual(values = rep(c("#276FBF", "#183059"), unique(length(axis_set$Chromosome)))) +
      scale_size_continuous(range = c(0.5,3)) +
      labs(x = NULL, 
           y = "-log<sub>10</sub>(p)") + 
      ggtitle(tit)+
      theme_minimal() +
      theme( 
        legend.position = "none",
        panel.border = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        axis.title.y = element_markdown(),
        axis.text.x = element_text(angle = 0, size = 8, vjust = 0.5)
      )

    ci <- 0.95
    nSNPs<-nrow(gwas_data)
    qqplot_data<-plotdata <- data.frame(
      observed = -log10(sort(gwas_data$Pval)),
      expected = -log10(ppoints(nSNPs)),
      clower   = -log10(qbeta(p = (1 - ci) / 2, shape1 = seq(nSNPs), shape2 = rev(seq(nSNPs)))),
      cupper   = -log10(qbeta(p = (1 + ci) / 2, shape1 = seq(nSNPs), shape2 = rev(seq(nSNPs))))
    )

    plotdata_sub <- plotdata %>%
      filter(expected <= 2) %>%
      sample_frac(0.01)

    plotdata_sup <- plotdata %>%
      filter(expected > 2)

    plotdata_small <- rbind(plotdata_sub, plotdata_sup)

    qq_plot<-ggplot(plotdata_small, aes(x = expected, y = observed)) +
      geom_ribbon(aes(ymax = cupper, ymin = clower), fill = "grey30", alpha = 0.5) +
      geom_point(size=0.5) +
      geom_segment(data = . %>% filter(expected == max(expected)), 
                   aes(x = 0, xend = expected, y = 0, yend = expected),
                   size = 1.25, alpha = 0.5, color = "grey30", lineend = "round") +
      labs(x = expression(paste("Expected -log"[10],"(", plain(p),")")),
           y = expression(paste("Observed -log"[10],"(", plain(p),")"))) +
      theme_minimal()


    plot_combined[[p]]<-man_plot+annotation_custom(ggplotGrob(qq_plot), 
                                                   xmin=1573038438, xmax=2873038438,
                                                   ymin=(y_lim-1)/2, ymax=y_lim-1)

  }


  final<-ggarrange(plotlist=plot_combined, ncol=2, nrow=4, labels="AUTO")
  ggsave(plot=final, filename=paste0(pathFig, "supp_fig_",cohort ,"_man_qq.png"), height=22*0.9, width=17*0.9, type="cairo-png")

}
