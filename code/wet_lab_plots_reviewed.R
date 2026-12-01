library(tidyverse)
library(ggpubr)
library(lme4)
library(lmerTest)
library(emmeans)

# Set the paths below to the corresponding locations on your system
pathAfterWetLab<-"/path/to/paper/after_wet_lab/"
pathPlates<-"/path/to/plate_reader_data/"

setwd(pathAfterWetLab)

ERROR_TYPE <- "sd"
CONTROL <- "DMSO"

binding_predictions_controls <- list(
  B04 = c(A1 = TRUE,  A2 = TRUE,  A3 = FALSE, A4 = FALSE,
          A5 = TRUE,  A6 = TRUE,  A7 = FALSE, A8 = FALSE),
  B26 = c(A1 = FALSE, A2 = FALSE, A3 = TRUE,  A4 = TRUE,
          A5 = TRUE,  A6 = TRUE,  A7 = FALSE, A8 = FALSE)
)

locations<-data.frame(group=c(paste0("A",c(1:8))),
                      Location=c("S antigen",
                                 "S antigen",
                                 "S antigen",
                                 "pre-S antigen",
                                 "pre-S antigen",
                                 "pre-S antigen",
                                 "S antigen",
                                 "S antigen"))

control_values<-data.frame(
  group                = c("A1", "A2", "A3", "A4", "A5", "A6", "A7", "A8"),
  Sequence               = c("WFAGLSPTVWLSVIW", "LPVLQAGFFLLTRIL",
                             "GPCRTCTIPAQGTSM", "SSKPRRGMGTNLSVP",
                             "DPRVRGLSFPAGGSS", "PNKDHWTEANKVGVG",
                             "TSNHSPTSCPPICPG", "GSTTTSTGPCKTCTT"),
  B04_binding_prediction = c(3.46, 4.78, 87.89, 64.21, 4.67, 7.15, 95, 95),
  B26_binding_prediction = c(74.12, 62.87, 31.76, 6.38, 13.27, 0.97, 93.77, 95),
  stringsAsFactors = FALSE
)

assay_values <- data.frame(
  group                = c("AM1", "AM2", "AM3", "AM4", "AM5", "AM6",
                             "AM7", "AM8", "AM9", "AM10", "AM11","DMSO"),
  Sequence               = c("TGPCRTCTIPAQGTS", "TGPCRTCTTPAQGNS",
                             "TGPCRTCTITAQGTS", "TGPCKTCTIPAQGTS",
                             "TGPCRTCTTLAQGTS", "VGPCRTCTTTVQGTS",
                             "TGPCRTCMTTAQGTS", "TGPCRTCMTLAQGTS",
                             "TGPCKTCTTLAQGTS", "TGPCKTCTALAQGTS",
                             "TGPCKTCTSPAQGNS",""),
  I126T                  = c("wild-type", "present", "present", "wild-type",
                             "present", "present", "present", "present",
                             "present", "present", "wild-type",""),
  R122K                  = c("wild-type", "wild-type", "wild-type", "present",
                             "wild-type", "wild-type", "wild-type", "wild-type",
                             "present", "present", "present",""),
  P127L                  = c("wild-type", "wild-type", "wild-type", "wild-type",
                             "present", "wild-type", "wild-type", "present",
                             "present", "present", "wild-type",""),
  B04_binding_prediction = c(85.1, 86.08, 91.44, 95, 82, 93.85,
                             93.5, 92.86, 93.56, 92.46, 93.18,NA),
  B26_binding_prediction = c(28.53, 28.52, 52, 54.93, 80.9, 67.8,
                             51.07, 65, 88.99, 80.55, 61.56,NA),
  colour=c("#4daf4a",rep("black",10),"#e41a1c"),
  line_type=c("solid",rep("dotted",10),"solid"),
  stringsAsFactors = FALSE
)

read_prism_tsv <- function(path) {
  # read everything as character, tab-separated, no auto-renaming
  raw <- read.delim(path, header = FALSE, sep = "\t",
                    colClasses = "character", check.names = FALSE,
                    stringsAsFactors = FALSE)

  group_labels <- as.character(raw[1, ])      # first row = labels
  body <- raw[-1, , drop = FALSE]             # the rest = data

  # comma -> dot, then numeric, for every cell
  body[] <- lapply(body, function(col) as.numeric(gsub(",", ".", col, fixed = TRUE)))

  conc <- body[[1]]                            # first column = concentration
  vals <- body[, -1, drop = FALSE]             # measurement columns
  glab <- group_labels[-1]                     # their group labels

  # build long format: one row per (conc, group, replicate)
  long <- do.call(rbind, lapply(seq_along(glab), function(j) {
    data.frame(conc  = conc,
               group = glab[j],
               value = vals[[j]],
               stringsAsFactors = FALSE)
  }))
  long
}

summarise_plate <- function(long, error_type = "sd") {
  long %>%
    filter(!is.na(value)) %>%
    group_by(group, conc) %>%
    summarise(
      n    = dplyr::n(),
      mean = mean(value),
      sd   = sd(value),
      sem  = sd(value) / sqrt(dplyr::n()),
      .groups = "drop"
    ) %>%
    mutate(err = if (error_type == "sem") sem else sd)
}

plot_plate <- function(summ, title, control = "DMSO", wildtype = "AM1") {
  # order groups: AM1..AM11 numerically, control last
  am <- summ$group[grepl("^AM", summ$group)]
  am_order <- paste0("AM", sort(unique(as.integer(gsub("AM", "", am)))))
  grp_order <- c(am_order, control)
  summ$group <- factor(summ$group, levels = grp_order)

  # NEW: legend-grouping variable with only 3 levels
  legend_lvls <- c(paste0(wildtype, " (wild type)"), "AM2-AM11", control)
  summ$legend_grp <- ifelse(
    as.character(summ$group) == wildtype, paste0(wildtype, " (wild type)"),
    ifelse(as.character(summ$group) == control, control, "AM2-AM11")
  )
  summ$legend_grp <- factor(summ$legend_grp, levels = legend_lvls)

  # color + linetype keyed on the 3-level legend variable
  cols <- setNames(c("#377eb8", "black", "#e41a1c"), legend_lvls)
  type <- setNames(c("solid",   "dotted", "solid"),  legend_lvls)

  ggplot(summ, aes(conc, mean, color = legend_grp, linetype = legend_grp,
                   group = group)) +
    geom_errorbar(aes(ymin = mean - err, ymax = mean + err),
                  width = 0.08, linewidth = 0.4) +
    geom_point(size = 1.8) +
    geom_line(linewidth = 0.8) +
    scale_x_log10(
      breaks = scales::trans_breaks("log10", function(x) 10^x),
      labels = scales::trans_format("log10", scales::math_format(10^.x))
    ) +
    scale_color_manual(values = cols, name = "15-mer\npeptide") +
    scale_linetype_manual(values = type, name = "15-mer\npeptide") +
    labs(x = "[Peptide], nM", y = "mPa Value", title = title) +
    theme_classic(base_size = 12) +
    theme(legend.position = "right",
          plot.title = element_text(hjust = 0.5, face = "bold")) +
    coord_cartesian(ylim = c(0, 200))
}

plot_plate_control <- function(summ, title, allele, control = "DMSO") {
  # order groups: A1..An numerically, control last
  a_groups <- summ$group[grepl("^A[0-9]+$", summ$group)]
  a_order  <- paste0("A", sort(unique(as.integer(gsub("A", "", a_groups)))))
  grp_order <- c(a_order, control)
  summ$group <- factor(summ$group, levels = grp_order)

  # look up prediction for this allele
  preds <- binding_predictions_controls[[allele]]
  if (is.null(preds)) {
    stop("No predictions found for allele '", allele,
         "'. Available: ", paste(names(binding_predictions_controls), collapse = ", "))
  }

  # keep only peptides that have a prediction (drops control + unknowns)
  keep <- a_order[a_order %in% names(preds)]
  summ <- summ[as.character(summ$group) %in% keep, , drop = FALSE]
  summ$group <- factor(summ$group, levels = keep)

  # classify each group: Binder / Non-binder / Unknown / Control
  status <- sapply(as.character(grp_order), function(g) {
    if (g == control) return("Control")
    if (!is.na(preds[g])) {
      if (preds[g]) "Binder" else "Non-binder"
    } else {
      "Unknown"
    }
  })
  summ$status <- factor(status[as.character(summ$group)],
                        levels = c("Binder", "Non-binder", "Unknown", "Control"))

  status_cols <- c(Binder       = "#2ca02c",
                   `Non-binder` = "#984ea3")

  ggplot(summ, aes(conc, mean, color = status, group = group)) +
    geom_errorbar(aes(ymin = mean - err, ymax = mean + err),
                  width = 0.08, linewidth = 0.4) +
    geom_point(size = 1.8) +
    geom_line(linewidth=0.8)+
    scale_x_log10(
      breaks = scales::trans_breaks("log10", function(x) 10^x),
      labels = scales::trans_format("log10", scales::math_format(10^.x))
    ) +
    scale_y_continuous(limits = c(0, 200)) +
    scale_color_manual(values = status_cols, name = "in-silico\nprediction")+
    labs(x = "[Peptide], nM", y = "mPa Value",
         title = title) +
    theme_classic(base_size = 12) +
    theme(legend.position = "right",
          plot.title = element_text(hjust = 0.5, face = "bold"))
}

#load files
b01am1<-read_prism_tsv(paste0(pathPlates, "A1B4 A2B26 p3 AM1_AM11 010526/R/A1_B04.txt")) %>%
  mutate(experiment="VEM") %>%
  mutate(allele="DPB1_0401") %>%
  mutate(run=1)
b26am1<-read_prism_tsv(paste0(pathPlates, "A1B4 A2B26 p3 AM1_AM11 010526/R/A2_B26.txt")) %>%
  mutate(experiment="VEM") %>%
  mutate(allele="DPB1_2601") %>%
  mutate(run=1)
b01am2<-read_prism_tsv(paste0(pathPlates, "A1B4 A2B26 p3 AM1_AM11 070526/R/HLADP_A101_B104.txt")) %>%
  mutate(experiment="VEM") %>%
  mutate(allele="DPB1_0401") %>%
  mutate(run=2)
b26am2<-read_prism_tsv(paste0(pathPlates, "A1B4 A2B26 p3 AM1_AM11 070526/R/HLADP_A102_B126.txt")) %>%
  mutate(experiment="VEM") %>%
  mutate(allele="DPB1_2601") %>%
  mutate(run=2)

b01cont1<-read_prism_tsv(paste0(pathPlates, "A1B4 A2B26 p3 controls 130526/R/A01B04.txt")) %>%
  mutate(experiment="in-silico validation") %>%
  mutate(allele="DPB1_0401") %>%
  mutate(run=1)
b26cont1<-read_prism_tsv(paste0(pathPlates, "A1B4 A2B26 p3 controls 130526/R/A02B26.txt")) %>%
  mutate(experiment="in-silico validation") %>%
  mutate(allele="DPB1_2601") %>%
  mutate(run=1)
b01cont2<-read_prism_tsv(paste0(pathPlates, "A1B4 A2B26 p3 controls 150526/R/A1B04.txt")) %>%
  mutate(experiment="in-silico validation") %>%
  mutate(allele="DPB1_0401") %>%
  mutate(run=2)
b26cont2<-read_prism_tsv(paste0(pathPlates, "A1B4 A2B26 p3 controls 150526/R/A2B26.txt")) %>%
  mutate(experiment="in-silico validation") %>%
  mutate(allele="DPB1_2601") %>%
  mutate(run=2)

#save files
all_files<-bind_rows(b01am1,b01am2,b26am1,b26am2,b01cont1,b01cont2,b26cont1,b26cont2)
write_tsv(all_files,"supp_in_silico_full_results.tsv")

#summarize
summ_b01am1<-summarise_plate(b01am1, ERROR_TYPE)
summ_b26am1<-summarise_plate(b26am1, ERROR_TYPE)
summ_b01am2<-summarise_plate(b01am2, ERROR_TYPE)
summ_b26am2<-summarise_plate(b26am2, ERROR_TYPE)

summ_b01cont1<-summarise_plate(b01cont1, ERROR_TYPE) %>%
  left_join(.,locations)
summ_b26cont1<-summarise_plate(b26cont1, ERROR_TYPE) %>%
  left_join(.,locations)
summ_b01cont2<-summarise_plate(b01cont2, ERROR_TYPE) %>%
  left_join(.,locations)
summ_b26cont2<-summarise_plate(b26cont2, ERROR_TYPE) %>%
  left_join(.,locations)

#plot
p_b01am1<-plot_plate(summ_b01am1, title = "VEM: DPB1*04:01", control = CONTROL)
p_b26am1<-plot_plate(summ_b26am1, title = "VEM: DPB1*26:01", control = CONTROL)
p_b01am2<-plot_plate(summ_b01am2, title = "VEM: DPB1*04:01", control = CONTROL)
p_b26am2<-plot_plate(summ_b26am2, title = "VEM: DPB1*26:01", control = CONTROL)


p_b01cont1<-plot_plate_control(summ_b01cont1, allele="B04", title = "In-silico validation: DPB1*04:01", control = CONTROL)
p_b26cont1<-plot_plate_control(summ_b26cont1, allele="B26", title = "In-silico validation: DPB1*26:01", control = CONTROL)
p_b01cont2<-plot_plate_control(summ_b01cont2, allele="B04", title = "In-silico validation: DPB1*04:01", control = CONTROL)
p_b26cont2<-plot_plate_control(summ_b26cont2, allele="B26", title = "In-silico validation: DPB1*26:01", control = CONTROL)


plot1a<-ggarrange(p_b01am1,p_b26am1,ncol=2,nrow=1,
                 common.legend = TRUE,
                 legend="right",
                 labels=c("C","D"))

plot1b<-ggarrange(p_b01cont1,p_b26cont1,ncol=2,nrow=1,
                 common.legend = TRUE,
                 legend="right",
                 labels=c("A","B"))

plot1<-ggarrange(plot1b,plot1a,nrow=2,ncol=1, common.legend=FALSE)


plot2a<-ggarrange(p_b01am2,p_b26am2,ncol=2,nrow=1,
                  common.legend = TRUE,
                  legend="right",
                  labels=c("C","D"))

plot2b<-ggarrange(p_b01cont2,p_b26cont2,ncol=2,nrow=1,
                  common.legend = TRUE,
                  legend="right",
                  labels=c("A","B"))

plot2<-ggarrange(plot2b,plot2a,nrow=2,ncol=1, common.legend=FALSE)

ggsave("fig_7.pdf",plot1,height=8.5,width=15)
ggsave("supp_fig_15.pdf",plot2,height=8.5,width=15)
ggsave("fig_7.png",plot1,height=8.5,width=15)
ggsave("supp_fig_15.png",plot2,height=8.5,width=15)

### quantitative ###

all_files <- all_files[!is.na(all_files$value), ]
all_files$logconc <- log10(all_files$conc)
all_files$run <- factor(all_files$run)

results <- all_files %>%
  group_by(experiment, allele, group) %>%
  group_modify(~{
    m <- tryCatch(lmer(value ~ logconc + (1 | run), data = .x), error = function(e) NULL)
    if (is.null(m)) return(data.frame(slope=NA, se=NA, p=NA))
    co <- summary(m)$coefficients
    data.frame(slope = co["logconc","Estimate"],
               se    = co["logconc","Std. Error"],
               p     = co["logconc","Pr(>|t|)"])
  }) %>% ungroup()

print(as.data.frame(results), digits = 4)
write_tsv(results %>% mutate(negative_slope=ifelse(slope<0,"Yes","No")), "ic50_curve.tsv")


#low concentration
low <- all_files %>% group_by(experiment, allele) %>%
  filter(conc == min(conc)) %>% ungroup()

low %>% group_by(experiment, allele) %>% group_walk(~{
  cat("\n===", .y$experiment, .y$allele, "(conc =", min(.x$conc), "nM) ===\n")
  m <- lmer(value ~ group + (1 | run), data = .x)
  print(anova(m))                       # overall: do peptides differ?
  print(summary(emmeans(m, pairwise ~ group)$contrasts))  # which pairs differ
})
