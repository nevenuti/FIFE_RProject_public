

# Title: Creating additional results figures for inclusion in the
# Supplemental Materials section of the publication

# Author: Nina Venuti

# Script inputs: 1) a .csv file of fire injury-fecundity project data,
# cleaned and prepared for modeling, and 2) a series of fitted generalized
# additive models (GAMs) of ABCO, PIPJ, and PILA cone counts one- and two-
# years after fire injury, stored in the Environment pane after running each, 
# species-specific iteration of script #3 ("03_model_fitting_SPPCODE.R").

# Script outputs: three supplemental results figures - the first, 
# displaying total raw (ie. field-collected) cone counts by species and 
# sample year; the second, displaying the estimated marginal effects of
# tree size on predicted cone counts for each species-year base model
# (e.g., "ABCO_myr1", "PIPJ_myr2"); and the third, displaying the estimated
# marginal effects of mistletoe infestation on predicted cone counts in 
# PIPJ two years post-fire (the only species-year in which mistletoe was 
# found to have a significant effect on total cone counts). All plots are
# exported as both .png and .pdf files.

library("tidyverse")
library("gratia")
library("cowplot")


## plotting field-collected total annual cone counts by species and 
## sample year (note that this figure is included in the main text,
## rather than the Supplementary Materials section, of the publication)...

# loading the model dataset...
model_data <- read_csv("data/FIFE_model_data_FINAL.csv")

# prepping the model data for plotting by removing unnecessary columns, 
# lumping PIPO and PIJE individuals into a single yellow pine ("PIPJ")
# category, replacing cone counts with "NA" values for trees that were 
# NOT alive in each sample year (ie. only keeping cone counts for live/
# modeled trees in each sample year), replacing all 0 counts with 1 (to
# enable plotting on a log-transformed y-axis), and pivoting longer 
# (to enable color-coding by sample year/plotting on the same axes)...
model_data_forboxplot <- model_data %>% 
  select(SppCode, TagNumber, TreeStatus_yr1, TreeStatus_yr2,
         TotalConesConservative_count_yr1, 
         TotalConesConservative_count_yr2) %>% 
  mutate(SppCode = case_when(SppCode %in% c("PIPO", "PIJE") ~ "PIPJ",
                             .default = SppCode)) %>% 
  mutate(TotalConesConservative_count_yr1 = case_when(
    TreeStatus_yr1 != "A" ~ NA,
    .default = TotalConesConservative_count_yr1)) %>% 
  mutate(TotalConesConservative_count_yr2 = case_when(
    TreeStatus_yr2 != "A" ~ NA,
    .default = TotalConesConservative_count_yr2)) %>% 
  mutate(across(starts_with("TotalCones"),
                .fns = ~case_when(.x == 0 ~ 1,
                                  .default = .x),
                .names = "{.col}_fortransform")) %>% 
  select(-c(3:6)) %>% 
  rename("yr1" = "TotalConesConservative_count_yr1_fortransform",
         "yr2" = "TotalConesConservative_count_yr2_fortransform") %>% 
  group_by(SppCode, TagNumber) %>% 
  pivot_longer(cols = c(3:4),
               names_to = "sample_yr",
               values_to = "TotalConesConservative_count") %>% 
  mutate(sample_yr = as.factor(sample_yr)) %>% 
  mutate(SppCode = factor(SppCode, levels = c("ABCO", "PIPJ", "PILA")))

# plotting total annual cone counts per species and sample year...
cones_peryear_boxplot <- ggplot(data = model_data_forboxplot,
                                aes(x = SppCode,
                                    y = TotalConesConservative_count, 
                                    color = sample_yr)) +
  geom_jitter(position = position_jitterdodge(dodge.width = 0.75),
              size = 0.5) +
  geom_boxplot(alpha = 0.5,
               outlier.shape = "+",
               outlier.size = 2,
               outlier.alpha = 1) +
  scale_color_manual(values = c("yr1" = "paleturquoise4",
                                "yr2" = "cadetblue3"),
                     labels = c("year 1", 
                                "year 2")) +
  scale_y_continuous(trans = "log",
                     breaks = c(0, 5, 25, 50, 100, 250, 500, 1000)) +
  ylab("Number of cones per tree") +
  xlab("Taxon") +
  scale_x_discrete(labels = c("ABCO" = "white fir",
                              "PIPJ" = "yellow pine",
                              "PILA" = "sugar pine")) +
  theme_classic() +
  guides(color = guide_legend(title = "Sample year")) +
  theme(axis.title.x = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        axis.text.x = element_text(size = 8),
        axis.text.y = element_text(size = 8),
        legend.title = element_text(size = 8, face = "bold",
                                    margin = margin(0, 0.5, 0, 0, "cm")),
        legend.text = element_text(size = 7),
        legend.direction = "horizontal",
        legend.key.size = unit(0.5, "cm"),
        legend.key.spacing.x = unit(0.3, "cm"),
        legend.margin = margin(0, 0, 0, 0, "cm"),
        legend.position = "top",
        legend.justification = "center",
        legend.justification.top = c(0.5))
cones_peryear_boxplot

# exporting this box plot as both a .png and a .pdf file...
# ggsave(plot = cones_peryear_boxplot,
#        filename = "results/figures/cones_peryr_boxplot.png",
#        width = 8.5,
#        height = 8.5,
#        units = "cm",
#        dpi = 600)
# 
# ggsave(plot = cones_peryear_boxplot,
#        filename = "results/figures/cones_peryr_boxplot.pdf",
#        width = 8.5,
#        height = 8.5,
#        units = "cm",
#        dpi = 600)



## compiling the six DBH partial effects plots (one from each species-year
## base model) into a single figure for publication...

# using the gratia package to recreate the partial effects plots
# for the smooth term "s(DBH_cm_scaled)" for each mgcv-fit, species-year 
# base model...

# starting with ABCO_myr1...
DBH_effects_plot_ABCOyr1 <- gratia::draw(ABCO_myr1, select = 1) +
  labs(title = NULL,
       caption = NULL,
       x = "DBH (scaled)") +
  scale_y_continuous(limits = c(-1, 2.2),
                     breaks = c(-1, 0, 1, 2)) +
  theme_classic() +
  theme(axis.title.x = element_text(size = 12),
        axis.title.y = element_text(size = 12),
        axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10))
DBH_effects_plot_ABCOyr1

# moving on to ABCO_myr2...
DBH_effects_plot_ABCOyr2 <- gratia::draw(ABCO_myr2, select = 1) +
  labs(title = NULL,
       caption = NULL,
       x = "DBH (scaled)") +
  scale_y_continuous(limits = c(-1, 1.2),
                     breaks = c(-1, 0, 1)) +
  theme_classic() +
  theme(axis.title.x = element_text(size = 12),
        axis.title.y = element_text(size = 12),
        axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10))
DBH_effects_plot_ABCOyr2

# then to PIPJ_myr1...
DBH_effects_plot_PIPJyr1 <- gratia::draw(PIPJ_myr1, select = 1) +
  labs(title = NULL,
       caption = NULL,
       x = "DBH (scaled)") +
  scale_y_continuous(limits = c(-2, 4),
                     breaks = c(-2, 0, 2, 4)) +
  theme_classic() +
  theme(axis.title.x = element_text(size = 12),
        axis.title.y = element_text(size = 12),
        axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10))
DBH_effects_plot_PIPJyr1

# and PIPJ_myr2...
DBH_effects_plot_PIPJyr2 <- gratia::draw(PIPJ_myr2, select = 1) +
  labs(title = NULL,
       caption = NULL,
       x = "DBH (scaled)") +
  scale_y_continuous(limits = c(-2, 4.2),
                     breaks = c(-2, 0, 2, 4)) +
  theme_classic() +
  theme(axis.title.x = element_text(size = 12),
        axis.title.y = element_text(size = 12),
        axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10))
DBH_effects_plot_PIPJyr2

# then to PILA_myr1...
DBH_effects_plot_PILAyr1 <- gratia::draw(PILA_myr1, select = 1) +
  labs(title = NULL,
       caption = NULL,
       x = "DBH (scaled)") +
  scale_y_continuous(limits = c(-3, 4),
                     breaks = c(-2, 0, 2, 4)) +
  theme_classic() +
  theme(axis.title.x = element_text(size = 12),
        axis.title.y = element_text(size = 12),
        axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10))
DBH_effects_plot_PILAyr1

# and finally, PILA_myr2...
DBH_effects_plot_PILAyr2 <- gratia::draw(PILA_myr2, select = 1) +
  labs(title = NULL,
       caption = NULL,
       x = "DBH (scaled)") +
  scale_y_continuous(limits = c(-2, 4.2),
                     breaks = c(-2, 0, 2, 4)) +
  theme_classic() +
  theme(axis.title.x = element_text(size = 12),
        axis.title.y = element_text(size = 12),
        axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10))
DBH_effects_plot_PILAyr2

# combining these six partial effects plots into a single panel for
# publication...
DBH_effects_plot_ALLSPPYRS <- plot_grid(DBH_effects_plot_ABCOyr1,
                                        DBH_effects_plot_ABCOyr2,
                                        DBH_effects_plot_PIPJyr1,
                                        DBH_effects_plot_PIPJyr2,
                                        DBH_effects_plot_PILAyr1,
                                        DBH_effects_plot_PILAyr2,
                                        nrow = 3,
                                        ncol = 2,
                                        labels = c("white fir year 1",
                                                   "white fir year 2",
                                                   "yellow pine year 1",
                                                   "yellow pine year 2",
                                                   "sugar pine year 1", 
                                                   "sugar pine year 2"),
                                        label_size = 14,
                                        hjust = c(-0.5, -0.5,
                                                  -0.41, -0.41,
                                                  -0.42, -0.42),
                                        vjust = 2.3,
                                        align = "hv")
DBH_effects_plot_ALLSPPYRS

# exporting this panel plot as both a .png and a .pdf file...
# ggsave(plot = DBH_effects_plot_ALLSPPYRS,
#        filename = "results/figures/DBH_partial_effects_plot_allspp.png",
#        width = 18, 
#        height = 22,
#        units = "cm",
#        dpi = 600)
# 
# ggsave(plot = DBH_effects_plot_ALLSPPYRS,
#        filename = "results/figures/DBH_partial_effects_plot_allspp.pdf",
#        width = 18, 
#        height = 22,
#        units = "cm",
#        dpi = 600)



## extracting and saving the partial effects plot for the smooth
## term "s(MistletoeClumpsOrBranches_count_yr2_scaled)" from the relevant
## model of PIPJ fecundity two years post-fire (ie. PIPJ_m8)...

# recreating the Mistletoe_count partial effects plot using the gratia
# package...
mistletoe_effects_plot_PIPJyr2 <- gratia::draw(PIPJ_m8, select = 4, 
                                               rug = FALSE) +
  labs(title = NULL,
       caption = NULL,
       x = "Mistletoe infestation intensity (scaled)") +
  theme_classic() +
  theme(axis.title.x = element_text(size = 12),
        axis.title.y = element_text(size = 12),
        axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10))
mistletoe_effects_plot_PIPJyr2

# adding a rug plot by hand, to allow the tick marks to be jittered...
mistletoe_effects_plot_PIPJyr2_plusrug <- mistletoe_effects_plot_PIPJyr2 +
  geom_rug(data = PIPJ_data_yr2,
           aes(x = MistletoeClumpsOrBranches_count_yr2_scaled,
               y = 0),
           inherit.aes = FALSE,
           sides = "b",
           position = "jitter",
           alpha = 0.5)
mistletoe_effects_plot_PIPJyr2_plusrug

# exporting the mistletoe partial effects plot (with rug) as both a 
# .png and a .pdf file...
# ggsave(plot = mistletoe_effects_plot_PIPJyr2_plusrug,
#        filename = "results/figures/Mistletoe_partial_effects_plot_PIPJyr2.png",
#        width = 6, 
#        height = 4,
#        units = "in",
#        dpi = 600)
# 
# ggsave(plot = mistletoe_effects_plot_PIPJyr2_plusrug,
#        filename = "results/figures/Mistletoe_partial_effects_plot_PIPJyr2.pdf",
#        width = 6, 
#        height = 4,
#        units = "in",
#        dpi = 600)




