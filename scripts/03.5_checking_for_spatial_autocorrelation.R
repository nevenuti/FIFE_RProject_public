

# Title: Checking and plotting trends in spatial autocorrelation in
# species-year "base model" residuals 

# Authors: Nina Venuti and Andrew Latimer

# Script inputs: 1) a series of data.frames used to fit species- and year- 
# specific "base models" (e.g., "ABCO_data_yr1_full", "PILA_data_yr2"), and
# 2) a series of "base models" (fitted GAMs) of ABCO, PIPJ, and PILA
# cone counts one- and two-years after fire injury (e.g., ABCO_myr1, 
# PILA_myr2). All necessary script inputs should appear in the Environment
# pane after running each, species-specific iteration of script #3 
# ("03_model_fitting_SPPCODE.R").

# Script outputs: A large panel plot of spline correlograms, displaying
# trends in spatial autocorrelation in base model residuals for each
# species, year, and study site combination. The panel plot is exported
# as both a .png and a .pdf file.

library("tidyverse")
library("sf")
library("ncf")
library("cowplot")


## preparing all species-year data.frames for spatial autocorrelation
## checks, by transforming individual trees' lat/long coordinates 
## into points projected in California Albers (a Coordinate Reference 
## System which uses meters for units), and adding columns for tree
## locations (x, y) and relevant base model residuals...

# writing a function (prep_df_for_correlog) that tackles these steps...

# function inputs:
# data (a data.frame) = a species- and sample year-specific table of
#     field-collected data on tree size, fire injury, and fecundity. 
# model (a fitted GAM) = a species-year base model, fitting total 
#     conservative cone counts as a function of crown injury, tree size,
#     crown injury x tree size, and study site. 

# function output:
# data_spatial (an sf object and data.frame) = a table containing 
#     projected coordinates of individual tree locations, and base
#     model residuals.

prep_df_for_correlog <- function(data, model) {
  
  # transform the data.frame into a spatial object, by converting 
  # field-recorded lat/long coordinates into points projected in 
  # EPSG:4326 (ie. WGS 84) 
  data_spatial = st_as_sf(x = data,
                          coords = c("TreeLongitude", "TreeLatitude"),
                          crs = 4326,
                          remove = FALSE) %>% 
    
    # reproject these points in EPSG:3310 (ie. California Albers),
    # which uses meters for units
    st_transform(crs = 3310) %>% 
    
    # save the x and y components of coordinates in individual columns
    mutate(x = st_coordinates(.)[,1],
           y = st_coordinates(.)[,2]) %>% 
    
    # add a column for the relevant species-year base model's residuals, 
    # on the response scale
    mutate(resids = residuals.gam(object = model, 
                                  type = "response"))
  
  # return this spatial data.frame
  return(data_spatial)
  
}

# applying this function to all six species-year data.frames and 
# base models...
ABCO_data_yr1_spatial <- prep_df_for_correlog(data = ABCO_data_yr1_full,
                                              model = ABCO_myr1)

ABCO_data_yr2_spatial <- prep_df_for_correlog(data = ABCO_data_yr2,
                                              model = ABCO_myr2)

PIPJ_data_yr1_spatial <- prep_df_for_correlog(data = PIPJ_data_yr1_full,
                                              model = PIPJ_myr1)

PIPJ_data_yr2_spatial <- prep_df_for_correlog(data = PIPJ_data_yr2,
                                              model = PIPJ_myr2)

PILA_data_yr1_spatial <- prep_df_for_correlog(data = PILA_data_yr1,
                                              model = PILA_myr1)

PILA_data_yr2_spatial <- prep_df_for_correlog(data = PILA_data_yr2,
                                              model = PILA_myr2)


## calculating spatial autocorrelation in the residuals of each species-
## year base model using the spline.correlog() function from the "ncf"
## package; note that the spline.correlog() function calculates spatial 
## autocorrelation as a function of distance as a continuous variable,
## rather than calculating correlation within discrete distance bins 
## (see Bjornstad and Falck 2001 for further information)...

# writing a function (calculate_spatial_autocorrelation) that uses
# tree locations (x, y coordinates) and base model residuals to calculate
# spatial autocorrelation for each species, sample year, and study site
# combination...

# function input:
# data_spatial (an sf object and data.frame) = a species- and sample year-
#     specific table containing projected coordinates of individual 
#     tree locations, and relevant base model residuals. 

# function output: 
# spline_data (a data.frame) = a table containing distances (in m), 
#     estimated correlation coefficients, and the lower and upper bounds 
#     of 95% confidence intervals around those estimates for trees 
#     within each species, sample year, and study site combination.

calculate_spatial_autocorrelation <- function(data_spatial) {
  
  # create an empty list in which to store multiple, site-specific
  # data.frames 
  df_list = list()
  
  # create a vector of SiteNames relevant to the species-year, sorted 
  # alphabetically
  sites = as.character(unique(sort(data_spatial$SiteName)))
  
  # for every SiteName in the sites vector
  for(i in sites) {
    
    # filter the spatial data.frame to just those rows that pertain
    # to the SiteName
    site_data = filter(data_spatial, SiteName == i)
    
    # calculate the correlation coefficients of the residual values
    # of tree pairs, using distance as a continuous variable 
    site_correl = spline.correlog(
      x = site_data$x,
      y = site_data$y,
      z = site_data$resids,
      df = sqrt(nrow(site_data)),  # the default degrees of freedom value
      resamp = 999)  # the number of samples to draw to create a
                     # bootstrapped distribution of correlation values
                     # (for confidence intervals) 
    
    # save the values of the site_correl object in a site-specific
    # data.frame (stored within df_list)
    df_list[[i]] = data.frame(SiteName = i,
                              Distance_m = as.vector(site_correl$real$predicted$x),
                              Correlation = as.vector(site_correl$real$predicted$y),
                              # extract the lower and upper bounds of the 95% 
                              # confidence interval for each correlation value;
                              # note that appropriate row numbers for lower 
                              # and upper bound CI values were found using
                              # rownames(site_correl$boot$boot.summary$predicted$y)
                              CI_lower = site_correl$boot$boot.summary$predicted$y[2,],
                              CI_upper = site_correl$boot$boot.summary$predicted$y[10,])
  }
  
  # combine all site-specific data.frames into one for the species-year
  spline_data = bind_rows(df_list)
  
  # return this comprehensive data.frame, containing correlation values
  # for each study site within the relevant species-year
  return(spline_data)
  
}

# applying this function to all six spatial data.frames (one for each
# species-year)...
spline_correl_data_ABCOyr1 <- calculate_spatial_autocorrelation(
  data_spatial = ABCO_data_yr1_spatial)

spline_correl_data_ABCOyr2 <- calculate_spatial_autocorrelation(
  data_spatial = ABCO_data_yr2_spatial)

spline_correl_data_PIPJyr1 <- calculate_spatial_autocorrelation(
  data_spatial = PIPJ_data_yr1_spatial)

spline_correl_data_PIPJyr2 <- calculate_spatial_autocorrelation(
  data_spatial = PIPJ_data_yr2_spatial)

spline_correl_data_PILAyr1 <- calculate_spatial_autocorrelation(
  data_spatial = PILA_data_yr1_spatial)

spline_correl_data_PILAyr2 <- calculate_spatial_autocorrelation(
  data_spatial = PILA_data_yr2_spatial)


## finally, plotting spline-based correlograms for each species, 
## sample year, and study site...

# writing a function (plot_spline_correlograms) that plots spline-based 
# correlograms for each study site within each species-year, and then arranges
# these correlograms into a single row of plots per species-year (for 
# further use below)...

# function input:
# spline_data (a data.frame) = a table containing distances (in m), 
#     estimated correlation coefficients, and the lower and upper bounds 
#     of 95% confidence intervals around those estimates for trees
#     within a given species and sample year.

# function output:
# spline_plots (a faceted plot) = a plot containing 3-4 spline 
#     correlograms, each of which displays trends in spatial autocorrelation
#     in base model residuals at a single study site, sampled within a given
#     species-year.

plot_spline_correlograms <- function(spline_data) {
  
  # create an empty list in which to store multiple, site-specific
  # correlograms
  plot_list = list()
  
  # create a vector of SiteNames relevant to the species-year,
  # sorted alphabetically
  sites = as.character(unique(sort(spline_data$SiteName)))
  
  # for every SiteName in the sites vector
  for(i in sites) {
    
    # filter the spline_data to just those rows that pertain to the
    # SiteName
    data_to_plot = filter(spline_data, SiteName == i)
    
    # create a correlogram with distance in meters on the x-axis, 
    # calculated correlation coefficients on the y-axis, and 95% 
    # confidence intervals indicated by grey bands; store this 
    # correlogram in the plot_list
    plot_list[[i]] = data_to_plot %>% 
      ggplot(aes(x = Distance_m, y = Correlation)) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
      geom_line() +
      geom_ribbon(aes(ymin = CI_lower, ymax = CI_upper), alpha = 0.3) +
      ylim(c(-1.2, 1.2)) +
      xlim(c(0, 500)) +
      labs(x = NULL, y = NULL) +
      theme_bw() + 
      theme(axis.text = element_text(size = 8),
            panel.grid = element_blank())
  }
  
  # for the species that were sampled at four study sites (ie. white fir 
  # and yellow pine), arrange site-specific correlograms in a single row,
  # using the plot_list (without any changes)
  if(length(sites) == 4) {
    spline_plots = cowplot::plot_grid(plotlist = plot_list,
                                      nrow = 1,
                                      align = "hv",
                                      greedy = TRUE) }
  
  # for the species that were sampled at fewer than four study sites
  # (ie. sugar pine), arrange site-specific correlograms in a single
  # row, leaving a blank space for the "CAPLES" plot (N/A for sugar pine)
  else {
    spline_plots = cowplot::plot_grid(plot_list[[1]],
                                      NULL,
                                      plot_list[[2]],
                                      plot_list[[3]],
                                      nrow = 1,
                                      ncol = 4,
                                      align = "hv",
                                      greedy = TRUE) }
  
  # return the faceted plot
  return(spline_plots)
  
}

# applying this function to each of the six spline_correl data.frames
# created above...
spline_correlograms_ABCOyr1 <- plot_spline_correlograms(spline_correl_data_ABCOyr1)
spline_correlograms_ABCOyr2 <- plot_spline_correlograms(spline_correl_data_ABCOyr2)
spline_correlograms_PIPJyr1 <- plot_spline_correlograms(spline_correl_data_PIPJyr1)
spline_correlograms_PIPJyr2 <- plot_spline_correlograms(spline_correl_data_PIPJyr2)
spline_correlograms_PILAyr1 <- plot_spline_correlograms(spline_correl_data_PILAyr1)
spline_correlograms_PILAyr2 <- plot_spline_correlograms(spline_correl_data_PILAyr2)


## lastly, arranging these individual species-year facets into one large 
## panel plot (representing all six species-years), and exporting this plot...

# stitching all six species-year facets together, and plotting them on
# top of a large white rectangle (to get rid of the faint grey lines that
# sometimes show up around the plots)...
spline_correlograms_ALL <- plot_grid(spline_correlograms_ABCOyr1,
                                     spline_correlograms_ABCOyr2,
                                     spline_correlograms_PIPJyr1,
                                     spline_correlograms_PIPJyr2,
                                     spline_correlograms_PILAyr1,
                                     spline_correlograms_PILAyr2,
                                     nrow = 6) +
  theme(plot.background = element_rect(fill = "white", color = NA))
spline_correlograms_ALL
# --> here, we can see that spatial autocorrelation is absent from
# model residuals across all study site, species, and year combinations
# (95% CIs encompass zero in every panel).

# adding SiteName labels to the top of the large panel plot (one per plot
# column)...

# first, writing a quick function to convert SiteNames into labels
# that can be added to the panel plot...
create_site_labels <- function(sitename) {
  ggdraw() + 
    draw_label(sitename, 
               fontface = "bold", 
               size = 11, 
               hjust = 0.26)
}

# then, using this function to create a row of SiteName labels...
site_labels <- plot_grid(create_site_labels(sitename = "AUGUST"),
                         create_site_labels(sitename = "CAPLES"),
                         create_site_labels(sitename = "CREEK"),
                         create_site_labels(sitename = "NORTH"),
                         ncol = 4)

# and, adding these SiteName labels to the large panel plot...
spline_correlograms_ALL_wsitenames <- plot_grid(site_labels,
                                                spline_correlograms_ALL,
                                                ncol = 1,
                                                align = "hv",
                                                rel_heights = c(0.02, 0.98))
spline_correlograms_ALL_wsitenames

# repeating this process, to add species-year labels to the side of the 
# large panel plot (one per plot row)...

# writing a function to create vertical labels for each species-year...
create_sppyr_labels <- function(sppyr) {
  ggdraw() +
    draw_label(sppyr,
               fontface = "bold",
               size = 11,
               angle = 270, 
               hjust = 0.44)
}

# using this function to create a column of species-year labels...
sppyr_labels <- plot_grid(create_sppyr_labels(sppyr = "white fir yr 1"),
                          create_sppyr_labels(sppyr = "white fir yr 2"),
                          create_sppyr_labels(sppyr = "yellow pine yr 1"),
                          create_sppyr_labels(sppyr = "yellow pine yr 2"),
                          create_sppyr_labels(sppyr = "sugar pine yr 1"),
                          create_sppyr_labels(sppyr = "sugar pine yr 2"),
                          nrow = 6)

# and, adding these species-year labels to the large panel plot; also
# adding a large white rectangle underneath the plot, to get rid
# of any faint grey lines that show up around the plots and labels...
spline_correlograms_ALL_wsitenamesANDsppyrs <- plot_grid(
  spline_correlograms_ALL_wsitenames,
  sppyr_labels,
  ncol = 2,
  align = "hv",
  rel_widths = c(0.98, 0.02)) +
  theme(plot.background = element_rect(fill = "white", color = NA))
spline_correlograms_ALL_wsitenamesANDsppyrs

# exporting this panel plot as both a .png and a .pdf file...
# ggsave(plot = spline_correlograms_ALL_wsitenamesANDsppyrs,
#        filename = "results/figures/spline_correlograms_panelplot.png",
#        width = 18,
#        height = 22,
#        units = "cm",
#        dpi = 1000)
# 
# ggsave(plot = spline_correlograms_ALL_wsitenamesANDsppyrs,
#        filename = "results/figures/spline_correlograms_panelplot.pdf",
#        width = 18, 
#        height = 22,
#        units = "cm",
#        dpi = 1000)




