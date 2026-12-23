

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

# writing a function that plots spline-based correlograms for each
# study site within each species-year, and then arranges these correlograms
# into a single row of plots per species-year (for further use below)...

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





















