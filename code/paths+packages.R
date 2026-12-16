# packages
# install.packages(c("terra", "sf", "tidyverse", "patchwork", "tigris", "circlize", "tidync"))
library(terra)
library(sf)
library(tidyverse)
library(patchwork)
library(tigris)
library(circlize)
library(tidync)
library(future)
library(future.apply)
library(exactextractr)

# path to folder with data (too big for git repo)
path_data <- file.path("C:/Users/s947z036/OneDrive - University of Kansas/Research/MoistureRecycling/")

## plotting controls
# ggplot theme
windowsFonts(Arial=windowsFont("TT Arial"))
theme_scz <- function(...){
  theme_bw(base_size=10, base_family="Arial") + 
    theme(
      text=element_text(color="black"),
      plot.title=element_text(size=rel(1)),
      axis.title=element_text(face="bold", size=rel(1)),
      axis.text=element_text(size=rel(1)),
      strip.text=element_text(size=rel(1)),
      legend.title=element_text(face="bold", size=rel(1)),
      legend.text=element_text(size=rel(1)),
      panel.grid=element_blank(),
      plot.margin=unit(c(1,1,1,1), "mm"),
      strip.background=element_blank())
}

theme_set(theme_scz())

## color palettes
# categorical color palette from https://sashat.me/2017/01/11/list-of-20-simple-distinct-colors/
col.cat.grn <- "#3cb44b"   # green
col.cat.yel <- "#ffe119"   # yellow
col.cat.org <- "#f58231"   # orange
col.cat.red <- "#e6194b"   # red
col.cat.blu <- "#0082c8"   # blue
col.gray <- "gray65"       # gray for annotation lines, etc

## function to redistribute from 0-1, removing any values below a threshold

redistribute_proportions <- function(x, threshold = 0.01, drop = FALSE) {
  # Optional: verify inputs are non-negative and roughly sum to 1
  if (any(x < 0, na.rm = TRUE)) stop("Values must be non-negative.")
  
  # Identify values meeting the threshold
  keep <- x >= threshold
  
  if (!any(keep, na.rm = TRUE)) {
    warning("No values meet or exceed the threshold, keeping original vector.")
    return(x)
  }
  
  if (drop) {
    # Return a shorter vector with sub-threshold elements removed
    x_filtered <- x[keep]
    return(x_filtered / sum(x_filtered))
  } else {
    # Keep original length/names, setting sub-threshold elements to 0
    x[!keep] <- 0
    return(x / sum(x))
  }
}
