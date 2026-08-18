# Define vector of package names
packages <- c(
  "dplyr", "tidyverse", "stringr", "lubridate", "forcats", "fastDummies", "janitor", # data wrangling
  "naniar", # missing data exploration
  "psych", "ltm", "lavaan", "survival", "survminer", # statistical analysis
  "ggplot2", "RColorBrewer", "patchwork", "scales", # visualisation
  "summarytools", "htmlTable", "officer", "gtsummary", "flextable", # descriptive stats
  "beepr" # play sounds when scripts finish running
)

# Load packages
for (package in packages) {
  if (!require(package, character.only = TRUE)) {
    install.packages(package)
    library(package, character.only = TRUE)
  } else {
    library(package, character.only = TRUE)
  }
}

rm(packages, package)

