library(tidyverse)
# devtools::install_github("mkln/spiox")
library("spiox")

dat <- read_csv(
  file = "./data/CRC_clusters_neighborhoods_markers.csv",
  col_select = -1
)

# need to filter by a single patient and region and decide on a model structure
# within regions there look to be specific spots as well
