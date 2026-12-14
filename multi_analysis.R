.libPaths(c("~/R/x86_64-pc-linux-gnu-library/4.6", .libPaths()))
# The input should be spot from the bash script, so I can send out multiple
# jobs to different nodes.
# Spots to dat_subset:
# 21_A
# 22_A
# 3_A
# 4_A

# takes in two arguments the spot to run the models for and the directory to save
# the output to
args <- commandArgs(trailingOnly = TRUE)
spot_id <- args[1]
output_fp <- args[2]
full_path <- file.path(output_fp, paste0(spot_id, "_model_fits.rds"))
target_dir <- dirname(full_path)

if (!dir.exists(target_dir)) {
  stop("Target directory does not exist: ", target_dir)
}

library(tidyverse)
# devtools::install_github("mkln/spiox") maybe just pull from home
library("spiox")

dat <- read_csv(
  file = "./data/CRC_clusters_neighborhoods_markers.csv", # need to also be able to read in the data
  col_select = -1
)

non_marker_cols <- c(
  "CellID",
  "ClusterID",
  "EventID",
  "File Name",
  "Region",
  "TMA_AB",
  "TMA_12",
  "Index in File",
  "groups",
  "patients",
  "cell_id:cell_id",
  "tile_nr:tile_nr",
  "X_withinTile:X_withinTile",
  "Y_withinTile:Y_withinTile",
  "Z:Z",
  "size:size"
) # and 78:end

markers_exclude <- c(
  "HOECHST1:Cyc_1_ch_1",
  "DRAQ5:Cyc_23_ch_4",
  "Collagen IV - bas. memb.:Cyc_12_ch_2"
)

dat_subset <- dat[, -c(78:ncol(dat))] |>
  filter(spots == spot_id) |>
  filter(TMA_AB == "A") |>
  select(
    -all_of(non_marker_cols),
    -all_of(markers_exclude),
    -spots,
    `Y:Y`,
    `X:X`
  )

Y <- dat_subset |>
  select(-c(`Y:Y`, `X:X`, ))
Y <- log1p(Y) |> as.matrix()

# may need to consider the coords a little more but I think the prerprocessing should
# mean that I can just use them as is
coords <- dat_subset |>
  select(`X:X`, `Y:Y`) |>
  as.matrix()

# move the coordinates to an origin and scale by max size
# puts everything on a 0 to 1 scale
coords <- sweep(
  coords,
  2,
  apply(coords, 2, min),
  FUN = "-"
)

distance_scale <- max(coords)

coords <- coords / distance_scale
colnames(coords) <- c("x", "y")

X <- matrix(
  1,
  nrow = nrow(Y),
  ncol = 1,
  dimnames = list(NULL, "(Intercept)")
)

# X is just a vector of 1's so we don't really need it
saveRDS(
  list("Y" = Y, "coords" = coords),
  paste0("./data/", spot_id, "_model_inputs.rds")
)

# define seeds and different starting thetas
# just for loop the chains because they don't take that long and parallelizing would
# take me longer to figure out
q <- ncol(Y)
initial_values <- list(
  c(phi = 5, nu = 0.5, alpha = 0.05),
  c(phi = 10, nu = 0.5, alpha = 0.15),
  c(phi = 30, nu = 0.5, alpha = 0.50)
)

fits <- vector("list", length(initial_values))

mod_list <- vector("list", length(initial_values))
for (i in seq_along(fits)) {
  set.seed(123 + i)

  theta_start <- matrix(
    initial_values[[i]],
    nrow = 3,
    ncol = q,
    dimnames = list(c("phi", "nu", "alpha"), colnames(Y))
  )

  fit <- spiox(
    Y = Y,
    X = X,
    coords = coords,
    m = 20,
    method = "response",
    fit = "mcmc",
    iter = 1500,
    print_every = 100,
    starting = list(Theta = theta_start),
    opts = list(
      update_Theta = c(1L, 0L, 1L) # just explicitly writing the default
    )
  )

  fits[[i]] <- fit
}

# write to home location but in case that fails write to scratch
fallback_path <- paste0(
  "/scratch/biostat625f26_class_root/biostat625f26_class/benjad/",
  args[1]
)

tryCatch(
  {
    saveRDS(fits, file = full_path)
  },
  error = function(e) {
    message(
      "Could not save to ",
      full_path,
      ": ",
      conditionMessage(e),
      "\nTrying fallback: ",
      fallback_path
    )
    saveRDS(fits, file = fallback_path)
  }
)
