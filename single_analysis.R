library(tidyr)
# devtools::install_github("mkln/spiox")
library("spiox")

dat <- read_csv(
  file = "./data/CRC_clusters_neighborhoods_markers.csv",
  col_select = -1
)

# need to filter by a single patient and region and decide on a model structure
# within regions there look to be specific spots as well

image_counts <- aggregate(
  list(n_cells = rep(1L, nrow(dat))),
  by = dat[c("patients", "spots")],
  FUN = sum
)

print(image_counts) # here we can get an idea for the number of cells for each patient across all of the locations imaged

# we can also see the neighborhood names, all of these images are tissue microarrays
# which came from the advanced tumor front of multiple patients wiht color-rectal cancer
# TMA_AB == B indicates a copy paraffin block

# There are two main groups in this study:
# those with a chron's like reaction
# those with a diffuse inflammatory infiltration
# We can compare conclusions to figure 3

# I will start by picking 1 patient from each group and comparing their spatial
# characteristics

# determine markers of interest and log transform later
# commeneted out for the moment while I test the trial run
marker_cols <- c(
  "CD44 - stroma:Cyc_2_ch_2",
  "FOXP3 - regulatory T cells:Cyc_2_ch_3",
  # "CD8 - cytotoxic T cells:Cyc_3_ch_2",
  # "CD45 - hematopoietic cells:Cyc_4_ch_2",
  # "HLA-DR - MHC-II:Cyc_5_ch_2",
  # "PD-L1 - checkpoint:Cyc_5_ch_3",
  # "Ki67 - proliferation:Cyc_5_ch_4",
  # "CD4 - T helper cells:Cyc_6_ch_3",
  # "CD2 - T cells:Cyc_7_ch_4",
  # "Vimentin - cytoplasm:Cyc_8_ch_2",
  # "CD20 - B cells:Cyc_8_ch_3",
  # "Cytokeratin - epithelia:Cyc_10_ch_2",
  # "CD11b - macrophages:Cyc_10_ch_3",
  # "CD11c - DCs:Cyc_12_ch_3",
  # "PD-1 - checkpoint:Cyc_12_ch_4",
  # "Granzyme B - cytotoxicity:Cyc_13_ch_2",
  # "CD68 - macrophages:Cyc_18_ch_4",
  "CD31 - vasculature:Cyc_19_ch_3"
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

# it would be interesting if we could use this as a training step to see if looking
# at the spatial relationship of key factors can we predict a chron's or DII reaction

# Patient 11 is our Chron's group
# restricted to the original TMA block
# We also need to split each patient by region, as the different regions are distinct
# TMA cores, so the coordinate systems are disjoint
dat_11 <- dat[, -c(78:ncol(dat))] |>
  filter(patients == 11) |>
  filter(TMA_AB == "A") |>
  select(-all_of(non_marker_cols), `Y:Y`, `X:X`, spots) |>
  group_split(spots, .keep = FALSE)


# Patient 2 is our DII group
dat_2 <- dat[, -c(78:ncol(dat))] |>
  filter(patients == 2) |>
  filter(TMA_AB == "A") |>
  select(-all_of(non_marker_cols), `Y:Y`, `X:X`, spots) |>
  group_split(spots, .keep = FALSE)


## Let's just test out the model structure ----

test <- dat_11[[1]]

Y <- test |>
  select(-c(`Y:Y`, `X:X`, ))
Y <- log1p(Y) |> as.matrix()

# may need to consider the coords a little more but I think the prerprocessing should
# mean that I can just use them as is
coords <- test |>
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

set.seed(123)

# test run
q <- ncol(Y)

Theta_start <- rbind(
  phi = rep(10, q),
  nu = rep(0.5, q), # exponential assumption, this stays fixed if we don't update nu
  alpha = rep(0.1, q)
)

fit_pilot <- spiox(
  Y = Y,
  X = X,
  coords = coords,
  m = 15,
  method = "response",
  fit = "mcmc",
  iter = 1000,
  print_every = 100,
  starting = list(Theta = Theta_start),
  opts = list(
    update_Theta = c(1L, 1L, 1L) # this is where you can specify what aspects of theta you want to be update able, so smoothness and the like
  )
)


# Choose an outcome
j <- 3L

marker <- if (is.null(colnames(Y))) {
  paste("Outcome", j)
} else {
  colnames(Y)[j]
}

Theta <- fit_pilot$Theta
Beta <- fit_pilot$Beta
Sigma <- fit_pilot$Sigma

traceplot_one <- function(samples, label, burnin = 0L) {
  plot(
    seq_along(samples),
    samples,
    type = "l",
    xlab = "MCMC iteration",
    ylab = label,
    main = paste(marker, label, sep = "\n")
  )

  if (burnin > 0L) {
    abline(v = burnin, lty = 2)
  }
}

# Plot the entire chain, including its initial transient
par(mfrow = c(2, 3))

traceplot_one(Theta[1, j, ], "phi: spatial decay")
traceplot_one(Theta[2, j, ], "nu: smoothness")
traceplot_one(Theta[3, j, ], "alpha: nugget fraction")
traceplot_one(Beta[1, j, ], "First regression coefficient")
traceplot_one(Sigma[j, j, ], "Sigma diagonal")


## Parameters to think about for full model

# m is the vecchia neiighbor size used to construct directed acyclic graphs
#   - 15 is the default but going larger can be better for picking up longer-scale processes
#   - could do a sensitivity analysis between m = 15 and 20
# what is a reasonable number of iterations for the mcmc to converge
#   - need to run one full convergence model
#   - probably don't need to keep all of the markers, like the nucelic markers are
#     useful for segmentation but what do they provide in the analysis (I think nothing)
# For the starting option I should use the better theta_start estimates than the
# default auto
#
# The number of threads to use defaults to the max
# the other opts options include update_Theta which defaults to holding smoothness
# constant
#
# For Theta
# - phi: is the spatial decay parameter. Higher means spatial correlation between proteins fades quickly
# - nu: controls local smoothness. Larger is smoother. Nu = 0.5 is special for the matern correlation and means it is distributed exponentially
# - alpha: The variance ascribed to the nugget. Represents variation that is not spatially correlated between distinct locations
#           this is a good one for interpretation, near 0 indicates most of the variance is described by the spatial component.
#           it is kind of a catch all for other variation in the model.
#
# one thing to note is that phi and nu can be hard to estimate at separately at the
# same time, so it can be useful to fix nu = 0.5 which is the models defaults but
# then you assume that there is underlying exponential spatial correlation for every marker.
# This is not a horrible assumption and can be a good place to start.

fit_response <- spiox(
  Y = Y,
  X = X,
  coords = coords,
  m = 15,
  method = "response",
  fit = "mcmc",
  iter = 10000,
  print_every = 1000,
  starting = ,
  opts = NULL
)
