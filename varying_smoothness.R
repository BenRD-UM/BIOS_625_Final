# A version of the analysis to try and allow for local smoothness to vary
# 21_A

library(tidyverse)
# devtools::install_github("mkln/spiox") maybe just pull from home
library("spiox")

dat <- read_csv(
  file = "./data/CRC_clusters_neighborhoods_markers.csv",
  col_select = -1
)

spot_id <- "21_A"

# markers specific to immune-cell identity, functional state, and tissue structure
markers_include <- c(
  "CD45 - hematopoietic cells:Cyc_4_ch_2",
  "CD3 - T cells:Cyc_16_ch_4",
  "CD4 - T helper cells:Cyc_6_ch_3",
  "CD8 - cytotoxic T cells:Cyc_3_ch_2",
  "FOXP3 - regulatory T cells:Cyc_2_ch_3",
  "CD68 - macrophages:Cyc_18_ch_4",
  "CD163 - macrophages:Cyc_17_ch_3",
  "CD15 - granulocytes:Cyc_14_ch_2",
  "CD20 - B cells:Cyc_8_ch_3",

  "Ki67 - proliferation:Cyc_5_ch_4",
  "Granzyme B - cytotoxicity:Cyc_13_ch_2",
  "PD-1 - checkpoint:Cyc_12_ch_4",
  "PD-L1 - checkpoint:Cyc_5_ch_3",
  "ICOS - costimulator:Cyc_14_ch_4",

  "Cytokeratin - epithelia:Cyc_10_ch_2",
  "Vimentin - cytoplasm:Cyc_8_ch_2",
  "aSMA - smooth muscle:Cyc_11_ch_2",
  "CD31 - vasculature:Cyc_19_ch_3"
)

dat_subset <- dat[, -c(78:ncol(dat))] |>
  filter(spots == spot_id) |>
  select(
    all_of(markers_include),
    -spots,
    `Y:Y`,
    `X:X`
  )

Y <- dat_subset |>
  select(-c(`Y:Y`, `X:X`, ))
Y <- log1p(Y) |> as.matrix()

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
  paste0("./data/", spot_id, "_varying_smoothness_model_inputs.rds")
)

# define seeds and different starting thetas
q <- ncol(Y)
initial_values <- list(
  c(phi = 5, nu = 0.5, alpha = 0.05),
  c(phi = 10, nu = 0.6, alpha = 0.15),
  c(phi = 30, nu = 0.8, alpha = 0.50)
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
    iter = 5000,
    print_every = 500,
    starting = list(Theta = theta_start),
    opts = list(
      update_Theta = c(1L, 1L, 1L) # allowing local spatial smoothness to vary in the kernel
    )
  )

  fits[[i]] <- fit
}

saveRDS(
  fits,
  file = paste0("./data/", spot_id, "_varying_smoothness_chains.rds")
)
