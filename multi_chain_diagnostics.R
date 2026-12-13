# Model diagnostics and interpretation

library(bayesplot)
# Diagnose one protein initially
j <- 1L
marker <- if (is.null(colnames(Y))) {
  paste("Outcome", j)
} else {
  colnames(Y)[j]
}
Theta <- fits[[j]]$Theta
Beta <- fits[[j]]$Beta
Sigma <- fits[[j]]$Sigma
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
n_iter <- dim(fits[[1]]$Theta)[3]
burnin <- 400
keep <- seq.int(burnin + 1L, n_iter)
variables <- c("phi", "alpha", "beta_1", "sigma_jj")
# Required ordering: iterations x chains x variables
draws <- array(
  NA_real_,
  dim = c(length(keep), length(fits), length(variables)),
  dimnames = list(
    iteration = as.character(keep),
    chain = paste0("chain", seq_along(fits)),
    variable = variables
  )
)
for (ch in seq_along(fits)) {
  f <- fits[[ch]]
  draws[, ch, "phi"] <- f$Theta[1, j, keep]
  draws[, ch, "alpha"] <- f$Theta[3, j, keep]
  draws[, ch, "beta_1"] <- f$Beta[1, j, keep]
  draws[, ch, "sigma_jj"] <- f$Sigma[j, j, keep]
}
draws <- posterior::as_draws_array(draws)
posterior::summarise_draws(draws)
# we have pretty good rhats after 100o iterations
# not great for alpha 1.23
bayesplot::mcmc_trace(
  draws,
  pars = c("phi", "alpha", "beta_1", "sigma_jj")
)
