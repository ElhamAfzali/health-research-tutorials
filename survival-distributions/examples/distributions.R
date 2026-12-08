# Match the Python parameter settings using R's distribution functions.
suppressPackageStartupMessages(library(flexsurv))
script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
root <- dirname(dirname(normalizePath(sub("^--file=", "", script_arg))))
out <- file.path(root, "output", "r")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

times <- c(.25, 1, 2, 5, 10)
mu <- log(2)
sigma <- .7
evaluate <- function(label, probability, density, ...) {
  s <- probability(times, ..., lower.tail = FALSE)
  f <- density(times, ...)
  stopifnot(all(s >= 0 & s <= 1), all(diff(s) <= 0))
  data.frame(model = label, time = times, survival = s, density = f, hazard = f/s)
}

rows <- rbind(
  evaluate("Exponential", pexp, dexp, rate = .5),
  evaluate("Weibull", pweibull, dweibull, shape = 1.6, scale = 2),
  evaluate("Gompertz", pgompertz, dgompertz, shape = .15, rate = .25),
  evaluate("Gompertz_zero", pgompertz, dgompertz, shape = 0, rate = .25),
  evaluate("Gompertz_negative", pgompertz, dgompertz, shape = -.15, rate = .25),
  evaluate("Log-normal", plnorm, dlnorm, meanlog = mu, sdlog = sigma),
  evaluate("Log-logistic", pllogis, dllogis, shape = 1.6, scale = 2),
  evaluate("Gamma", pgamma, dgamma, shape = 2.5, rate = 1.1),
  evaluate("Generalized_gamma", pgengamma, dgengamma, mu = mu, sigma = sigma, Q = .55),
  evaluate("Generalized_gamma_negative", pgengamma, dgengamma, mu = mu, sigma = sigma, Q = -.55),
  evaluate("Generalized_gamma_zero", pgengamma, dgengamma, mu = mu, sigma = sigma, Q = 0)
)
write.csv(rows, file.path(out, "families.csv"), row.names = FALSE)
cat(nrow(rows), "family/time combinations written.\n")
