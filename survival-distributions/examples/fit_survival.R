# Run from any directory with Rscript. All durations are in hours.
suppressPackageStartupMessages(library(survival))
script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
root <- dirname(dirname(normalizePath(sub("^--file=", "", script_arg))))
out <- file.path(root, "output", "r")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

units <- read.csv(file.path(root, "data", "nist_units.csv"))
km <- survfit(Surv(hours, event) ~ 1, data = units)
write.csv(data.frame(hours = c(0, km$time), survival = c(1, km$surv)),
          file.path(out, "km.csv"), row.names = FALSE)

# survreg fits a location-scale model for log time. Map its parameters to
# the guide's notation before comparing estimates with Python.
survival_function <- function(name, location, dispersion) {
  switch(name,
    "Exponential" = function(t) pexp(t, rate = exp(-location), lower.tail = FALSE),
    "Weibull" = function(t) pweibull(t, shape = 1/dispersion, scale = exp(location),
                                     lower.tail = FALSE),
    "Log-normal" = function(t) plnorm(t, meanlog = location, sdlog = dispersion,
                                     lower.tail = FALSE),
    "Log-logistic" = function(t) plogis(log(t), location = location, scale = dispersion,
                                       lower.tail = FALSE))
}
guide_parameters <- function(name, location, dispersion) {
  switch(name, "Exponential" = c(rate = exp(-location)),
         "Weibull" = c(k = 1/dispersion, a = exp(location)),
         "Log-normal" = c(mu = location, sigma = dispersion),
         "Log-logistic" = c(k = 1/dispersion, a = exp(location)))
}

families <- c("Exponential" = "exponential", "Weibull" = "weibull",
              "Log-normal" = "lognormal", "Log-logistic" = "loglogistic")
horizons <- c(250, 500, 1000, 1500)
metrics <- list()
parameters <- list()
grid <- seq(0, 1500, length.out = 301)
colours <- c("#546377", "#006761", "#a44528", "#6a5294")
line_types <- c("dotted", "solid", "dashed", "dotdash")

png(file.path(out, "nist_survival.png"), width = 1550, height = 760, res = 200)
par(mar = c(4.1, 4.4, 0.8, 0.8), las = 1, bty = "l")
plot(grid, rep(1, length(grid)), type = "n", xlim = range(grid), ylim = c(0, 1),
     xlab = "Hours since test start", ylab = "Probability still operating")
rect(500, 0, 1500, 1, col = "#edf3f3", border = NA)
for (i in seq_along(families)) {
  name <- names(families)[i]
  fit <- survreg(Surv(hours, event) ~ 1, data = units, dist = unname(families[i]))
  location <- unname(coef(fit)[1])
  s <- survival_function(name, location, fit$scale)
  pars <- guide_parameters(name, location, fit$scale)
  parameters[[name]] <- data.frame(model = name, parameter = names(pars), value = unname(pars))
  row <- data.frame(model = name, loglik = as.numeric(logLik(fit)), aic = AIC(fit), bic = BIC(fit))
  row[paste0("s", horizons)] <- as.list(s(horizons))
  row$rmst500 <- integrate(s, 0, 500)$value
  row$rmst1500 <- integrate(s, 0, 1500)$value
  metrics[[name]] <- row
  lines(grid, s(grid), col = colours[i], lty = line_types[i], lwd = 2)
}
lines(c(0, km$time), c(1, km$surv), type = "s", lwd = 2)
points(500, tail(km$surv, 1), pch = 3)
abline(v = 500, lty = 2, col = "#69787e")
text(525, 0.94, "Extrapolation", pos = 4, cex = .8)
legend("topright", c(names(families), "Kaplan-Meier"), col = c(colours, "black"),
       lty = c(line_types, "solid"), lwd = 2, bty = "n", cex = .8)
invisible(dev.off())
results <- do.call(rbind, metrics)
write.csv(results, file.path(out, "models.csv"), row.names = FALSE)
write.csv(do.call(rbind, parameters), file.path(out, "parameters.csv"), row.names = FALSE)
print(results[, c("model", "aic", "bic", "s500", "s1500")], row.names = FALSE)

# Common-shape Weibull regression. design_b = 1 selects design B.
lab <- read.csv(file.path(root, "data", "simulated_units.csv"))
aft <- survreg(Surv(hours, event) ~ design_b, data = lab, dist = "weibull")
beta <- unname(coef(aft)["design_b"])
shape <- 1/aft$scale
beta_se <- sqrt(vcov(aft)["design_b", "design_b"])
ci <- exp(beta + c(-1, 1)*qnorm(.975)*beta_se)
scale_a <- exp(unname(coef(aft)[1]))
regression <- data.frame(units = nrow(lab), events = sum(lab$event), shape = shape,
                         scale_a = scale_a, scale_b = scale_a*exp(beta),
                         time_ratio = exp(beta), tr_lower = ci[1], tr_upper = ci[2],
                         hazard_ratio = exp(-shape*beta))
write.csv(regression, file.path(out, "regression.csv"), row.names = FALSE)
print(regression, row.names = FALSE)
