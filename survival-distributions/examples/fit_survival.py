"""Fit the public NIST example, then estimate a time ratio in simulated data."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from lifelines import (ExponentialFitter, KaplanMeierFitter, LogLogisticFitter,
                       LogNormalFitter, WeibullAFTFitter, WeibullFitter)
from scipy.integrate import quad
from scipy.stats import expon, fisk, lognorm, weibull_min

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "output" / "python"
HORIZONS = (250, 500, 1000, 1500)
LINES = {"Exponential": ("#546377", ":"), "Weibull": ("#006761", "-"),
         "Log-normal": ("#a44528", "--"), "Log-logistic": ("#6a5294", "-.")}


def distribution(name, model):
    """Translate native parameter names to SciPy survival functions and the guide's units."""
    if name == "Exponential":
        return expon(scale=model.lambda_), {"rate": 1 / model.lambda_}
    if name == "Weibull":
        return weibull_min(c=model.rho_, scale=model.lambda_), {"k": model.rho_, "a": model.lambda_}
    if name == "Log-normal":
        return lognorm(s=model.sigma_, scale=np.exp(model.mu_)), {"mu": model.mu_, "sigma": model.sigma_}
    if name == "Log-logistic":
        return fisk(c=model.beta_, scale=model.alpha_), {"k": model.beta_, "a": model.alpha_}
    raise ValueError(f"Unsupported family {name}")


def fit_nist():
    data = pd.read_csv(ROOT / "data" / "nist_units.csv")
    times, events = data["hours"], data["event"]
    km = KaplanMeierFitter().fit(times, events, label="Kaplan–Meier")
    # Use the empirical curve only within follow-up.
    km_times = sorted({0, *times})
    km_values = km.survival_function_at_times(km_times).to_numpy()
    pd.DataFrame({"hours": km_times, "survival": km_values}).to_csv(OUT / "km.csv", index=False)

    models = {"Exponential": ExponentialFitter(), "Weibull": WeibullFitter(),
              "Log-normal": LogNormalFitter(), "Log-logistic": LogLogisticFitter()}
    metrics, parameters = [], []
    fig, ax = plt.subplots(figsize=(7.2, 3.5), layout="constrained")
    ax.axvspan(500, 1500, color="#edf3f3", zorder=-3)
    grid = np.linspace(0, 1500, 301)
    for name, model in models.items():
        fitted = model.fit(times, events)
        dist, pars = distribution(name, fitted)
        loglik = fitted.log_likelihood_
        npar = len(pars)
        metrics.append({"model": name, "loglik": loglik, "aic": 2*npar - 2*loglik,
                        "bic": npar*np.log(len(data)) - 2*loglik,
                        **{f"s{t}": dist.sf(t) for t in HORIZONS},
                        "rmst500": quad(dist.sf, 0, 500)[0],
                        "rmst1500": quad(dist.sf, 0, 1500)[0]})
        parameters.extend({"model": name, "parameter": key, "value": value}
                          for key, value in pars.items())
        np.testing.assert_allclose(dist.sf(HORIZONS),
                                   fitted.survival_function_at_times(HORIZONS).values,
                                   rtol=2e-7, atol=1e-10)
        color, linestyle = LINES[name]
        ax.plot(grid, dist.sf(grid), color=color, linestyle=linestyle, label=name, linewidth=1.9)

    ax.step(km_times, km_values, where="post", label="Kaplan–Meier", color="#19252b", linewidth=2)
    ax.plot(500, km_values[-1], marker="+", color="#19252b", markersize=10)
    ax.axvline(500, color="#69787e", linewidth=0.8, linestyle="--")
    ax.text(525, .94, "Extrapolation", fontsize=9, color="#40575a")
    ax.set(xlim=(0, 1500), ylim=(0, 1.02), xlabel="Hours since test start",
           ylabel="Probability still operating")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(loc="upper right", fontsize=8, frameon=False, ncol=1)
    fig.savefig(OUT / "nist_survival.png", dpi=240)
    plt.close(fig)
    table = pd.DataFrame(metrics)
    table.to_csv(OUT / "models.csv", index=False)
    pd.DataFrame(parameters).to_csv(OUT / "parameters.csv", index=False)
    print(table[["model","aic","bic","s500","s1500"]].round(4).to_string(index=False))


def fit_two_designs():
    data = pd.read_csv(ROOT / "data" / "simulated_units.csv")
    fit = WeibullAFTFitter().fit(data, duration_col="hours", event_col="event",
                               formula="design_b", fit_options={"ftol": 1e-12})
    beta = fit.params_.loc["lambda_", "design_b"]      # coefficient on log time
    shape = np.exp(fit.params_.loc["rho_", "Intercept"])
    coefficient_ci = fit.confidence_intervals_.loc[("lambda_", "design_b")].to_numpy()
    scale_a = np.exp(fit.params_.loc["lambda_", "Intercept"])
    result = {"units": len(data), "events": data.event.sum(), "shape": shape,
              "scale_a": scale_a, "scale_b": scale_a*np.exp(beta),
              "time_ratio": np.exp(beta), "tr_lower": np.exp(coefficient_ci[0]),
              "tr_upper": np.exp(coefficient_ci[1]), "hazard_ratio": np.exp(-shape*beta)}
    pd.DataFrame([result]).to_csv(OUT / "regression.csv", index=False)
    print(f"Simulated design B vs A: time ratio {result['time_ratio']:.3f}, "
          f"hazard ratio {result['hazard_ratio']:.3f}")


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    fit_nist()
    fit_two_designs()
