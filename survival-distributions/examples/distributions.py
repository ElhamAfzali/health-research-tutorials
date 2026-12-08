"""Evaluate survival, density and hazard for the seven families in the appendix."""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import gammainc, gammaincc, gammaln
from scipy.stats import expon, fisk, gamma, lognorm, weibull_min

ROOT = Path(__file__).resolve().parents[1]


def from_scipy(dist, t):
    return dist.sf(t), dist.pdf(t), np.exp(dist.logpdf(t) - dist.logsf(t))


def gompertz(t, rate, slope):
    """rate is the initial hazard. The signed slope includes zero."""
    hazard = rate * np.exp(slope*t)
    cumhaz = rate*t if slope == 0 else rate*np.expm1(slope*t)/slope
    survival = np.exp(-cumhaz)
    return survival, hazard*survival, hazard


def generalized_gamma(t, mu, sigma, q):
    """Prentice form on t > 0. Use at moderate parameters as in this example."""
    if q == 0:
        return from_scipy(lognorm(s=sigma, scale=np.exp(mu)), t)
    b = 1/q**2
    z = (np.log(t) - mu)/sigma
    y = b*np.exp(q*z)
    # The transformation reverses direction for q < 0.
    survival = gammaincc(b, y) if q > 0 else gammainc(b, y)
    logdensity = np.log(abs(q)) - np.log(sigma*t) + b*np.log(y) - y - gammaln(b)
    return survival, np.exp(logdensity), np.exp(logdensity - np.log(survival))


def main():
    t = np.array([.25, 1., 2., 5., 10.])
    mu, sigma = np.log(2), .7
    cases = {
        "Exponential": from_scipy(expon(scale=2), t),  # rate = 0.5
        "Weibull": from_scipy(weibull_min(c=1.6, scale=2), t),
        "Gompertz": gompertz(t, .25, .15),
        "Gompertz_zero": gompertz(t, .25, 0),
        "Gompertz_negative": gompertz(t, .25, -.15),
        "Log-normal": from_scipy(lognorm(s=sigma, scale=2), t),
        "Log-logistic": from_scipy(fisk(c=1.6, scale=2), t),
        "Gamma": from_scipy(gamma(a=2.5, scale=1/1.1), t),  # rate = 1.1
        "Generalized_gamma": generalized_gamma(t, mu, sigma, .55),
        "Generalized_gamma_negative": generalized_gamma(t, mu, sigma, -.55),
        "Generalized_gamma_zero": generalized_gamma(t, mu, sigma, 0),
    }
    rows = []
    for label, (surv, density, hazard) in cases.items():
        assert np.all((surv >= 0) & (surv <= 1)) and np.all(np.diff(surv) <= 0)
        np.testing.assert_allclose(density, surv*hazard, rtol=1e-10)
        for time, s, f, h in zip(t, surv, density, hazard):
            rows.append({"model": label, "time": time, "survival": s, "density": f, "hazard": h})
    # Q = 1 gives Weibull, Q = sigma gives ordinary gamma.
    for actual, expected in [
        (generalized_gamma(t, mu, sigma, 1), from_scipy(weibull_min(c=1/sigma, scale=2), t)),
        (generalized_gamma(t, mu, sigma, sigma), from_scipy(gamma(a=1/sigma**2, scale=2*sigma**2), t)),
        (cases["Gompertz_zero"], from_scipy(expon(scale=4), t)),
    ]:
        np.testing.assert_allclose(actual, expected, rtol=1e-10)
    out = ROOT / "output" / "python"
    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(out / "families.csv", index=False)
    print(f"Evaluated {len(cases)} parameter settings on {len(t)} time points.")


if __name__ == "__main__":
    main()
