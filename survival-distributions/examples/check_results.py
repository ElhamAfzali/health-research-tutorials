"""Run after both languages' examples. Check published, analytic and shared results."""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def table(language, filename, key):
    data = pd.read_csv(ROOT / "output" / language / filename)
    return data.set_index(key).sort_index() if key else data


def main():
    # Different optimizers and numerical integration defaults can round estimates differently.
    for name, key, rtol, atol in [
        ("families.csv", ["model", "time"], 1e-9, 1e-11),
        ("km.csv", ["hours"], 1e-12, 1e-12),
        ("models.csv", ["model"], 2e-4, 2e-6),
        ("parameters.csv", ["model", "parameter"], 2e-4, 2e-6),
        ("regression.csv", None, 2e-4, 2e-6),
    ]:
        left, right = table("python", name, key), table("r", name, key)
        pd.testing.assert_index_equal(left.index, right.index)
        pd.testing.assert_index_equal(left.columns, right.columns)
        np.testing.assert_allclose(left, right, rtol=rtol, atol=atol, err_msg=name)

    pars = table("python", "parameters.csv", ["model", "parameter"])["value"]
    np.testing.assert_allclose([pars["Weibull", "k"], pars["Weibull", "a"]],
                               [1.7208, 606.5280], rtol=1e-4)
    data = pd.read_csv(ROOT / "data" / "nist_units.csv")
    assert len(data) == 20 and data.event.sum() == 10
    np.testing.assert_allclose(pars["Exponential", "rate"], data.event.sum()/data.hours.sum(),
                               rtol=1e-6)
    km = table("r", "km.csv", ["hours"]).survival
    np.testing.assert_allclose([km.loc[54], km.loc[500]], [.95, .50])
    print("Passed: matched R/Python estimates, NIST Weibull benchmark, exposure-rate MLE and KM landmarks.")


if __name__ == "__main__":
    main()
