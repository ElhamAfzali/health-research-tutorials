# Survival distributions in practice

This tutorial is for clinicians, health researchers and students who are new to survival analysis. Imagine seven of ten patients are still headache-free when follow-up ends at day 30. What evidence would you want before quoting a percentage at day 90?

Start with pages 2–5. You can follow those examples using counts, percentages and graphs. The **Appendix begins on page 16 and is optional advanced reading**. It uses algebra and calculus to show where the formulas come from.

The calculations use a public equipment test. Ten of twenty units still work when the test ends at 500 hours. If you start with 100 new units like these, how many will last 1,500 hours?

The fitted Weibull predicts about **1 in 100**. The fitted log-normal predicts about **12 in 100**. Both put survival close to 50% at the test cutoff. Follow the twenty records from observed failures to those two forecasts, then reproduce them in either language. [NIST equipment data](https://www.itl.nist.gov/div898/handbook/apr/section4/apr413.htm)

[Read the full tutorial (25 pages)](output/pdf/survival-distributions.pdf) · [R example](examples/fit_survival.R) · [Python example](examples/fit_survival.py)

![Observed survival stops at 500 hours with half the units still running. The Weibull and log-normal lines extend to 1,500 hours, where they predict 0.9% and 11.6% still operating.](output/figures/survival-forecast.png)

## Find your question

| What do you want to understand? | Full tutorial |
| --- | --- |
| What does a censored record tell me, and how do I turn a rate into a probability? | Pages 2–3 |
| Why do the forecasts differ and how many operating hours are at stake? | Pages 4–5 |
| Which distributions and tail assumptions should I consider? | Pages 6–8 |
| How do I compare fits and reproduce the estimates in R or Python? | Pages 9–10 |
| What do hazard ratios, time ratios and competing risks mean? | Pages 11–13 |
| Can I practise these ideas? | Exercises and answers on pages 14–15 |
| Where can I look up a mathematical proof? | Appendix contents on page 16, advanced derivations on pages 17–23 |
| Where are the sources and one-page formula sheet? | Pages 24–25 |

## Run a worked example

Commands below run from the folder containing this README. Both languages read the same input files. The first script in each language fits Kaplan–Meier, exponential, Weibull, log-normal and log-logistic curves to the NIST example. It then fits a shared-shape Weibull accelerated failure time model to the simulated design experiment. The second script evaluates survival, density and hazard at fixed times for all seven distribution families in the guide.

**R.** Install the two packages once if needed. The fitting example requires only `survival`.

~~~r
install.packages(c("survival", "flexsurv"), repos = "https://cloud.r-project.org")
~~~

~~~sh
Rscript --vanilla examples/fit_survival.R
Rscript --vanilla examples/distributions.R
~~~

**Python.** These commands set up a local environment on macOS or Linux. On Windows, activate it with `.venv\Scripts\activate`.

~~~sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python examples/fit_survival.py
python examples/distributions.py
~~~

The fitting scripts write `models.csv`, `parameters.csv`, `km.csv`, `regression.csv` and a plot to [the R results](output/r/) or [the Python results](output/python/). The four fitted public-data models use an identical set of 20 observations. `s500` is estimated survival at 500 hours. `rmst1500` is expected time operating during the first 1,500 hours. The distributions scripts write `families.csv` with the fixed-parameter calculations.

**Check the two implementations.** After running both sets of scripts, compare their outputs.

~~~sh
python examples/check_results.py
~~~

The check compares keyed rows, with tight tolerances for analytic functions and allowance for optimization error in fitted estimates. It also checks the hand-calculated exponential rate, Kaplan–Meier landmarks and the public NIST Weibull benchmark. In R, `survreg`'s Weibull `scale` is 1/k and its intercept is log(a). In Python, `WeibullFitter.rho_` is k and `lambda_` is the time scale a. ExponentialFitter's `lambda_` is a time scale as well, so its reciprocal is the rate.

## Data and reproducibility

[Data descriptions and attribution](data/README.md) document both CSVs, coding and units. They are included so either implementation can run offline once the packages are installed. Both examples use simulated operating times. NIST published the first example. The second uses a fixed seed and independent censoring. To recreate it exactly, run `python examples/simulate.py`. The CSV is rounded to eight decimal places in hours. No random draws are made when fitting.

The recorded runs used R 4.5.2 with survival 3.8-6 and flexsurv 2.3.2, and Python 3.12.4 with lifelines 0.30.3, NumPy 2.5.5, SciPy 1.18.1, pandas 2.3.3 and Matplotlib 3.11.2. The dependency file gives compatible version ranges.

The PDF uses Source Serif 4 and Source Sans 3. The accompanying [font licenses](third-party-licenses/) give the terms for these typefaces.
