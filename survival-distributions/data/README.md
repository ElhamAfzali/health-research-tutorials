# Teaching datasets

## NIST equipment test

The NIST/SEMATECH e-Handbook generated 20 Weibull lifetimes using shape 1.5 and scale 500 hours. It reports ten failures rounded to the nearest hour and ten units still operating at the administrative cutoff of 500 hours. [Generating design, section 8.2.2.1](https://www.itl.nist.gov/div898/handbook/apr/section2/apr221.htm). [Grouped observations and maximum likelihood benchmark, section 8.4.1.3](https://www.itl.nist.gov/div898/handbook/apr/section4/apr413.htm).

`nist_units.csv` expands the published frequencies to one row per unit. `hours` is the failure time or last observation time in hours. The event indicator equals one minus NIST's Censored indicator. Here 1 means observed failure and 0 means right censored. The fitted likelihood uses the reported hours as exact event times, matching the handbook example. NIST permits copying or distribution of unmarked public information with credit. This CSV contains restructured numerical values and is attributed to the NIST/SEMATECH e-Handbook. [NIST terms](https://www.nist.gov/copyrights-disclaimers).

## Two equipment designs

`simulated_units.csv` was generated for this tutorial. The shared Weibull shape is 1.6. The scale is 500 hours for design A and 650 for design B. The independent censoring limit is uniform from 250 to 850 hours. `hours` is the smaller of this limit and the event time. `event` is 1 for an observed failure and 0 for censoring. `design_b` is 0 for A and 1 for B. There are 300 units per design, and the data generator uses Python's standard-library pseudorandom generator with seed 417. [Generator](../examples/simulate.py).
