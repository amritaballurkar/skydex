---
parent: chandra-j004215-410649
id: september-baseline
title: How much steady X-ray emission could have been hidden before the October outburst?
kind: follow-up
author: '@amritaballurkar'
date: '2026-12-13'
summary: The September 2023 count rate was below 0.87% of the October 2 rate in the original aperture under a one-sided 95% Bayesian bound. The bound ranges from 0.59% to 1.74% across aperture,
  centering and background tests.
evidence:
- label: Chandra HRC-I
  value: September 14 and 18 vs October 2, 2023
- label: Original 13″ aperture
  value: 180 events vs 185.4 expected in September, 1,641 vs 86.8 on October 2
- label: Rate contrast
  value: About 115-fold lower bound at 95% credibility, conditional on comparable throughput
plot:
  mode: timeseries
  x_label: Aperture radius (arcsec)
  y_label: 95% upper bound on September / October 2 count rate (%)
  series:
  - label: Original position
    style: points
    color: '#0891b2'
    points:
    - - 6.5
      - 0.913
    - - 10.0
      - 0.835
    - - 13.0
      - 0.87
    - - 16.0
      - 1.106
    - - 20.0
      - 1.578
  - label: Registered position
    style: points
    color: '#d97706'
    points:
    - - 6.5
      - 0.948
    - - 10.0
      - 0.851
    - - 13.0
      - 0.81
    - - 16.0
      - 1.276
    - - 20.0
      - 1.736
reproduce:
  command: python3 findings/followups/chandra-j004215-410649/code/september-baseline/ratio.py
  files:
  - path: findings/followups/chandra-j004215-410649/code/september-baseline/ratio.py
    label: Aperture extraction and posterior calculation
  - path: findings/followups/chandra-j004215-410649/code/september-baseline/inputs.csv
    label: Chandra event URLs and SHA-256
  - path: findings/followups/chandra-j004215-410649/code/september-baseline/bounds.csv
    label: Counts and bounds for all 14 tests
  data_inputs: Three public NASA/CXC Chandra HRC-I Level 2 event files from HEASARC.
---

## Findings

How much of the October signal could a steady neighbor explain? I used the same three observations as the original comparison, then varied the aperture, center and background scaling. The two September visits together give 19.74 ks of exposure. The October 2 visit gives 9.85 ks. This is a reanalysis of existing photons.

In the original 13″ circle, the one-sided 95% upper credible bound on the September to October 2 source count-rate ratio is **0.87%**. A constant unresolved source in the aperture could contribute at most the whole September source rate, assuming comparable throughput. Equivalently, the 95% lower bound on the rate increase is about 115-fold under this model. The actual outburst peak and start date are unknown.

### Sensitivity to the extraction

I used HRC-I PI channels 20–200 and a 26–39″ annulus. At the original center (10.5638°, +41.1135°), September gave 180 events in the circle and 927 in the annulus. October 2 gave 1,641 and 434. The nominal annulus scaling is 0.2.

The plot shows the bounds with geometric background scaling at the original position and the working position from the earlier Hubble follow-up (10.56345°, +41.11355°). Changing the radius from 6.5″ to 20″ gives upper bounds between 0.81% and 1.74% across both centers, including the intermediate radii. At 13″ I also multiplied the background scaling by 0.9 and 1.1. Including these checks expands the range to 0.59–1.74%. This describes sensitivity to analysis choices. Each bound is conditional on its own assumptions.

### Calculation and limits

For each epoch I modeled the aperture and annulus counts as independent Poisson variables with means s + b and b / α, where s is the expected source count, b is the expected background in the aperture and α is the area scaling. I used separate flat priors on nonnegative s and b, pooled the two September visits and marginalized over background. The script sums over possible allocations of the aperture counts to source and background. It computes the ratio distribution from the resulting gamma mixtures with exposure times included.

These are aperture count rates. The calculation assumes stable sensitivity, comparable enclosed fractions and representative local background. It omits exposure-map corrections, absorption changes, selection effects and calibration uncertainty. The test limits a steady blend. Another variable object could still contribute. The data do not identify the compact object or establish membership in M31.

### Reproduce

Run `python3 findings/followups/chandra-j004215-410649/code/september-baseline/ratio.py` with NumPy, SciPy and Astropy. The script checks the hashes, reprojects both centers and prints bounds.csv. Use `--raw DIR` for local copies of the original compressed files. I used OpenAI Codex for analysis and drafting.
