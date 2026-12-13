---
parent: chandra-j004215-410649
id: hubble-companion-test
title: How bright a companion could hide in the pre-outburst Hubble images?
kind: follow-up
author: '@amritaballurkar'
date: '2026-12-13'
summary: In two Hubble visits before the X-ray outburst, a steady F475W = 23 AB star would have stood out across the tested 1.5″ circle. Crowding, extinction and the uncertain X-ray position leave fainter companions possible.
evidence:
  - label: Hubble ACS/WFC
    value: July 28, 2022 and July 8, 2023 · 1,016 s each in F475W
  - label: Artificial stars at 23 AB
    value: All 1,500 placements per profile exceeded the observed peak in both visits
  - label: PHAST photometry
    value: 215 entries pass both optical quality cuts within 1.5″ · brightest F475W = 23.77 AB
plot:
  mode: timeseries
  x_label: Injected F475W magnitude (AB, fainter to the right)
  y_label: Trials exceeding the observed peak in both visits (%)
  series:
    - label: Measured stellar profile
      style: points
      color: '#0891b2'
      points:
        - [22.0, 100]
        - [22.5, 100]
        - [23.0, 100]
        - [23.25, 100]
        - [23.5, 100]
        - [24.0, 4.533]
    - label: Broader stellar profile
      style: points
      color: '#d97706'
      points:
        - [22.0, 100]
        - [22.5, 100]
        - [23.0, 100]
        - [23.25, 100]
        - [23.5, 92.267]
        - [24.0, 1.867]
reproduce:
  command: python3 findings/followups/chandra-j004215-410649/code/hubble-companion-test/audit.py --full
  files:
    - path: findings/followups/chandra-j004215-410649/code/hubble-companion-test/audit.py
      label: Registration, crowding and simulation checks
    - path: findings/followups/chandra-j004215-410649/code/hubble-companion-test/inject.py
      label: Rebuild the stellar profiles and simulate companions in the ACS images
    - path: findings/followups/chandra-j004215-410649/code/hubble-companion-test/products.csv
      label: Hubble image and catalog URLs with SHA-256 checksums
    - path: findings/followups/chandra-j004215-410649/code/hubble-companion-test/centroids.csv
      label: HRC-I centroid offsets for the registration and held-out tests
    - path: findings/followups/chandra-j004215-410649/code/hubble-companion-test/field.csv
      label: PHAST optical photometry within the test circle and blue comparison entries
    - path: findings/followups/chandra-j004215-410649/code/hubble-companion-test/brightness.csv
      label: Artificial star counts for both profiles at six magnitudes
    - path: findings/followups/chandra-j004215-410649/code/hubble-companion-test/comparisons.csv
      label: Observed brightnesses of 33 M31 candidates and results under five assumptions
  data_inputs: Hubble ACS/WFC F475W images and point catalogs, PHAST bricks 25 and 27, Chandra HRC-I centroids, CSC 2.1 and published PHAT photometry.
---

## What the Hubble images show

A steady, bright companion would be hard to hide near the X-ray position. Both [Hubble ACS](https://archive.stsci.edu/missions-and-data/hst/) visits preceded the October 2023 outburst, so they cannot tell us how bright the source was during the event.

I added artificial stars one at a time to the actual F475W images at 1,500 positions sampled uniformly in area within 1.5″. Each star had the same position and magnitude in both visits. I measured the stellar profile from 117 field stars in 2022 and 131 in 2023, then repeated the experiment with an extra 0.55 pixel Gaussian blur. The simulations include counting noise from the added star and retain the crowded background.

A trial passed if the filtered peak within 0.08″ of the added star in **each** visit exceeded the brightest filtered peak observed in **either** visit within 1.65″. At 23 AB all 1,500 trials passed for each profile. At 24 AB only 68 and 28 passed. This tests whether the star would have made the image brighter, even in a blend. It gives no formal completeness or confidence limit.

## Where I looked

I registered the three October HRC-I images against 51, 52 and 48 [Chandra Source Catalog 2.1](https://cxc.harvard.edu/csc2/about.html) sources, excluding the transient. Fitting translation, rotation and scale gave a mean shift of 0.94″ west and 0.17″ north from the original aperture center. The working position is approximately **10.56345°, +41.11355°** (ICRS).

The source was about 10.7′ off axis. In eight other visits I withheld each reference source in turn. Across 39 measurements of seven sources at 8–13′ off axis, the median positional residual was 0.91″ and the 90th percentile was 2.72″. The 1.5″ test circle has no calibrated confidence level.

In the deeper [PHAST catalog](https://archive.stsci.edu/hlsp/phast), six of 215 entries passing both optical quality cuts have F475W − F814W below +0.5 AB. All six are faint (F475W 25.59–26.97 AB). Of equal circles centered 3–8″ away on a 0.05″ grid, 27% contained at least six such entries. These overlapping comparisons illustrate crowding. No convincing counterpart emerges.

## Could a massive companion still be present?

Yes. I used the observed [PHAT photometry](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/215/9) of the 33 candidate high-mass X-ray binaries with zero flags in [Lazzarini et al., Table 4](https://arxiv.org/pdf/2010.07273). With the broader profile, 23 of 33 exceeded the peak threshold in at least 900 of 1,000 placements. Dimming each by one magnitude reduced that count to 16. Widening the radius to 3″ at the original brightness reduced it to nine because a brighter peak entered the 2023 comparison area.

These are optically selected candidates. The counts cannot give the probability of a massive companion. A fainter, obscured or variable donor remains possible. The host and compact object are still unidentified.

## Reproduce

Run the command above from the repository root with Python 3.12, NumPy 2.5.5, SciPy 1.18.1, pandas 3.1.2 and Astropy 8.0.3. It checks the Hubble product hashes and repeats the artificial-star simulations. Omit `--full` to refit the registration and check the results offline using the attached derived tables. The scripts start from reduced X-ray centroids and catalog selections.

For the centroids I used HRC-I PI 20–200 and iterative Gaussian weighting with width 0.8 × (1.8 + 0.097 θ²) arcsec for off-axis angle θ in arcminutes. References had more than 45 net counts, catalog error semimajor axis below 0.65″ and internal centroid error below 1.5″. I used the nearest PHAT match to each published optical designation and added −0.107 mag to convert F475W from Vega to AB. Two designations have multiple matches within 0.07″.

Analysis by @amritaballurkar with OpenAI Codex assistance.
