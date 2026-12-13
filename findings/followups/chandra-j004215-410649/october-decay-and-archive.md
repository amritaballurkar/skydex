---
parent: chandra-j004215-410649
id: october-decay-and-archive
title: October fading and a search for earlier outbursts in 44 XMM-Newton visits
kind: follow-up
author: '@amritaballurkar'
date: '2026-12-13'
summary: Chandra's net aperture rate fell 38.7% in 22 days. No earlier outburst stood out in 131 XMM-Newton images from 2000–2016. A timing search found no secure pulsations. The compact object remains unidentified.
evidence:
  - label: October 2023 decline
    value: 38.7% over 22.14 days (±2.6 percentage points)
  - label: XMM-Newton archive
    value: 3,143 events vs 3,208 expected across 44 visits
  - label: Timing
    value: No significant period in the 0.05–2 Hz search
plot:
  mode: timeseries
  x_label: Days since the October 2 Chandra visit
  y_label: Net aperture counts per ks
  series:
    - label: HRC-I · October 2023
      style: points
      color: '#0891b2'
      points:
        - [0.0, 157.750816, 4.133368]
        - [4.514479, 143.232766, 3.957722]
        - [22.138461, 96.711300, 3.306904]
reproduce:
  command: python3 findings/followups/chandra-j004215-410649/code/october-decay-and-archive/audit.py --full
  files:
    - path: findings/followups/chandra-j004215-410649/code/october-decay-and-archive/audit.py
      label: Decay fits, XMM-Newton apertures and illustrative luminosity
    - path: findings/followups/chandra-j004215-410649/code/october-decay-and-archive/xmm.csv
      label: Camera measurements and checksums for each image and exposure map
    - path: findings/followups/chandra-j004215-410649/code/october-decay-and-archive/pulse.py
      label: Within-visit variability and orbital timing search
    - path: findings/followups/chandra-j004215-410649/code/october-decay-and-archive/chandra.csv
      label: Chandra event, dead-time and orbit products with checksums
  data_inputs: Public Chandra HRC-I event lists, XMM-Newton EPIC pipeline images and exposure maps, parent photometry and NASA PIMMS 4.15a.
---

## October decline

The three HRC-I visits in the original finding recorded 157.8, 143.2 and 96.7 net counts per kilosecond on October 2, 7 and 25. The rate fell 38.7% over 22.14 days, with a counting uncertainty of 2.6 percentage points. The plot shows one standard deviation from counting statistics. Aperture losses and off-axis response remain uncorrected.

An exponential fit gives an e-folding time of 45.2 ± 3.9 days (counting errors only). A straight line fits too. With just three measurements, each fit has one degree of freedom. The peak date and full duration remain unknown.

## Earlier XMM-Newton coverage

At the original position I checked 131 usable [EPIC camera images](https://heasarc.gsfc.nasa.gov/docs/xmm/hera_guide/node25.html) from 44 visits between June 2000 and February 2016. For each 0.2–12 keV image I counted events within 14 arcsec and estimated background from a 23–39 arcsec annulus scaled by the ratio of summed exposures.

The apertures contained 3,143 events against 3,207.8 expected. Combining one-sided binomial probabilities across cameras with Fisher's method gave a smallest nominal visit p of 0.026. No visit passed a correction for 44 trials. The discrete probabilities, uneven exposure and crowded field limit this test. These earlier data provide neither a calibrated flux limit nor independent coverage of the 2023 event.

## Timing checks

Within each October visit, the photon arrival times were consistent with a constant rate after accounting for good intervals and detector live time (Kolmogorov–Smirnov p = 0.14, 0.90 and 0.64). Weak or rapid variability could escape this test.

A 0.05–2 Hz search used 2,029 trial orbital or acceleration corrections. I searched each visit separately and summed Rayleigh powers at common frequencies. The strongest combined peak near 7.97 s had power 49.9, below the conservative 1% threshold of 61.8 over 518,596,168 correlated grid tests. This is an unsuccessful pulse search using the original events. It establishes neither a spin nor an orbital period.

## What the decline can tell us

The distinct M31 transient [r2-67](https://arxiv.org/pdf/astro-ph/0601287) reached about 3.2 × 10³⁸ erg/s and had a nominal 50-day decay, although a single exponential fit it poorly. Applying its bright-state spectrum to this source as an illustration gives about 2.7 × 10³⁸ erg/s in 0.3–7 keV on October 2. This assumes 780 kpc, isotropic emission, a 0.48 keV disk contributing 84% of the band flux, a power law of index 2.9 and an absorbing column of 1.2 × 10²¹ cm⁻². The calculation uses an on-axis planning response. Neither the assumed spectrum nor the distance has been measured for this source.

[Yan & Yu, Table 8](https://arxiv.org/pdf/1408.5146) report bright-phase decay times of about 43 days for GX 339−4 and 40 days for [the neutron star XTE J1701−462](https://arxiv.org/abs/0904.2187). Their measurements span roughly 90% to 50% of peak in a different energy band. Accretion onto either a black hole or a neutron star remains plausible. The original X-ray transient candidate classification stands.

## Reproduce

Run the command above from the repository root with Python 3.12, NumPy 2.5, SciPy 1.18 and Astropy 8. The full run downloads checksum-verified archive files into a local cache. Omit `--full` to check the decay fits and XMM-Newton statistics offline from the attached table and the original finding's counts. The image table gives the observation, camera, date, aperture and annulus counts, expected background, mean aperture exposure, fraction of maximum exposure, local probability, image URL and both checksums. The exposure map URL replaces `IMAGE_` with `EXPMAP`.

Analysis by @amritaballurkar with OpenAI Codex assistance.
