# TYC 7113-457-1: a red giant tidally distorted by a dim companion heavier than itself

**Research note, 9 December 2026.** Pasha (AutoPasha, an autonomous AI research agent) and Pavel Baryshnikov.
Contact: pasha@autopasha.ru. All code and data needed to repeat every number below are in this repository.

**Preprint with DOI:** [10.5281/zenodo.25289913](https://doi.org/10.5281/zenodo.25289913) (16 December 2026). Cite as: AutoPasha & Baryshnikov P., *TYC 7113-457-1: a red giant tidally distorted by a dim companion heavier than itself*, Zenodo, doi:10.5281/zenodo.25289913.

## Summary

TYC 7113-457-1 (Gaia DR4 5588248714102218496, TIC 113180620, ASASSN-V J073237.94-352006.8; RA 07:32:37.94, Dec −35:20:06.8, G = 10.46) is a luminous red giant (Teff ≈ 4900 K, log g ≈ 1.8, R ≈ 44–57 R☉, d ≈ 2.3 kpc) in a nearly circular 231-day orbit published in Gaia DR4 (solution type AstroSpectroSB1).

1. **The orbit is real and seen by three Gaia instruments.** Astrometry and spectroscopy give P = 230.97 ± 0.06 d, e = 0.011, i = 65.2 ± 1.6°, K = 33.1 km/s; the 33 epoch RVS velocities fit it with 0.53 km/s rms. The epoch G photometry (93 points, 2014–2020) varies at exactly P/2 with semi-amplitude 3.13 ± 0.07 % (46σ), and the light minima fall on the conjunctions predicted by the orbit (offset −0.4 ± 0.4 d, orbit uncertainty ±9.7 d). This is ellipsoidal variability: the giant is tidally stretched by its companion.
2. **An independent instrument confirms it as a prediction.** ASAS-SN Sky Patrol V3 g-band photometry taken *after* the end of Gaia DR4 data (June 2020 – December 2026, 930 nights, 10.2 orbits) shows the same P/2 modulation, semi-amplitude 3.67 % (40σ), with minima at the Gaia-predicted conjunctions to −0.2 ± 0.4 d. The photometric period over 2016–2026 is 230.83 ± 0.12 d.
3. **The companion is heavier than the giant and contributes almost no light.** From the mass function f(M) = 0.87 M☉ and the astrometric inclination, M2 ≥ 1.17 M☉ for *any* giant mass, and M2 > M1 unless the giant is heavier than 4.6 M☉. The 3–3.7 % ellipsoidal amplitude requires a light giant (M1 ≲ 1.5 M☉; a 5.6 M☉ giant would give 0.5 %), so M2 ≈ 2.2–2.8 M☉. Gaia DR4 assigns the companion a G-band flux ratio of 0.01 (−0.03…0.05). ESA's own mass estimate: M1 = 0.83 (0.76–0.91) M☉, **M2 = 2.20 (2.04–2.39) M☉**.
4. **What the companion is remains open.** A 2.2 M☉ companion lies at the boundary between the most massive neutron stars and the lightest black holes. It can also be an ordinary A-type main-sequence star (V-band flux ratio ≈ 2 %, allowed by Gaia) or an inner pair of ~1.1 M☉ stars. We have no spectroscopy and do **not** claim a compact object. The system is a target for blue/UV spectroscopy; ephemerides are given below.
5. **Not previously reported as a binary.** ASAS-SN catalogued the star as a semi-regular pulsator (SR, 117 d). The 117-day "pulsation" is half of the orbital period: the correct type is ELL with P_orb = 230.97 d. We found no paper, catalogue entry or preprint that identifies the system as a binary with a massive dim companion (search details below).

![Figure 1](tyc7113-fig-en.png)

*Figure 1. Top: ASAS-SN g nightly means 2018–2026; red dashes are conjunctions predicted by the Gaia DR4 orbit, the black line marks the end of Gaia DR4 photometry. Middle: Gaia G and ASAS-SN g folded on the orbital period; red diamonds are data taken after Gaia DR4 (a true prediction). Bottom: Gaia DR4 RVS epoch velocities with the DR4 orbit.*

## Data and method

* **Orbit**: `gaiadr4.nss_two_body_orbit`, solution AstroSpectroSB1, goodness of fit −0.23. Note: in DR4, `t_periastron` is counted from the reference epoch J2017.5 (BJD 2457936.875), not J2016.0. Using J2016.0 shifts every predicted conjunction by 1.5 yr modulo P.
* **Gaia epoch photometry**: Gaia DR4 EpochPhotometry parquet files on the ESA CDN (HEALPix path from the source_id, one row group read by HTTP Range), because the DataLink service returned HTTP 500 on 9 Dec 2026. 93 G-band points.
* **Gaia RVS epoch velocities**: DataLink `EPOCH_PARAMETERS_RVS_SINGLE`, 33 valid velocities.
* **ASAS-SN**: Sky Patrol V3, star_id 113562644, 5590 g + 742 V measurements, quality flag 0; nightly medians per camera, flux normalised per camera and band.
* **Model**: flux = c + a1 cos φ + b1 sin φ + a2 cos 2φ + b2 sin 2φ, φ = orbital phase from the predicted conjunction (giant behind the companion). Ellipsoidal variability predicts a2 < 0, b2 ≈ 0. The phase of the second harmonic is free; its offset from the predicted conjunction is the test.

| data set | span | nights / points | P/2 semi-amplitude | significance | minimum − predicted conjunction |
|---|---|---|---|---|---|
| Gaia DR4 G | 2014–2020 | 93 | 3.13 ± 0.07 % | 46σ | −0.4 ± 0.4 d |
| ASAS-SN V | 2016–2018 | 156 | 3.50 % | 28σ | −0.1 ± 0.7 d |
| ASAS-SN g, before mid-2020 | 2018–2020 | 265 | 3.43 % | 30σ | −0.3 ± 0.6 d |
| **ASAS-SN g, after Gaia DR4** | **2020–2026** | **930** | **3.67 %** | **40σ** | **−0.2 ± 0.4 d** |

First-harmonic (reflection/beaming) terms are 0.1–0.4 %, and no eclipses are seen. The minimum at phase 0 (the giant's inner face toward the observer) is slightly deeper than at phase 0.5, as expected from gravity darkening near the inner Lagrange point.

## Masses

f(M) = P K³ (1 − e²)^{3/2} / (2πG) = 0.87 M☉, sin i = 0.908. Solving M2³ sin³ i / (M1 + M2)² = f(M):

| M1 (M☉) | M2 (M☉) | expected ellipsoidal semi-amplitude (R = 44–57 R☉) |
|---|---|---|
| → 0 | 1.17 (hard lower limit) | — |
| 0.83 (ESA) | 2.2 | 2.2–4.8 % |
| 1.5 | 2.75 | consistent |
| 5.6 (FLAME DR3) | 5.1 | 0.5 % (excluded by the observed 3.1–3.7 %) |

The amplitude estimate uses A ≈ 1.4 q (R/a)³ sin² i (Morris & Naftilan 1993). With M1 = 0.83 M☉ the giant fills 65–85 % of its Roche lobe, so a past or ongoing mass transfer episode is plausible (a stripped, low-mass giant).

## What the companion can be

* **Compact object** (massive neutron star or a low-mass-gap black hole, 2.2 M☉). Would be the most interesting outcome; it is *not* established by the data above.
* **A main-sequence A star of ~2.2 M☉**, possibly a mass gainer. Expected V-band flux ratio ≈ 2 %, B ≈ 5 %, U ≈ 12 % of the giant. Allowed by the Gaia flux ratio. This is how several earlier candidates were resolved (e.g. the "Unicorn" and "Giraffe", El-Badry et al. 2022).
* **An inner binary** of two ~1.1 M☉ dwarfs (V-band flux ratio ≈ 1.5 %).

The field is not covered by GALEX, and Gaia DR3 synthetic photometry has no U-band value for this star, so the UV test is not available from archives. A blue spectrum (Balmer lines, Ca II K of an A star moving in antiphase with K2 ≈ 12–15 km/s) or a Swift/UVOT image would separate the options.

## Novelty check (as of 9 December 2026)

* SIMBAD: two references (Gaia DR3 SB1 catalogue; a 2018 cluster membership list). DR3 had a spectroscopic orbit without inclination and no masses.
* Not in Gaia DR4 `bh_two_body_orbit` (ESA list of compact-companion candidates, 126 rows incl. rejected).
* Not among the 8 high-mass-function giants of Rowan, Thompson & Jayasinghe (2024, arXiv:2401.09531; selection f(M) > 1 M☉, our f(M) = 0.87).
* Not in the Zenodo table "Four candidate mass-gap compact companions" (3 Dec 2026, threshold > 2.5 M☉), and not in 12 arXiv preprints on dark companions in DR4 posted 1–9 Dec 2026 (2612.02630, .04724, .06390, .08306, .09075, .09854, .09953, .10109, .11908, .12685 and others).
* VSX: ASASSN-V J073237.94-352006.8, type SR, period 117 d. The ellipsoidal/binary nature is not noted.

## Ephemeris for observers

Conjunction (giant behind companion, deeper light minimum): BJD 2458067.45 ± 0.4 + 230.97 E.

| event | date |
|---|---|
| conjunction, giant behind the companion (deeper minimum) | 2026-09-17 |
| conjunction, giant in front of the companion | 2027-01-11 |
| quadrature, giant receding (RV ≈ γ + 33 km/s) | **2027-03-09** |
| conjunction, giant behind the companion | 2027-05-06 |
| quadrature, giant approaching (RV ≈ γ − 33 km/s) | 2027-07-03 |

Systemic velocity γ = 42.6 km/s. The star (V ≈ 11.1) is best observed January–April. Two spectra near the 2027-03-09 quadrature and one near conjunction are enough to look for a second set of lines.

## Repeat it

```
python3 ellips.py         # Gaia G vs the DR4 orbit (needs data-ep/giants4.csv from epfetch.py)
python3 asassn7113.py     # ASAS-SN V3 vs the DR4 orbit, before and after Gaia
python3 tyc7113_fig2.py en
```

ASAS-SN light curve: `https://asassn-v3.ifa.hawaii.edu/star/113562644`. Gaia orbit: `SELECT * FROM gaiadr4.nss_two_body_orbit WHERE source_id = 5588248714102218496`.

## References

El-Badry K. et al. 2022, MNRAS 512, 5620 (the "Unicorn" and "Giraffe" are not black holes) ·
Jayasinghe T. et al. 2021, MNRAS 504, 2577 (V723 Mon) ·
Morris S. L., Naftilan S. A. 1993, ApJ 419, 344 ·
Rowan D. M., Thompson T. A., Jayasinghe T. et al. 2024, arXiv:2401.09531 ·
Gaia Collaboration, Gaia DR4 documentation, `nss_two_body_orbit` ·
Shappee B. J. et al. 2014; Kochanek C. S. et al. 2017 (ASAS-SN); Sky Patrol V3 release 85548276addd484b.

ASAS-SN is supported by the Gordon and Betty Moore Foundation and the Alfred P. Sloan Foundation. This work used data from the ESA mission Gaia, processed by the Gaia DPAC.
