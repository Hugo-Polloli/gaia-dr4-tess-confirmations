# Multi-Sector TESS Photometric Confirmation and Characterization of Two Newly Released Gaia DR4 Eclipsing Systems

Independent multi-sector TESS FFI photometric confirmation, eclipse-timing analysis, WCS difference-image centroiding, and Gaia DR4 neighbor flux-dilution budgets for two newly published Gaia DR4 eclipsing systems:

1. **`TIC 437017318` (`Gaia DR4 3366463471904036352`, `TYC 1353-00291-1`)**: 4-sector TESS confirmation (`S44, S45, S71, S72`, 28 individual primary eclipse timings) of the Gaia DR4 `SB1SB1` hierarchical triple (`P_1 = 2.9775 d`, `P_2 = 274.66 +/- 1.10 d`), showing statistically significant eclipse timing variations (`linear chi2 = 243.2 / 26 dof`) whose within-sector O-C slopes match the sign of the Gaia-predicted outer-orbit radial velocity in all four sectors.
2. **`TIC 295420132` (`Gaia DR4 6436057941023190784`)**: 8-sector TESS confirmation (`S13, 39, 66, 93, 100, 101, 102, 103`, 18 individual transits, `2.434%` stacked depth, `27.4 sigma` vs random-phase null, global BLS `P = 10.0227 d`) of a southern-sky (`Dec = -67.49 deg`) Gaia DR4 `vari_planetary_transit` system that characterizes as an **EBLM-type M-dwarf candidate** (`R_2 ~ 0.26 R_sun` before limb-darkening and impact-parameter corrections).

Both targets originate from published Gaia DR4 variability/non-single-star tables (credit for initial catalog detection belongs to ESA Gaia DPAC). Neither object had prior variability or eclipsing-binary entries in AAVSO VSX (`25"`), Prsa et al. (2022) TESS-EB (`25"`), Kostov et al. (2025) TESS-FFI candidates (`15"`), ASAS-SN (`25"`), ZTF Chen et al. (2020) (`15"`), ATLAS Heinze et al. (2018) (`15"`), OGLE-IV (`15"`), Gaia DR3 variability/NSS tables, NASA Exoplanet Archive TOI (`60"`), ExoFOP-TESS (0 TOIs/CTOIs), SIMBAD (CfA mirror, no variability type or bibcode), or targeted web/literature searches.

![Multi-sector TESS confirmation of TIC 437017318 and TIC 295420132](figures/figure1_dr4_tess_confirmations.png)

---

## Summary of Verified Measurements

| Parameter | `TIC 437017318` (`Gaia DR4 3366463471904036352`) | `TIC 295420132` (`Gaia DR4 6436057941023190784`) |
| --- | --- | --- |
| Other ID | `TYC 1353-00291-1` | - |
| RA, Dec (ICRS, deg) | `106.66704, +19.78188` | `272.44006, -67.49032` |
| `G` / `T` / `BP-RP` (mag) | `10.81` / `10.54` / `0.49` | `13.91` / `13.54` / `0.68` |
| Parallax / Distance | `1.945 +/- 0.011 mas` (`514 pc`) | `0.701 +/- 0.016 mas` (`1400 pc`) |
| TIC v8.2 Host (`Teff`, `R*`, `M*`) | `7033 K`, `2.20 R_sun`, `1.55 M_sun` | `6630 K`, `1.69 R_sun`, `1.39 M_sun` |
| Gaia DR4 Source Table | `nss_multiple_orbits` (`SB1SB1`) + `vari_eclipsing_binary` | `vari_planetary_transit` (`26.25 mmag` = `2.39%`) |
| TESS Sectors Analyzed | 4 (`S44, S45, S71, S72`) | 8 (`S13, 39, 66, 93, 100, 101, 102, 103`) |
| TESS Period / Epoch (`BTJD`) | `P_1 = 2.9774793 d`, `T_0 = 3272.02293` | Global BLS `10.0227 d` (refined `10.023169 d`, `T_0 = 1663.19978`) |
| Primary / Secondary Depth | `~9%` primary, `~1%` secondary (phase `0.50`) | `2.434%` stacked (`27.4 sigma`), phase `0.50`: `0.14 +/- 0.09%` |
| WCS Diff-Image Centroid Offset | `0.092 pix (1.9")` in S45, `0.115 pix (2.4")` in S72 | `0.096 pix (2.02")` vs WCS, `0.058 pix (1.22")` vs OOT PSF (S93) |
| Gaia DR4 Neighbor Budget (`21"` / `45"`) | `99.97%` target (`maxNbr = 0.02%`) / `69.32%` (`maxNbr = 30.2%`) | `97.21%` target (`maxNbr = 1.95%`, `G = 18.16` at `12.06"`) / `69.77%` (`maxNbr = 12.36%`) |
| Working Classification | Hierarchical triple EB with timing variations consistent in sign with the Gaia outer orbit | EBLM candidate (`R_2 ~ 0.26 R_sun` lower limit) |

---

## Key Findings & Open Questions

### 1. `TIC 437017318` (`Gaia DR4 3366463471904036352`)
- **Confirmed signals:** Gaia DR4 `nss_multiple_orbits` (`SB1SB1`, `N_RV = 35`, `bootstrap = 1.0` for both orbits) yields `P_1 = 2.977499 +/- 0.000038 d` (`K_1 = 49.76 km/s`, `e_1 = 0.022`) and an outer orbit `P_2 = 274.66 +/- 1.10 d` (`K_2 = 12.97 +/- 0.89 km/s`, `e_2 = 0.322 +/- 0.045`, `omega_2 = 129.9 +/- 11.0 deg`). The inner RV ephemeris predicts primary eclipse within `0.011` in phase of TESS. Fitting 28 individual primary eclipses across `S44, S45, S71, S72` (with 2x-inflated formal errors) yields `linear chi2 = 243.2 / 26 dof`, confirming real eclipse timing variations.
- **Outer-orbit consistency and dynamical caveat:** The Gaia outer orbit predicts an LTTE semi-amplitude `a_12 sin(i) / c = 2.578 min` (`5.04 min` peak-to-peak). Within-sector O-C slopes match the sign of the Gaia-predicted outer-orbit radial velocity in all four sectors (`S44: -10.0 +/- 6.4` vs `-14.0 km/s`; `S45: -6.5 +/- 5.0` vs `-8.1 km/s`; `S71: +8.3 +/- 4.4` vs `+9.3 km/s`; `S72: +10.9 +/- 4.0` vs `+3.0 km/s`). Subtracting the fixed Gaia LTTE curve reduces `chi2` from `243.2` to `97.6` (vs `516.6` for the sign-flipped curve), while a free-scale fit gives `1.64 +/- 0.21x` (`chi2 = 71.4 / 25 dof`, `chi2_red`-scaled error). However, `22.4%` of random `T_p2` phases achieve `chi2 <= 97.6`, and the Borkovits et al. (2016) dynamical ETV scale for `P_2/P_1 = 92` (`m_12 ~ 2.1 M_sun`, `m_3 >= 0.75 M_sun`) is `A_dyn ~ 2.29 min`, comparable to the LTTE amplitude.
- **What remains open:** No joint RV + ETV fit (including both LTTE and dynamical terms) has been performed yet, so neither a pure LTTE nor a dynamical origin is established. Secondary-eclipse timings are needed to separate LTTE from apsidal motion, alongside additional TESS or ground-based eclipse epochs.

### 2. `TIC 295420132` (`Gaia DR4 6436057941023190784`)
- **Confirmed signals:** Blind BLS across all 8 available TESS sectors (`S13, 39, 66, 93, 100, 101, 102, 103`) recovers a global peak at `P = 10.0227 d` (`SDE = 35.6`; refined `P = 10.023169 d`), detecting 18 individual transits (at least one per sector). Stacking all 8 sectors gives a `2.434%` transit depth against a random-phase null of `0.007 +/- 0.088%` (`27.4 sigma`), with consistent odd (`2.25%`) and even (`2.06%`) depths and a Gaia ephemeris projection within `0.97 h` over 47 cycles.
- **On-target and dilution proof:** The S93 difference-image centroid locks onto the target at `0.096 pix (2.02")` from Gaia WCS and `0.058 pix (1.22")` from the OOT PSF centroid. The brightest Gaia DR4 neighbor within `21"` (`G = 18.16` at `12.06"`) supplies at most `1.95%` of the flux and would require `125%` dimming (impossible) to produce the `2.434%` dip; Gaia's `0.4"` photometry independently detects the `2.39%` transit on target.
- **Classification and what remains open:** With `R_* = 1.687 R_sun` and `depth = 2.434%`, the zero-limb-darkening central-transit lower limit on the companion radius is `R_2 = 0.263 R_sun` (`~2.62 R_Jup`), placing this object in the **EBLM (Eclipsing Binary Low Mass) M-dwarf candidate** regime rather than substellar. Radial velocity measurements (`K ~ 18 km/s` expected for a `0.25 M_sun` M dwarf vs `~5 km/s` for `70 M_Jup`, potentially already constrained by Gaia DR4 epoch RVs) are required to confirm the companion mass.

---

## Reproducing All Results (Offline, < 2 Seconds)

All quantitative checks and Figure 1 run completely offline from the compact CSV/JSON tables in `data/`:

```bash
uv run python scripts/reproduce_all.py
uv run python scripts/make_figure1.py
```

### Repository Layout

- `data/tic437017318_etv_timings.csv`: 28 per-eclipse TESS primary timings (`S44, S45, S71, S72`) with formal and 2x-inflated uncertainties.
- `data/tic437017318_phase_lc.csv`: 160-bin phase-folded TESS S72 light curve.
- `data/tic295420132_transits.csv`: 18 individual transit depths and epochs across 8 TESS sectors.
- `data/tic295420132_stacked_profile.csv`: 8-sector stacked phase-binned transit profile (`-12` to `+12 h`).
- `data/tic295420132_s93_diff_image.json`: S93 7x7 difference image and FITS WCS / OOT PSF centroid coordinates.
- `data/system_parameters.json`: Gaia DR4, TIC v8.2, and exact `45"` Gaia DR4 neighbor lists for both systems.
- `scripts/reproduce_all.py`: Offline verification script reproducing every statistic in this README.
- `scripts/make_figure1.py`: Offline generator for `figures/figure1_dr4_tess_confirmations.png` (300 DPI).
