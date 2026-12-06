"""Offline reproduction of all quantitative results for TIC 437017318 and TIC 295420132."""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
C_KMS = 299792.458
DAY_S = 86400.0


def kepler_E(M: np.ndarray, e: float) -> np.ndarray:
    E = M.copy()
    for _ in range(50):
        E = E - (E - e * np.sin(E) - M) / (1.0 - e * np.cos(E))
    return E


def ltte_min(t_btjd: np.ndarray, P: float, Tp: float, w_deg: float, e: float, K_kms: float) -> np.ndarray:
    M = 2.0 * np.pi * (t_btjd - Tp) / P
    E = kepler_E(np.mod(M, 2.0 * np.pi), e)
    nu = 2.0 * np.arctan2(np.sqrt(1.0 + e) * np.sin(E / 2.0), np.sqrt(1.0 - e) * np.cos(E / 2.0))
    asini_km = K_kms * P * DAY_S * np.sqrt(1.0 - e ** 2) / (2.0 * np.pi)
    r_over_a = (1.0 - e ** 2) / (1.0 + e * np.cos(nu))
    z_km = asini_km * r_over_a * np.sin(nu + np.radians(w_deg))
    return z_km / C_KMS / 60.0


def outer_rv_kms(t_btjd: np.ndarray, P: float, Tp: float, w_deg: float, e: float, K_kms: float) -> np.ndarray:
    M = 2.0 * np.pi * (t_btjd - Tp) / P
    E = kepler_E(np.mod(M, 2.0 * np.pi), e)
    nu = 2.0 * np.arctan2(np.sqrt(1.0 + e) * np.sin(E / 2.0), np.sqrt(1.0 - e) * np.cos(E / 2.0))
    return K_kms * (np.cos(nu + np.radians(w_deg)) + e * np.cos(np.radians(w_deg)))


def fit_linear(y: np.ndarray, x: np.ndarray, w: np.ndarray, extra: np.ndarray | None = None):
    cols = [np.ones_like(x), x] + ([extra] if extra is not None else [])
    M = np.vstack(cols).T
    sw = np.sqrt(w)
    coef, *_ = np.linalg.lstsq(M * sw[:, None], y * sw, rcond=None)
    resid = y - M @ coef
    chi2 = float(np.sum((resid ** 2) * w))
    cov = np.linalg.inv((M.T * w) @ M)
    err = np.sqrt(np.diag(cov))
    return coef, err, chi2, resid


def dilution_stats(target_g: float, nbrs: list[dict], radius_arcsec: float) -> dict:
    sub = [n for n in nbrs if n["dist_arcsec"] <= radius_arcsec]
    f_nbrs = [10.0 ** (-0.4 * (n["g_mag"] - target_g)) for n in sub]
    tot = 1.0 + sum(f_nbrs)
    max_single = max(f_nbrs, default=0.0) / tot
    return {
        "n_nbr": len(sub),
        "target_flux_pct": round(100.0 / tot, 2),
        "total_nbr_flux_pct": round(100.0 * sum(f_nbrs) / tot, 2),
        "max_single_nbr_pct": round(100.0 * max_single, 2),
    }


def verify_tic437017318(params: dict) -> None:
    print("=" * 72)
    print("1. TIC 437017318 / Gaia DR4 3366463471904036352 (TYC 1353-00291-1)")
    print("=" * 72)
    rows = list(csv.DictReader((DATA / "tic437017318_etv_timings.csv").open(encoding="utf-8")))
    sec = np.array([int(r["sector"]) for r in rows])
    n = np.array([float(r["cycle_n"]) for r in rows])
    oc = np.array([float(r["oc_min"]) for r in rows])
    er = np.array([float(r["err_inflated_min"]) for r in rows])
    P1_fit = params["tess_linear_ephemeris"]["P1_fit_d"]
    T0 = params["tess_linear_ephemeris"]["T0_btjd"]
    t = T0 + n * P1_fit
    w = 1.0 / (er ** 2)

    orb = params["gaia_dr4_sb1sb1"]
    P2, Tp2 = orb["P2_d"], 389.0 + orb["Tp2_rel_j2016_d"]
    w2, e2, K2 = orb["omega2_deg"], orb["e2"], orb["K2_kms"]

    # LTTE semi-amplitude & peak-to-peak
    asini_c_min = K2 * P2 * DAY_S * np.sqrt(1.0 - e2 ** 2) / (2.0 * np.pi) / C_KMS / 60.0
    tt_grid = np.linspace(0.0, P2, 4000)
    L_grid = ltte_min(tt_grid, P2, 0.0, w2, e2, K2)
    ptp_min = float(L_grid.max() - L_grid.min())

    # Linear vs fixed Gaia LTTE vs sign-flipped vs free-scale LTTE
    _, _, chi2_lin, _ = fit_linear(oc, n, w)
    Lg = ltte_min(t, P2, Tp2, w2, e2, K2)
    _, _, chi2_fixed, _ = fit_linear(oc - Lg, n, w)
    _, _, chi2_flip, _ = fit_linear(oc + Lg, n, w)
    coef_sc, err_sc, chi2_sc, _ = fit_linear(oc, n, w, extra=Lg)
    dof_sc = len(oc) - 3
    err_sc_scaled = err_sc * math.sqrt(max(1.0, chi2_sc / dof_sc))

    # Random-phase specificity test (same shape, random Tp2)
    rng = np.random.default_rng(42)
    n_trials = 2000
    better_or_eq = 0
    for _ in range(n_trials):
        tp_rand = rng.uniform(0.0, P2)
        Lr = ltte_min(t, P2, tp_rand, w2, e2, K2)
        _, _, chi_r, _ = fit_linear(oc - Lr, n, w)
        if chi_r <= chi2_fixed:
            better_or_eq += 1
    rand_phase_frac = better_or_eq / n_trials

    # Dynamical ETV scale estimate (Borkovits et al. 2016): A_dyn ~ (1/2pi)*(m3/m123)*(P1^2/P2)*(1-e2^2)^(-3/2)
    # Using f(M)_outer = 0.0527 Msun and m12 ~ 2.1 Msun -> m3 >= 0.75 Msun
    m12, m3_min = 2.1, 0.75
    a_dyn_min = (1.0 / (2.0 * np.pi)) * (m3_min / (m12 + m3_min)) * (orb["P1_d"] ** 2 / P2) * ((1.0 - e2 ** 2) ** -1.5) * 1440.0

    print(f"Per-eclipse timings: N = {len(oc)} across sectors {sorted(set(sec.tolist()))}")
    print(f"Gaia DR4 SB1SB1 outer orbit LTTE: a12*sin(i)/c = {asini_c_min:.3f} min, peak-to-peak = {ptp_min:.2f} min")
    print(f"Borkovits+2016 dynamical ETV scale (m12~2.1, m3>=0.75 Msun): A_dyn ~ {a_dyn_min:.2f} min")
    print(f"Linear ephemeris chi2 = {chi2_lin:.1f} / {len(oc)-2} dof (2x inflated errors)")
    print(f"Fixed Gaia LTTE + linear chi2 = {chi2_fixed:.1f} / {len(oc)-2} dof (sign-flipped = {chi2_flip:.1f})")
    print(f"Free-scale Gaia LTTE + linear: scale = {coef_sc[2]:.2f} +/- {err_sc_scaled[2]:.2f} (chi2_red-scaled), chi2 = {chi2_sc:.1f} / {dof_sc} dof")
    print(f"Random-phase specificity: {rand_phase_frac*100:.1f}% of random Tp2 phases achieve chi2 <= {chi2_fixed:.1f}")

    print("\nWithin-sector O-C slopes vs Gaia-predicted outer-orbit RV:")
    sign_matches = 0
    for s in sorted(set(sec.tolist())):
        m = sec == s
        cc, cov = np.polyfit(t[m], oc[m], 1, w=1.0 / er[m], cov="unscaled")
        v_oc = float(cc[0] / 1440.0 * C_KMS)
        sv_oc = float(np.sqrt(cov[0, 0]) / 1440.0 * C_KMS)
        v_gaia = float(outer_rv_kms(t[m], P2, Tp2, w2, e2, K2).mean())
        oc_mean = float(np.average(oc[m], weights=w[m]))
        same_sign = (v_oc * v_gaia) > 0
        sign_matches += int(same_sign)
        print(f"  S{s}: mean O-C = {oc_mean:+.2f} min | Gaia RV = {v_gaia:+5.1f} km/s | O-C slope RV = {v_oc:+5.1f} +/- {sv_oc:.1f} km/s | sign match={same_sign}")

    d21 = dilution_stats(params["g_mag"], params["neighbors_45arcsec"], 21.0)
    d45 = dilution_stats(params["g_mag"], params["neighbors_45arcsec"], 45.0)
    print(f"\nGaia DR4 neighbor flux budget: 21\" target={d21['target_flux_pct']}% (maxNbr={d21['max_single_nbr_pct']}%, N={d21['n_nbr']}) | 45\" target={d45['target_flux_pct']}% (maxNbr={d45['max_single_nbr_pct']}%, N={d45['n_nbr']})")

    assert len(oc) == 28
    assert abs(chi2_lin - 243.2) < 1.0
    assert abs(chi2_fixed - 97.6) < 1.0
    assert abs(coef_sc[2] - 1.64) < 0.05
    assert sign_matches == 4


def verify_tic295420132(params: dict) -> None:
    print("\n" + "=" * 72)
    print("2. TIC 295420132 / Gaia DR4 6436057941023190784 (EBLM Candidate)")
    print("=" * 72)
    rows = list(csv.DictReader((DATA / "tic295420132_transits.csv").open(encoding="utf-8")))
    diff = json.loads((DATA / "tic295420132_s93_diff_image.json").read_text(encoding="utf-8"))
    ts = params["tess_8sector_summary"]

    d3 = np.array([float(r["depth_3x3_pct"]) for r in rows])
    e3 = np.array([float(r["depth_err_pct"]) for r in rows])
    wmean = float(np.sum(d3 / (e3 ** 2)) / np.sum(1.0 / (e3 ** 2)))
    werr = float(1.0 / np.sqrt(np.sum(1.0 / (e3 ** 2))))

    r_star = params["tic82_rad_rsun"]
    depth_frac = ts["stacked_depth_pct"] / 100.0
    r2_rsun = r_star * math.sqrt(depth_frac)
    r2_rjup = r2_rsun * 9.955  # R_sun / R_Jup_eq

    d21 = dilution_stats(params["g_mag"], params["neighbors_45arcsec"], 21.0)
    d45 = dilution_stats(params["g_mag"], params["neighbors_45arcsec"], 45.0)
    brightest_21 = min([n for n in params["neighbors_45arcsec"] if n["dist_arcsec"] <= 21.0], key=lambda x: x["g_mag"])

    print(f"TESS coverage: {len(ts['sectors'])} sectors {ts['sectors']}, {len(rows)} individual transits detected")
    print(f"Global BLS P = {ts['bls_global_P_d']:.4f} d (refined P = {ts['bls_refined_P_d']:.6f} d, T0 = {ts['bls_T0_btjd']:.5f} BTJD)")
    print(f"8-sector stacked depth = {ts['stacked_depth_pct']:.3f}% vs random-phase null {ts['random_phase_null_mean_pct']:.3f} +/- {ts['random_phase_null_sd_pct']:.3f}% ({ts['stacked_snr_sigma']:.1f} sigma)")
    print(f"Inverse-variance weighted mean of 18 events = {wmean:.2f} +/- {werr:.2f}% (odd={ts['odd_depth_pct']}%, even={ts['even_depth_pct']}%, phase 0.5={ts['phase05_depth_pct']} +/- {ts['phase05_err_pct']}%)")
    print(f"Implied companion radius (R* = {r_star:.3f} R_sun, zero limb-darkening/b=0 lower limit): R2 = {r2_rsun:.3f} R_sun ({r2_rjup:.2f} R_Jup) -> EBLM M-dwarf candidate")
    print(f"S93 WCS diff-image centroid offset: {diff['offset_vs_wcs_pix']:.3f} pix ({diff['offset_vs_wcs_pix']*21:.2f}\") vs Gaia WCS, {diff['offset_vs_oot_pix']:.3f} pix ({diff['offset_vs_oot_pix']*21:.2f}\") vs OOT PSF")
    print(f"Gaia DR4 neighbor flux budget: 21\" target={d21['target_flux_pct']}% (maxNbr={d21['max_single_nbr_pct']}%, G={brightest_21['g_mag']:.2f} at {brightest_21['dist_arcsec']:.2f}\") | 45\" target={d45['target_flux_pct']}% (maxNbr={d45['max_single_nbr_pct']}%, N={d45['n_nbr']})")
    print(f"Dilution proof: 12\" neighbor ({d21['max_single_nbr_pct']:.2f}% max flux) would need {ts['stacked_depth_pct']/d21['max_single_nbr_pct']*100:.0f}% dimming (>100%, impossible) to produce the 2.43% dip; Gaia 0.4\" photometry also detects 2.39% on target.")

    assert len(rows) == 18
    assert abs(ts["stacked_depth_pct"] - 2.434) < 0.02
    assert ts["stacked_snr_sigma"] > 25.0
    assert d21["max_single_nbr_pct"] < ts["stacked_depth_pct"]


def main() -> None:
    params = json.loads((DATA / "system_parameters.json").read_text(encoding="utf-8"))
    verify_tic437017318(params["TIC_437017318"])
    verify_tic295420132(params["TIC_295420132"])
    print("\nALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
