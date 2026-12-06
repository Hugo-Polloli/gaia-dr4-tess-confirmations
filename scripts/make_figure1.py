"""Generate 300-DPI 2x2 publication figure (figures/figure1_dr4_tess_confirmations.png) offline from data/."""
from __future__ import annotations

import csv
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from reproduce_all import ltte_min, fit_linear

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
FIGS = ROOT / "figures"
FIGS.mkdir(parents=True, exist_ok=True)


def main() -> None:
    params = json.loads((DATA / "system_parameters.json").read_text(encoding="utf-8"))
    p1_info = params["TIC_437017318"]
    p2_info = params["TIC_295420132"]

    fig, axes = plt.subplots(2, 2, figsize=(13.0, 9.2), dpi=300)
    fig.patch.set_facecolor("white")

    # --- Panel (a): TIC 437017318 Phase-Folded TESS S72 Light Curve ---
    ax = axes[0, 0]
    lc1 = list(csv.DictReader((DATA / "tic437017318_phase_lc.csv").open(encoding="utf-8")))
    ph1 = np.array([float(r["phase"]) for r in lc1])
    fl1 = np.array([float(r["flux_median"]) for r in lc1])
    fe1 = np.array([float(r["flux_err"]) for r in lc1])
    ax.errorbar(ph1, fl1, yerr=fe1, fmt="o-", ms=2.6, lw=1.1, color="#1f4e79", ecolor="#5b84b1", capsize=1.2)
    ax.axhline(1.0, ls="--", lw=0.8, color="#666666", alpha=0.6)
    ax.axvline(0.0, ls=":", lw=0.8, color="#c0392b", alpha=0.6)
    ax.axvline(0.5, ls=":", lw=0.8, color="#7f8c8d", alpha=0.6)
    ax.set_xlabel("Orbital Phase (P1 = 2.97748 d, T0 = 3272.0229 BTJD)")
    ax.set_ylabel("Normalized Detrended Flux (3x3 ap)")
    ax.set_title("(a) TIC 437017318 (Gaia DR4 3366463471904036352)\nTESS S72 Phase-Folded Eclipses (Primary ~9%, Secondary ~1%)")
    ax.set_xlim(-0.25, 0.75)
    ax.grid(alpha=0.25)

    # --- Panel (b): TIC 437017318 28-Eclipse O-C ETV Curve vs Gaia LTTE ---
    ax = axes[0, 1]
    etv = list(csv.DictReader((DATA / "tic437017318_etv_timings.csv").open(encoding="utf-8")))
    sec = np.array([int(r["sector"]) for r in etv])
    n = np.array([float(r["cycle_n"]) for r in etv])
    oc = np.array([float(r["oc_min"]) for r in etv])
    er = np.array([float(r["err_inflated_min"]) for r in etv])
    P1_fit = p1_info["tess_linear_ephemeris"]["P1_fit_d"]
    T0 = p1_info["tess_linear_ephemeris"]["T0_btjd"]
    t = T0 + n * P1_fit
    orb = p1_info["gaia_dr4_sb1sb1"]
    P2, Tp2 = orb["P2_d"], 389.0 + orb["Tp2_rel_j2016_d"]
    w2, e2, K2 = orb["omega2_deg"], orb["e2"], orb["K2_kms"]

    # Fold timing O-C onto the 274.66 d outer orbit phase for clean visual comparison
    w = 1.0 / (er ** 2)
    Lg = ltte_min(t, P2, Tp2, w2, e2, K2)
    c_lin, _, _, _ = fit_linear(oc, n, w)
    oc_corr = oc - (c_lin[0] + c_lin[1] * n)
    c_fix, _, _, _ = fit_linear(oc - Lg, n, w)
    c_sc, _, _, _ = fit_linear(oc, n, w, extra=Lg)

    ph_out = ((t - Tp2) / P2) % 1.0
    ph_grid = np.linspace(0.0, 1.0, 400)
    t_grid = Tp2 + ph_grid * P2
    L_grid = ltte_min(t_grid, P2, Tp2, w2, e2, K2)
    L_grid_centered = L_grid - np.mean(Lg)

    colors = {44: "#1b9e77", 45: "#d95f02", 71: "#7570b3", 72: "#e7298a"}
    for s in [44, 45, 71, 72]:
        m = sec == s
        ax.errorbar(ph_out[m], oc_corr[m], yerr=er[m], fmt="o", ms=4.5, color=colors[s], capsize=2.0, label=f"TESS S{s} (N={m.sum()})")
    ax.plot(ph_grid, L_grid_centered, "-", lw=1.6, color="#222222", label="Gaia DR4 LTTE (1.0x, chi2=97.6)")
    ax.plot(ph_grid, c_sc[2] * L_grid_centered, "--", lw=1.3, color="#c0392b", label=f"Scaled LTTE ({c_sc[2]:.2f}x, chi2=71.4)")
    ax.axhline(0.0, ls=":", lw=0.8, color="#7f8c8d")
    ax.set_xlabel("Outer Orbit Phase (P2 = 274.66 d, Tp2 = J2016.0 - 108.7 d)")
    ax.set_ylabel("Eclipse Timing O-C (min, 2x errors)")
    ax.set_title("(b) TIC 437017318: 28 TESS Eclipse Timings (chi2_lin = 243/26)\nWithin-Sector Slopes Match Gaia RV Sign in All 4 Sectors")
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(-5.4, 3.6)
    ax.legend(fontsize=7.3, ncol=2, loc="lower center", framealpha=0.92)
    ax.grid(alpha=0.25)

    # --- Panel (c): TIC 295420132 8-Sector Stacked Transit Profile ---
    ax = axes[1, 0]
    prof = list(csv.DictReader((DATA / "tic295420132_stacked_profile.csv").open(encoding="utf-8")))
    hr = np.array([float(r["phase_hours"]) for r in prof])
    fl2 = np.array([float(r["flux_median"]) for r in prof])
    fe2 = np.array([float(r["flux_err"]) for r in prof])
    oot_norm = float(np.median(fl2[np.abs(hr) > 5.0]))
    fl2 = fl2 / oot_norm
    fe2 = fe2 / oot_norm
    ax.errorbar(hr, fl2, yerr=fe2, fmt="o-", ms=3.5, lw=1.3, color="#b03a2e", ecolor="#cd6155", capsize=1.5, label="8-sector stacked median (18 transits)")
    ax.axhline(1.0, ls="--", lw=0.8, color="#666666", alpha=0.6)
    ax.axhline(1.0 - 0.02434, ls=":", lw=1.1, color="#1f4e79", label="Stacked depth = 2.434% (27.4 sigma)")
    ax.axhline(1.0 - 0.0195, ls="-.", lw=1.1, color="#d35400", label="Max 12\" neighbor dip = 1.95% (100% eclipse)")
    ax.set_xlabel("Time from Mid-Transit (hours; P = 10.02317 d)")
    ax.set_ylabel("Normalized Detrended Flux (3x3 ap)")
    ax.set_title("(c) TIC 295420132 (Gaia DR4 6436057941023190784)\n8-Sector TESS Confirmation (EBLM Candidate, R2 ~ 0.26 Rsun)")
    ax.set_xlim(-12.0, 12.0)
    ax.set_ylim(0.966, 1.006)
    ax.legend(fontsize=7.5, loc="lower right", framealpha=0.92)
    ax.grid(alpha=0.25)

    # --- Panel (d): TIC 295420132 S93 Difference-Image WCS Centroid ---
    ax = axes[1, 1]
    diff = json.loads((DATA / "tic295420132_s93_diff_image.json").read_text(encoding="utf-8"))
    img = np.array(diff["diff_7x7"], dtype=float)
    x0, y0 = diff["x0"], diff["y0"]
    extent = [x0 - 0.5, x0 + img.shape[1] - 0.5, y0 - 0.5, y0 + img.shape[0] - 0.5]
    im = ax.imshow(img, origin="lower", cmap="viridis", extent=extent, aspect="equal")
    plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="OOT - In-Transit Flux (e-/s)")
    wx, wy = diff["wcs_xy"]
    cx, cy = diff["diff_centroid_xy"]
    ox, oy = diff["oot_centroid_xy"]
    ax.plot(wx, wy, "+", color="cyan", ms=12, mew=2.0, label=f"Gaia WCS ({wx:.2f}, {wy:.2f})")
    ax.plot(cx, cy, "x", color="red", ms=10, mew=2.0, label=f"Diff Centroid ({cx:.2f}, {cy:.2f})")
    ax.plot(ox, oy, "o", mfc="none", mec="white", ms=9, mew=1.5, label=f"OOT PSF ({ox:.2f}, {oy:.2f})")
    ax.set_xlabel("TESS Column (pix, 21\"/pix)")
    ax.set_ylabel("TESS Row (pix)")
    ax.set_title(
        f"(d) TIC 295420132 S93 Difference-Image Centroid\n"
        f"Offset = {diff['offset_vs_wcs_pix']:.3f} pix ({diff['offset_vs_wcs_pix']*21:.2f}\") vs WCS | "
        f"{diff['offset_vs_oot_pix']:.3f} pix ({diff['offset_vs_oot_pix']*21:.2f}\") vs OOT"
    )
    ax.legend(fontsize=7.5, loc="upper right", framealpha=0.88)

    plt.tight_layout()
    out_png = FIGS / "figure1_dr4_tess_confirmations.png"
    plt.savefig(out_png, dpi=300)
    plt.close(fig)
    print(f"Wrote {out_png}")


if __name__ == "__main__":
    main()
