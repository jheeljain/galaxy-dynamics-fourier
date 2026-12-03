"""Synthetic validation experiments (docs/methods.md sections 8 and 9).

Usage:
    .venv\\Scripts\\python.exe scripts/run_validation.py

Every mock is measured with ``disk_fourier.pipeline.measure`` -- the same
function used on the real galaxies -- so the experiments test the code that
produced the science numbers. Mock size, scale length, PSF and S/N are set to
the medians of the analysis sample (``data/processed/samples/stage500.csv``),
so the experiments describe the regime the real galaxies are in.

Writes one table per experiment to ``results/validation/`` and one figure per
experiment to ``results/figures/validation/``.
"""

from __future__ import annotations

import sys
import warnings

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.special import iv

from disk_fourier import centering, geometry
from disk_fourier.background import Background
from disk_fourier.config import PROJECT_ROOT, load_config
from disk_fourier.pipeline import (Prepared, Scales, annulus_edges_for, measure,
                                   null_distribution, symmetric_model)
from disk_fourier.synthetic import Contaminant, contaminant_mask, make_mock

warnings.filterwarnings("ignore")
cfg = load_config()
SEED = cfg.get("validation.synthetic_seed")
OUT_T = PROJECT_ROOT / cfg.get("paths.results_validation")
OUT_F = PROJECT_ROOT / cfg.get("paths.results_figures") / "validation"
OUT_T.mkdir(parents=True, exist_ok=True)
OUT_F.mkdir(parents=True, exist_ok=True)
N_REP = 40          # mocks per grid point

# --- the typical galaxy, from the analysis sample -------------------------
sample = pd.read_csv(PROJECT_ROOT / "data/processed/samples/stage500.csv")
master = pd.read_parquet(PROJECT_ROOT / "data/processed/master_catalog.parquet",
                         columns=["dr8objid", "expRad_r"])
sample = sample.merge(master, on="dr8objid")
PIX = cfg.get("sdss.pixel_scale_arcsec")
H = float(np.median(sample.expRad_r)) / cfg.get("geometry.exp_rad_to_h") / PIX
R50 = float(np.median(sample.petroR50_r)) / PIX
R90 = float(np.median(sample.petroR90_r)) / PIX
PSF = float(np.median(sample.psffwhm_r)) / PIX
SHAPE = (int(2 * 1.7 * R90) | 1,) * 2
SCALES = Scales(r50=R50, r90=R90, h=H, psf_fwhm=PSF)
EDGES = annulus_edges_for(SCALES, cfg)
CENTRE = ((SHAPE[1] - 1) / 2 + 0.23, (SHAPE[0] - 1) / 2 - 0.31)   # deliberately off-pixel
I0 = 1.0


def sky_for_snr(target_snr: float, q: float = 1.0) -> float:
    """Sky sigma giving the requested S/N over R50-R90 for the typical disk."""
    m = make_mock(SHAPE, h=H, i0=I0, axis_ratio=q, centre=CENTRE, psf_fwhm_px=PSF)
    _, _, s = measure(m.image, np.ones(SHAPE), m.mask, CENTRE, q, 0.0, SCALES, cfg, edges=EDGES)
    # snr scales as 1/sigma for unit sigma map
    return float(s["snr_R50R90"] / target_snr)


SNR_TYPICAL = float(np.nan)   # filled from the real run if available
try:
    path = PROJECT_ROOT / "data/processed/summary_stage500.parquet"
    if not path.exists():
        path = PROJECT_ROOT / "data/processed/summary_pilot20.parquet"
    real = pd.read_parquet(path)
    SNR_TYPICAL = float(np.nanmedian(real.snr_R50R90))
except Exception:
    pass
if not np.isfinite(SNR_TYPICAL):
    SNR_TYPICAL = 200.0
SKY = sky_for_snr(SNR_TYPICAL)


def run(m, centre, q, theta, mask=None, scales=SCALES, sigma=None):
    _, _, s = measure(m.image, m.sigma if sigma is None else sigma, m.mask if mask is None else mask, centre, q, theta, scales, cfg,
                      edges=annulus_edges_for(scales, cfg))
    return s


# ---------------------------------------------------------------------------
# 1. Centring
# ---------------------------------------------------------------------------

def exp_centring():
    rows = []
    rng = np.random.default_rng(SEED + 1)
    for delta in (0.0, 0.1, 0.25, 0.5, 1.0, 1.5, 2.0):
        for psf in (None, PSF):
            for k in range(10):
                m = make_mock(SHAPE, h=H, i0=I0, centre=CENTRE, psf_fwhm_px=psf, oversample=3)
                ang = rng.uniform(0, 2 * np.pi)
                c = (CENTRE[0] + delta * np.cos(ang), CENTRE[1] + delta * np.sin(ang))
                s = run(m, c, 1.0, 0.0, sigma=np.full(SHAPE, 1e-3))   # noiseless: unit-free sigma
                rows.append({"delta_px": delta, "psf": psf is not None, "A1": s["A1_R50R90"],
                             "A2": s["A2_R50R90"]})
    df = pd.DataFrame(rows)
    g = df.groupby(["delta_px", "psf"]).agg(A1=("A1", "mean"), A1_sd=("A1", "std"), A2=("A2", "mean")).reset_index()
    eps = g.delta_px / H
    g["A1_pred"] = 2 * iv(1, eps) / iv(0, eps)
    # nucleus-finding accuracy on noisy, PSF-convolved mocks at typical S/N
    errs = []
    for k in range(200):
        c0 = (CENTRE[0] + rng.uniform(-0.5, 0.5), CENTRE[1] + rng.uniform(-0.5, 0.5))
        m = make_mock(SHAPE, h=H, i0=I0, centre=c0, psf_fwhm_px=PSF, sky_sigma=SKY, seed=SEED + 100 + k,
                      oversample=3)
        p = "preprocessing.centering."
        c = centering.find_nucleus(m.image, m.sigma, (round(c0[0]), round(c0[1])),
                                   search_px=cfg.get(p + "search_radius_arcsec") / PIX,
                                   smooth_fwhm_px=cfg.get(p + "smooth_fwhm_px"),
                                   smooth_fwhm_alt_px=cfg.get(p + "smooth_fwhm_alt_px"),
                                   box=cfg.get(p + "moment_box_px"), sigma_floor_px=cfg.get(p + "sigma_floor_px"))
        errs.append(np.hypot(c.x - c0[0], c.y - c0[1]))
    g.to_csv(OUT_T / "centring.csv", index=False)
    pd.DataFrame({"centre_error_px": errs}).to_csv(OUT_T / "centring_accuracy.csv", index=False)
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for psf, mk in ((False, "o"), (True, "s")):
        sub = g[g.psf == psf]
        ax[0].errorbar(sub.delta_px / H, sub.A1, sub.A1_sd, fmt=mk, label=f"measured, PSF={'on' if psf else 'off'}")
    x = np.linspace(0, g.delta_px.max() / H, 50)
    ax[0].plot(x, 2 * iv(1, x) / iv(0, x), "k-", label=r"$2I_1(\delta/h)/I_0(\delta/h)$")
    ax[0].set_xlabel(r"centring error $\delta/h$"); ax[0].set_ylabel(r"$\langle A_1/A_0\rangle_{R50-R90}$")
    ax[0].legend(fontsize=8)
    ax[1].hist(errs, bins=30, color="0.4")
    ax[1].set_xlabel("nucleus position error (px)"); ax[1].set_ylabel("mocks")
    ax[1].set_title(f"median {np.median(errs):.3f} px, 95% {np.quantile(errs, .95):.3f} px", fontsize=9)
    fig.tight_layout(); fig.savefig(OUT_F / "centring.png", dpi=130); plt.close(fig)
    return g, errs


# ---------------------------------------------------------------------------
# 2. Noise, and the empirical null's false-positive rate
# ---------------------------------------------------------------------------

def _prepared_for(m, q=1.0, theta=0.0):
    c = centering.Centre(x=CENTRE[0], y=CENTRE[1], sigma=0.05, sigma_stat=0.0, shift_alt=0.0,
                         offset_from_catalogue=0.0)
    g = geometry.Geometry(q=q, theta=theta, q_err=0.02, theta_err=np.radians(2), source="truth",
                          n_isophotes=0, q_sdss=q, theta_sdss=theta)
    b = Background(model=np.zeros(SHAPE), constant=0.0, plane=(0, 0, 0), rms=SKY, sector_scatter=0.0,
                   n_pixels=0, kind="plane")
    return Prepared(image=m.image, sigma=m.sigma, mask=m.mask, centre=c, geom=g, back=b, scales=SCALES)


def exp_noise():
    rows = []
    rng = np.random.default_rng(SEED + 2)
    n_null = 60
    for snr in (20, 50, 100, 200, 400):
        sky = sky_for_snr(snr)
        for a1 in (0.0, 0.02, 0.05, 0.10):
            for k in range(N_REP // 2):
                m = make_mock(SHAPE, h=H, i0=I0, a1=a1, phi1=rng.uniform(0, 2 * np.pi), centre=CENTRE,
                              psf_fwhm_px=PSF, sky_sigma=sky, seed=int(rng.integers(1 << 30)))
                prep = _prepared_for(m)
                prof, valid, s = measure(m.image, m.sigma, m.mask, CENTRE, 1.0, 0.0, SCALES, cfg, edges=EDGES)
                model = symmetric_model(prep, prof.radius, prof.a0, valid)
                null = np.array([n["A1_R50R90"] for n in
                                 null_distribution(prep, model, cfg, rng, n_null, EDGES)])
                rows.append({"snr_target": snr, "a1_true": a1, "A1": s["A1_R50R90"], "snr": s["snr_R50R90"],
                             "null_q95": np.nanquantile(null, 0.95), "null_median": np.nanmedian(null),
                             "detected": s["A1_R50R90"] > np.nanquantile(null, 0.95)})
    df = pd.DataFrame(rows)
    g = df.groupby(["snr_target", "a1_true"]).agg(
        snr=("snr", "median"), A1=("A1", "mean"), A1_sd=("A1", "std"), null_median=("null_median", "mean"),
        detected_frac=("detected", "mean"), n=("A1", "size")).reset_index()
    g["bias"] = g.A1 - g.a1_true
    g.to_csv(OUT_T / "noise.csv", index=False)
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for a1 in g.a1_true.unique():
        sub = g[g.a1_true == a1]
        ax[0].plot(sub.snr, sub.bias, "o-", label=f"$a_1$={a1}")
        ax[1].plot(sub.snr, sub.detected_frac, "o-", label=f"$a_1$={a1}")
    ax[0].axhline(0, color="k", lw=0.5); ax[0].set_xscale("log")
    ax[0].set_xlabel("S/N over R50-R90"); ax[0].set_ylabel(r"bias in $\langle A_1/A_0\rangle$")
    ax[1].axhline(0.05, color="k", ls="--", lw=0.8, label="nominal 5%")
    ax[1].set_xscale("log"); ax[1].set_xlabel("S/N over R50-R90"); ax[1].set_ylabel("fraction above own null (95%)")
    ax[0].legend(fontsize=8); ax[1].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(OUT_F / "noise.png", dpi=130); plt.close(fig)
    return g


# ---------------------------------------------------------------------------
# 3. Inclination (full geometry chain)
# ---------------------------------------------------------------------------

def exp_inclination():
    rows = []
    rng = np.random.default_rng(SEED + 3)
    gcfg = "geometry."
    for q in (1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3):
        for k in range(N_REP // 2):
            pa = rng.uniform(0, np.pi)
            a1, a2 = 0.08, 0.10
            m = make_mock(SHAPE, h=H, i0=I0, a1=a1, a2=a2, phi1=rng.uniform(0, 2 * np.pi),
                          phi2=rng.uniform(0, np.pi), axis_ratio=q, position_angle=pa, centre=CENTRE,
                          psf_fwhm_px=PSF, sky_sigma=SKY, seed=int(rng.integers(1 << 30)), oversample=3)
            fit = geometry.band_moment_geometry(
                m.image, m.mask, CENTRE, cfg.get(gcfg + "outer_r90_factor") * R90,
                cfg.get(gcfg + "outer_r90_max_factor") * R90,   # mock R90 is already a disk-plane semi-major radius
                min(q + rng.normal(0, 0.05), 1.0), pa + rng.normal(0, 0.1),
                smooth_fwhm_px=cfg.get(gcfg + "bands.smooth_fwhm_px"), n_bands=cfg.get(gcfg + "bands.n_bands"),
                n_iter=cfg.get(gcfg + "bands.n_iter"), min_pixels=cfg.get(gcfg + "bands.min_pixels"))
            s_true = run(m, CENTRE, q, pa)
            s_fit = run(m, CENTRE, fit[0], fit[1]) if fit else {"A1_R50R90": np.nan, "A2_R50R90": np.nan}
            s_flat = run(m, CENTRE, 1.0, pa)
            rows.append({"q": q, "q_fit": fit[0] if fit else np.nan,
                         "dpa_deg": np.degrees(geometry.angle_difference(fit[1], pa)) if fit else np.nan,
                         "A1_truegeom": s_true["A1_R50R90"], "A2_truegeom": s_true["A2_R50R90"],
                         "A1_fitgeom": s_fit["A1_R50R90"], "A2_fitgeom": s_fit["A2_R50R90"],
                         "A2_notdeprojected": s_flat["A2_R50R90"], "a1_true": a1, "a2_true": a2})
    df = pd.DataFrame(rows)
    g = df.groupby("q").agg(**{c: (c, "median") for c in df.columns if c != "q"},
                            A1_fitgeom_sd=("A1_fitgeom", "std"), A2_fitgeom_sd=("A2_fitgeom", "std"),
                            q_fit_sd=("q_fit", "std")).reset_index()
    g["inclination_deg"] = geometry.inclination_deg(g.q, cfg.get("geometry.q0"))
    g.to_csv(OUT_T / "inclination.csv", index=False)
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    ax[0].errorbar(g.q, g.A1_fitgeom, g.A1_fitgeom_sd, fmt="o-", label="fitted geometry")
    ax[0].plot(g.q, g.A1_truegeom, "s--", label="true geometry")
    ax[0].axhline(0.08, color="k", lw=0.6); ax[0].set_ylabel(r"$\langle A_1/A_0\rangle$ (true 0.08)")
    ax[1].errorbar(g.q, g.A2_fitgeom, g.A2_fitgeom_sd, fmt="o-", label="fitted geometry")
    ax[1].plot(g.q, g.A2_truegeom, "s--", label="true geometry")
    ax[1].plot(g.q, g.A2_notdeprojected, "^:", label="not deprojected")
    ax[1].axhline(0.10, color="k", lw=0.6); ax[1].set_ylabel(r"$\langle A_2/A_0\rangle$ (true 0.10)")
    for a in ax:
        a.axvline(cfg.get("sample.axis_ratio_min"), color="r", ls=":", lw=1)
        a.set_xlabel("axis ratio q = b/a"); a.legend(fontsize=8); a.invert_xaxis()
    fig.tight_layout(); fig.savefig(OUT_F / "inclination.png", dpi=130); plt.close(fig)
    return g


def exp_bar_inclination():
    """A bar-like m = 2 confined inside the geometry annulus, through the full geometry chain.

    The disk-wide m = 2 of exp_inclination is degenerate with ellipticity and is partly
    absorbed into the fitted q. A bar is confined to the inner disk, inside the 0.6-1.2 R90
    band used for the geometry, so it should survive. The bar here is a2 tapered as
    exp(-(R/R_bar)^4) with R_bar = 0.4 R90 in the disk plane.
    """
    rows = []
    rng = np.random.default_rng(SEED + 6)
    gcfg = "geometry."
    a2, r_bar = 0.3, 0.4 * R90
    ny, nx = SHAPE
    yy, xx = np.mgrid[0:ny, 0:nx]
    for q in (1.0, 0.8, 0.7, 0.6, 0.5, 0.4):
        for k in range(N_REP // 4):
            pa, phi2 = rng.uniform(0, np.pi), rng.uniform(0, np.pi)
            kw = dict(h=H, i0=I0, phi2=phi2, axis_ratio=q, position_angle=pa, centre=CENTRE,
                      psf_fwhm_px=PSF, oversample=3)
            base = make_mock(SHAPE, a2=0.0, **kw)
            barred = make_mock(SHAPE, a2=a2, **kw)
            dx, dy = xx - CENTRE[0], yy - CENTRE[1]
            rd = np.hypot(dx * np.cos(pa) + dy * np.sin(pa), (-dx * np.sin(pa) + dy * np.cos(pa)) / q)
            image = base.image + np.exp(-(rd / r_bar) ** 4) * (barred.image - base.image)
            image = image + rng.normal(0, SKY, SHAPE)
            sigma = np.full(SHAPE, SKY)
            mask = np.zeros(SHAPE, dtype=bool)
            fit = geometry.band_moment_geometry(
                image, mask, CENTRE, cfg.get(gcfg + "outer_r90_factor") * R90,
                cfg.get(gcfg + "outer_r90_max_factor") * R90, min(q + rng.normal(0, 0.05), 1.0),
                pa + rng.normal(0, 0.1), smooth_fwhm_px=cfg.get(gcfg + "bands.smooth_fwhm_px"),
                n_bands=cfg.get(gcfg + "bands.n_bands"), n_iter=cfg.get(gcfg + "bands.n_iter"),
                min_pixels=cfg.get(gcfg + "bands.min_pixels"))
            edges = annulus_edges_for(SCALES, cfg)
            _, _, s_true = measure(image, sigma, mask, CENTRE, q, pa, SCALES, cfg, edges=edges)
            if fit:
                _, _, s_fit = measure(image, sigma, mask, CENTRE, fit[0], fit[1], SCALES, cfg, edges=edges)
            else:
                s_fit = {"A2_max": np.nan, "is_bar": False}
            rows.append({"q": q, "q_fit": fit[0] if fit else np.nan, "A2max_truegeom": s_true["A2_max"],
                         "A2max_fitgeom": s_fit["A2_max"], "bar_flag_fitgeom": bool(s_fit["is_bar"]),
                         "bar_flag_truegeom": bool(s_true["is_bar"])})
    df = pd.DataFrame(rows)
    g = df.groupby("q").agg(q_fit=("q_fit", "median"), A2max_truegeom=("A2max_truegeom", "median"),
                            A2max_fitgeom=("A2max_fitgeom", "median"), A2max_fitgeom_sd=("A2max_fitgeom", "std"),
                            bar_recovered_fitgeom=("bar_flag_fitgeom", "mean"),
                            bar_recovered_truegeom=("bar_flag_truegeom", "mean"), n=("q_fit", "size")).reset_index()
    g.to_csv(OUT_T / "bar_inclination.csv", index=False)
    return g


def exp_recovery():
    """Amplitude recovery over the range the real galaxies span, through the full chain.

    Each mock is a lopsided exponential disk (disk-wide a1) with an inner bar (a2 tapered
    as exp(-(R/0.4 R90)^4), as in exp_bar_inclination), seen at an axis ratio drawn
    uniformly from 0.5-1.0 and a random position angle, at the sample's median S/N.
    The geometry is fitted from the image, as for the real galaxies. The grid tests
    the bias and scatter of <A1/A0> and A2_max, and the cross-talk between the two
    (does a bar raise A1, does lopsidedness raise A2_max?).
    """
    rows = []
    rng = np.random.default_rng(SEED + 7)
    gcfg = "geometry."
    r_bar = 0.4 * R90
    ny, nx = SHAPE
    yy, xx = np.mgrid[0:ny, 0:nx]
    sigma = np.full(SHAPE, SKY)
    mask = np.zeros(SHAPE, dtype=bool)
    for a1 in (0.0, 0.05, 0.10, 0.20, 0.30):
        for a2 in (0.0, 0.15, 0.30, 0.50):
            for k in range(N_REP // 4):
                q, pa = rng.uniform(0.5, 1.0), rng.uniform(0, np.pi)
                kw = dict(h=H, i0=I0, a1=a1, phi1=rng.uniform(0, 2 * np.pi), phi2=rng.uniform(0, np.pi),
                          axis_ratio=q, position_angle=pa, centre=CENTRE, psf_fwhm_px=PSF, oversample=3)
                base = make_mock(SHAPE, a2=0.0, **kw)
                if a2 > 0:
                    barred = make_mock(SHAPE, a2=a2, **kw)
                    dx, dy = xx - CENTRE[0], yy - CENTRE[1]
                    rd = np.hypot(dx * np.cos(pa) + dy * np.sin(pa), (-dx * np.sin(pa) + dy * np.cos(pa)) / q)
                    image = base.image + np.exp(-(rd / r_bar) ** 4) * (barred.image - base.image)
                else:
                    image = base.image.copy()
                image = image + rng.normal(0, SKY, SHAPE)
                fit = geometry.band_moment_geometry(
                    image, mask, CENTRE, cfg.get(gcfg + "outer_r90_factor") * R90,
                    cfg.get(gcfg + "outer_r90_max_factor") * R90, min(q + rng.normal(0, 0.05), 1.0),
                    pa + rng.normal(0, 0.1), smooth_fwhm_px=cfg.get(gcfg + "bands.smooth_fwhm_px"),
                    n_bands=cfg.get(gcfg + "bands.n_bands"), n_iter=cfg.get(gcfg + "bands.n_iter"),
                    min_pixels=cfg.get(gcfg + "bands.min_pixels"))
                if not fit:
                    rows.append({"a1_true": a1, "a2_true": a2, "q": q, "A1": np.nan, "A2max": np.nan})
                    continue
                _, _, s = measure(image, sigma, mask, CENTRE, fit[0], fit[1], SCALES, cfg, edges=EDGES)
                rows.append({"a1_true": a1, "a2_true": a2, "q": q, "A1": s["A1_R50R90"], "A2max": s["A2_max"],
                             "is_bar": bool(s["is_bar"])})
    df = pd.DataFrame(rows)
    df.to_csv(OUT_T / "recovery_mocks.csv", index=False)
    g = df.groupby(["a1_true", "a2_true"]).agg(
        A1=("A1", "median"), A1_sd=("A1", "std"), A2max=("A2max", "median"), A2max_sd=("A2max", "std"),
        bar_flag=("is_bar", "mean"), n=("A1", "count")).reset_index()
    g["A1_bias"] = g.A1 - g.a1_true
    g.to_csv(OUT_T / "recovery.csv", index=False)
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for a2 in g.a2_true.unique():
        sub = g[g.a2_true == a2]
        ax[0].errorbar(sub.a1_true + 0.003 * a2 * 10, sub.A1, sub.A1_sd, fmt="o-", ms=4,
                       label=f"bar $a_2$={a2}")
    lim = [0, 0.33]
    ax[0].plot(lim, lim, "k-", lw=0.6)
    ax[0].set_xlabel(r"injected $a_1$"); ax[0].set_ylabel(r"recovered $\langle A_1/A_0\rangle$ (R50-R90)")
    for a1 in g.a1_true.unique():
        sub = g[g.a1_true == a1]
        ax[1].errorbar(sub.a2_true + 0.002 * a1 * 10, sub.A2max, sub.A2max_sd, fmt="o-", ms=4,
                       label=f"$a_1$={a1}")
    ax[1].plot([0, 0.55], [0, 0.55], "k-", lw=0.6)
    ax[1].set_xlabel(r"injected bar $a_2$"); ax[1].set_ylabel(r"recovered $A_{2,\max}$")
    for a in ax:
        a.legend(fontsize=8)
    fig.suptitle("Recovery through the full chain: fitted geometry, q = 0.5-1.0, median S/N", fontsize=10)
    fig.tight_layout(); fig.savefig(OUT_F / "recovery.png", dpi=130); plt.close(fig)
    return g


# ---------------------------------------------------------------------------
# 4. Resolution / PSF
# ---------------------------------------------------------------------------

def exp_resolution():
    rows = []
    rng = np.random.default_rng(SEED + 4)
    for S in (2.0, 3.0, 4.0, 6.0, 8.0, 10.0, 15.0):
        fwhm = 2 * R50 / S
        sc = Scales(r50=R50, r90=R90, h=H, psf_fwhm=fwhm)
        for k in range(N_REP // 2):
            a1, a2 = 0.08, 0.10
            m = make_mock(SHAPE, h=H, i0=I0, a1=a1, a2=a2, phi1=rng.uniform(0, 2 * np.pi),
                          phi2=rng.uniform(0, np.pi), centre=CENTRE, psf_fwhm_px=fwhm, sky_sigma=SKY,
                          seed=int(rng.integers(1 << 30)), oversample=3)
            s = run(m, CENTRE, 1.0, 0.0, scales=sc)
            rows.append({"S": S, "A1": s["A1_R50R90"], "A2": s["A2_R50R90"], "A2max": s["A2_max"],
                         "A1_15_25h": s["A1_15_25h"]})
    df = pd.DataFrame(rows)
    g = df.groupby("S").agg(A1=("A1", "median"), A1_sd=("A1", "std"), A2=("A2", "median"),
                            A2_sd=("A2", "std"), A1_15_25h=("A1_15_25h", "median")).reset_index()
    g["A1_ratio"] = g.A1 / 0.08
    g["A2_ratio"] = g.A2 / 0.10
    g.to_csv(OUT_T / "resolution.csv", index=False)
    fig, ax = plt.subplots(figsize=(5.5, 4))
    ax.errorbar(g.S, g.A1_ratio, g.A1_sd / 0.08, fmt="o-", label="$m=1$")
    ax.errorbar(g.S, g.A2_ratio, g.A2_sd / 0.10, fmt="s-", label="$m=2$")
    ax.axhline(1, color="k", lw=0.6)
    ax.axvline(cfg.get("sample.resolution_S_min"), color="r", ls=":", lw=1, label="sample cut S = 4")
    ax.set_xlabel(r"resolution $S = 2R_{50}/\mathrm{FWHM}$"); ax.set_ylabel("recovered / injected")
    ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(OUT_F / "resolution.png", dpi=130); plt.close(fig)
    return g


# ---------------------------------------------------------------------------
# 5. Foreground contamination
# ---------------------------------------------------------------------------

def exp_contamination():
    rows = []
    rng = np.random.default_rng(SEED + 5)
    disk_flux = 2 * np.pi * I0 * H ** 2
    for kind, fwhm in (("star", 0.0), ("companion", 2.5 * PSF)):
        for frac in (0.005, 0.02, 0.05):
            for k in range(N_REP // 4):
                ang = rng.uniform(0, 2 * np.pi)
                r = rng.uniform(R50, R90)
                src = Contaminant(CENTRE[0] + r * np.cos(ang), CENTRE[1] + r * np.sin(ang), frac * disk_flux, fwhm)
                seed = int(rng.integers(1 << 30))
                m = make_mock(SHAPE, h=H, i0=I0, a1=0.05, phi1=rng.uniform(0, 2 * np.pi), centre=CENTRE,
                              psf_fwhm_px=PSF, sky_sigma=SKY, seed=seed, contaminants=[src])
                clean = make_mock(SHAPE, h=H, i0=I0, a1=0.05, phi1=m.truth.phi1, centre=CENTRE,
                                  psf_fwhm_px=PSF, sky_sigma=SKY, seed=seed)
                base = run(clean, CENTRE, 1.0, 0.0)
                radius = 2 * PSF + (fwhm if fwhm else 0)
                for quality, kw in (("none", {}), ("correct", {}), ("offset", {"offset_px": 0.5 * radius}),
                                    ("undersized", {"radius_scale": 0.5})):
                    mk = contaminant_mask(m.truth, radius, quality=quality, **kw)
                    s = run(m, CENTRE, 1.0, 0.0, mask=mk)
                    rows.append({"kind": kind, "flux_frac": frac, "mask": quality,
                                 "dA1": s["A1_R50R90"] - base["A1_R50R90"],
                                 "dA2": s["A2_R50R90"] - base["A2_R50R90"]})
    df = pd.DataFrame(rows)
    g = df.groupby(["kind", "flux_frac", "mask"]).agg(dA1=("dA1", "median"), dA1_sd=("dA1", "std"),
                                                       dA2=("dA2", "median")).reset_index()
    g.to_csv(OUT_T / "contamination.csv", index=False)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
    for ax, kind in zip(axes, ("star", "companion")):
        for mask, mk in (("none", "o"), ("correct", "s"), ("offset", "^"), ("undersized", "v")):
            sub = g[(g.kind == kind) & (g["mask"] == mask)]
            ax.errorbar(sub.flux_frac, sub.dA1, sub.dA1_sd, fmt=mk + "-", label=mask)
        ax.set_xscale("log"); ax.axhline(0, color="k", lw=0.5)
        ax.set_xlabel("contaminant flux / disk flux"); ax.set_title(kind)
    axes[0].set_ylabel(r"$\Delta\langle A_1/A_0\rangle$"); axes[0].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(OUT_F / "contamination.png", dpi=130); plt.close(fig)
    return g


if __name__ == "__main__":
    pd.DataFrame([{"h_px": H, "r50_px": R50, "r90_px": R90, "psf_fwhm_px": PSF, "shape": SHAPE[0],
                   "snr_typical": SNR_TYPICAL, "sky_sigma": SKY, "n_annuli": len(EDGES) - 1}]).to_csv(
        OUT_T / "typical_galaxy.csv", index=False)
    only = set(sys.argv[1:])
    for name, fn in (("centring", exp_centring), ("resolution", exp_resolution),
                     ("inclination", exp_inclination), ("bar_inclination", exp_bar_inclination), ("recovery", exp_recovery),
                     ("contamination", exp_contamination),
                     ("noise", exp_noise)):
        if only and name not in only:
            continue
        result = fn()
        table = result[0] if isinstance(result, tuple) else result
        print(f"--- {name}\n{table.round(4).to_string()}", flush=True)
