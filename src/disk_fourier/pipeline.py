"""Per-galaxy pipeline: preprocessing, measurement, Monte Carlo and null.

``preprocess`` turns a raw cutout into a background-subtracted image, a mask,
a nucleus centre and a disk geometry. ``measure`` runs the Fourier
decomposition and summary statistics for a given centre and geometry, and is
the single function used for real galaxies, Monte Carlo realisations,
symmetric-mock nulls and synthetic validation alike, so all of them share one
code path.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from astropy.stats import sigma_clipped_stats

from . import background as bg
from . import centering, geometry, masking, metrics
from .fourier import measure_profile
from .synthetic import disk_plane_coordinates

SUMMARY_KEYS = (
    "A1_R50R90", "A1_R50R90_ivw", "A1_15_25h", "A1_grad", "phi1_coherence",
    "A2_R50R90", "A2_max", "R_A2_max", "is_bar", "bar_length",
    "valid_frac_R50R90", "n_valid_R50R90", "snr_R50R90", "chi2_median",
)


@dataclass
class Scales:
    """Radii in pixels."""
    r50: float
    r90: float
    h: float
    psf_fwhm: float


@dataclass
class Prepared:
    image: np.ndarray          # background-subtracted
    sigma: np.ndarray
    mask: np.ndarray           # True = masked
    centre: centering.Centre
    geom: geometry.Geometry
    back: bg.Background
    scales: Scales
    flags: dict = field(default_factory=dict)
    target: np.ndarray | None = None
    star_xy: list = field(default_factory=list)
    mask_parts: dict = field(default_factory=dict)   # segments / companions / stars, for auditing


# ---------------------------------------------------------------------------
# Measurement
# ---------------------------------------------------------------------------


def annulus_edges_for(scales: Scales, cfg) -> np.ndarray:
    r_min = cfg.get("fourier.annuli.r_min_psf_factor") * scales.psf_fwhm
    r_max = cfg.get("fourier.annuli.r_max_r90_factor") * scales.r90
    return metrics.hybrid_edges(r_min, r_max, cfg.get("fourier.annuli.width_px"),
                                cfg.get("fourier.annuli.dlnr"))


def measure(image, sigma, mask, centre_xy, q, theta, scales: Scales, cfg, *, edges=None):
    """Fourier profile and summary statistics for one image and geometry."""
    if edges is None:
        edges = annulus_edges_for(scales, cfg)
    ny, nx = image.shape
    half = int(np.ceil(edges[-1])) + 3
    x0, y0 = int(round(centre_xy[0])), int(round(centre_xy[1]))
    ys = slice(max(y0 - half, 0), min(y0 + half + 1, ny))
    xs = slice(max(x0 - half, 0), min(x0 + half + 1, nx))
    sub = image[ys, xs]
    sub_sigma = sigma[ys, xs]
    sub_mask = mask[ys, xs]
    c = (centre_xy[0] - xs.start, centre_xy[1] - ys.start)
    radius, azimuth = disk_plane_coordinates(sub.shape, c, float(np.clip(q, 0.05, 1.0)), theta)
    prof = measure_profile(
        sub, radius, azimuth, edges, cfg.get("fourier.m_max"), sigma_map=sub_sigma, mask=sub_mask,
        min_pixels=cfg.get("fourier.min_pixels_per_annulus"),
        min_coverage=cfg.get("fourier.min_azimuthal_coverage"),
        max_gap=np.radians(cfg.get("fourier.max_azimuthal_gap_deg")))
    # annulus S/N cut, applied here so the engine stays threshold-free
    valid = prof.valid.copy()
    with np.errstate(divide="ignore", invalid="ignore"):
        snr_ann = prof.a0 / prof.a0_err
    valid &= np.nan_to_num(snr_ann, nan=0.0) >= cfg.get("fourier.min_snr_per_annulus")

    usable = ~sub_mask & np.isfinite(sub) & np.isfinite(sub_sigma)
    ring = usable & (radius >= scales.r50) & (radius < scales.r90)
    snr = float(sub[ring].sum() / np.sqrt((sub_sigma[ring] ** 2).sum())) if ring.any() else np.nan

    summary = summarise(prof.radius, prof.normalised, prof.normalised_err, prof.phase,
                        valid, prof.r_inner, prof.r_outer, scales, cfg)
    summary["snr_R50R90"] = snr
    summary["chi2_median"] = float(np.nanmedian(prof.chi2_per_dof[valid])) if valid.any() else np.nan
    return prof, valid, summary


def summarise(radius, norm, norm_err, phase, valid, r_inner, r_outer, scales: Scales, cfg) -> dict:
    a1, a2 = norm[:, 0], norm[:, 1]
    r50, r90 = scales.r50, scales.r90
    in_range = (radius >= r50) & (radius <= r90)
    n_range = int(in_range.sum())
    n_valid = int((in_range & valid).sum())
    frac = n_valid / n_range if n_range else 0.0
    out = {"valid_frac_R50R90": frac, "n_valid_R50R90": n_valid}
    ok = frac >= cfg.get("fourier.metrics.min_valid_annulus_fraction") and n_valid >= 2
    if ok:
        out["A1_R50R90"] = metrics.range_mean_lnr(radius, a1, valid, r50, r90)
        out["A1_R50R90_ivw"] = metrics.range_mean_ivw(radius, a1, norm_err[:, 0], valid, r50, r90)
        out["A1_grad"] = metrics.gradient_lnr(radius, a1, valid, r50, r90)
        out["phi1_coherence"] = metrics.phase_coherence(radius, phase[:, 0], valid, r50, r90, 1)
        out["A2_R50R90"] = metrics.range_mean_lnr(radius, a2, valid, r50, r90)
    else:
        for k in ("A1_R50R90", "A1_R50R90_ivw", "A1_grad", "phi1_coherence", "A2_R50R90"):
            out[k] = np.nan
    lo_h, hi_h = (f * scales.h for f in cfg.get("fourier.metrics.a1_secondary_range_h"))
    out["A1_15_25h"] = metrics.range_mean_lnr(radius, a1, valid, lo_h, hi_h)
    amax, ramax, kmax = metrics.a2_max(radius, a2, valid, 0.0, r90)
    out["A2_max"], out["R_A2_max"] = amax, ramax
    is_bar, length = metrics.bar_from_profile(
        radius, a2, phase[:, 1], valid, kmax, a2_min=cfg.get("fourier.metrics.bar_a2_min"),
        tol_deg=cfg.get("fourier.metrics.bar_phase_tolerance_deg"),
        min_annuli=cfg.get("fourier.metrics.bar_min_annuli"),
        min_extent=cfg.get("fourier.metrics.bar_min_extent_psf") * scales.psf_fwhm,
        r_limit=1.5 * r90)
    out["is_bar"], out["bar_length"] = is_bar, length
    return out


# ---------------------------------------------------------------------------
# Preprocessing
# ---------------------------------------------------------------------------


def preprocess(image, sigma, wcs, row, gaia, cfg, pixel_scale: float) -> Prepared:
    """Background, masks, nucleus and geometry for one cutout.

    `row` needs ra, dec, petroR50_r, petroR90_r, expRad_r, expAB_r, expPhi_r
    and psffwhm_r; `gaia` is a DataFrame of Gaia sources in the stamp (may be
    empty).
    """
    p = "preprocessing."
    flags: dict = {}
    scales = Scales(r50=row.petroR50_r / pixel_scale, r90=row.petroR90_r / pixel_scale,
                    h=row.expRad_r / cfg.get("geometry.exp_rad_to_h") / pixel_scale,
                    psf_fwhm=row.psffwhm_r / pixel_scale)
    xcat, ycat = (float(v) for v in wcs.world_to_pixel_values(row.ra, row.dec))

    finite = np.isfinite(image)
    _, _, rms0 = sigma_clipped_stats(image[finite], sigma=3.0, maxiters=5)
    centre0 = centering.find_nucleus(
        image, sigma, (xcat, ycat), search_px=cfg.get(p + "centering.search_radius_arcsec") / pixel_scale,
        smooth_fwhm_px=cfg.get(p + "centering.smooth_fwhm_px"),
        smooth_fwhm_alt_px=cfg.get(p + "centering.smooth_fwhm_alt_px"),
        box=cfg.get(p + "centering.moment_box_px"), sigma_floor_px=cfg.get(p + "centering.sigma_floor_px"))

    segmap, smooth = masking.segment(image, rms0, smooth_fwhm_px=cfg.get(p + "masking.smooth_fwhm_px"),
                             threshold_sigma=cfg.get(p + "masking.detect_threshold_sigma"),
                             npixels=cfg.get(p + "masking.detect_npixels"))
    target, others = masking.source_masks(segmap, (centre0.x, centre0.y), cfg.get(p + "masking.n_dilate_px"))
    flags["target_segment_found"] = bool(target.any())

    q_sdss = float(np.clip(row.expAB_r, 0.05, 1.0))
    theta_sdss = geometry.sky_pa_to_image_theta(wcs, centre0.x, centre0.y, float(np.mod(row.expPhi_r, 180.0)))
    m = p + "masking."
    companions, n_comp = masking.companion_mask(
        smooth, target, (centre0.x, centre0.y), q_sdss, theta_sdss,
        npixels=cfg.get(m + "detect_npixels"), nlevels=cfg.get(m + "deblend_nlevels"),
        contrast=cfg.get(m + "deblend_contrast"), contrast_min=cfg.get(m + "companion_contrast_min"),
        protect_px=cfg.get(m + "gaia.nucleus_exclusion_arcsec") / pixel_scale,
        n_dilate_px=cfg.get(m + "n_dilate_px"), core_contrast=cfg.get(m + "companion_core_contrast"),
        trim_within_px=scales.r90 / np.sqrt(q_sdss))   # trim only intruders whose peak lies on the disk
    flags["n_companions_masked"] = n_comp
    segments_only = others.copy()
    others = others | companions
    rell, _ = bg.elliptical_radius(image.shape, (centre0.x, centre0.y), q_sdss, theta_sdss)
    exclusion = rell < cfg.get(p + "background.exclude_r90_factor") * scales.r90 / np.sqrt(q_sdss)
    back = bg.fit_background(image, others | target, exclusion,
                             clip_sigma=cfg.get(p + "background.sigma_clip_sigma"),
                             maxiters=cfg.get(p + "background.sigma_clip_maxiters"),
                             min_pixels=cfg.get(p + "background.min_background_pixels"),
                             n_sectors=cfg.get(p + "background.sector_count"),
                             kind=cfg.get(p + "background.model"))
    image_bs = image - back.model

    # Gaia stars
    stars = np.zeros(image.shape, dtype=bool)
    star_xy = []
    n_hii = 0
    if cfg.get(p + "masking.gaia.enabled") and gaia is not None and len(gaia):
        gx, gy = wcs.world_to_pixel_values(gaia.ra.values, gaia.dec.values)
        pm_err = np.sqrt((gaia.pmra.values * gaia.pmra_error.values) ** 2 +
                         (gaia.pmdec.values * gaia.pmdec_error.values) ** 2) / np.where(
                             gaia.pm.values > 0, gaia.pm.values, np.nan)
        star = masking.is_star(gaia.parallax_over_error.values, gaia.pm.values, pm_err,
                               plx_min=cfg.get(p + "masking.gaia.parallax_over_error_min"),
                               pm_min=cfg.get(p + "masking.gaia.pm_significance_min"))
        # RD35: on the disk, Gaia can detect bright knots and give them spurious proper motions.
        # There a source is a star only with a >5 sigma parallax, or if it also stands well
        # above the disk at its radius, as a foreground star bright enough to matter does.
        xi0 = np.clip(np.round(gx).astype(int), 0, image.shape[1] - 1)
        yi0 = np.clip(np.round(gy).astype(int), 0, image.shape[0] - 1)
        in_frame = (gx >= 0) & (gx < image.shape[1]) & (gy >= 0) & (gy < image.shape[0])
        on_disk = in_frame & target[yi0, xi0]
        if on_disk.any():
            prof = masking.disk_profile(smooth, target, rell)
            contrast = smooth[yi0, xi0] / prof(rell[yi0, xi0])
            strong_plx = np.nan_to_num(gaia.parallax_over_error.values) > cfg.get(p + "masking.gaia.in_disk_parallax_over_error_min")
            stands_out = ~(contrast < cfg.get(p + "masking.gaia.in_disk_contrast_min"))
            demoted = star & on_disk & ~strong_plx & ~stands_out
            flags["n_gaia_demoted"] = int(demoted.sum())
            star = star & ~demoted
        else:
            flags["n_gaia_demoted"] = 0
        d_nuc = np.hypot(gx - centre0.x, gy - centre0.y) * pixel_scale
        on_nucleus = d_nuc < cfg.get(p + "masking.gaia.nucleus_exclusion_arcsec")
        use = star & ~on_nucleus
        g = "masking.gaia."
        radii = masking.star_radius_px(gaia.phot_g_mean_mag.values[use], scales.psf_fwhm,
                                       k_fwhm=cfg.get(p + g + "star_mask_k_fwhm"),
                                       g_ref=cfg.get(p + g + "star_mask_g_ref"),
                                       min_fwhm=cfg.get(p + g + "star_mask_min_fwhm"),
                                       max_px=cfg.get(p + g + "star_mask_max_px"))
        stars = masking.circle_mask(image.shape, gx[use], gy[use], radii)
        star_xy = list(zip(gx[use], gy[use], radii))
        inside = (gx >= 0) & (gx < image.shape[1]) & (gy >= 0) & (gy < image.shape[0])
        xi = np.clip(np.round(gx).astype(int), 0, image.shape[1] - 1)
        yi = np.clip(np.round(gy).astype(int), 0, image.shape[0] - 1)
        n_hii = int((~star & ~on_nucleus & inside & target[yi, xi]).sum())
        flags["n_stars_on_target"] = int((use & inside & target[yi, xi]).sum())
    flags["n_hii_candidates"] = n_hii
    mask = others | stars | ~finite | ~np.isfinite(sigma)

    centre = centering.find_nucleus(
        np.where(mask, np.nan, image_bs), sigma, (centre0.x, centre0.y),
        search_px=cfg.get(p + "centering.search_radius_arcsec") / pixel_scale,
        smooth_fwhm_px=cfg.get(p + "centering.smooth_fwhm_px"),
        smooth_fwhm_alt_px=cfg.get(p + "centering.smooth_fwhm_alt_px"),
        box=cfg.get(p + "centering.moment_box_px"), sigma_floor_px=cfg.get(p + "centering.sigma_floor_px"))
    centre.offset_from_catalogue = float(np.hypot(centre.x - xcat, centre.y - ycat))
    flags["centre_offset_arcsec"] = centre.offset_from_catalogue * pixel_scale
    flags["centre_offset_large"] = flags["centre_offset_arcsec"] > cfg.get(p + "centering.max_offset_arcsec")

    # geometry
    gcfg = "geometry."
    sma_min = cfg.get(gcfg + "outer_r90_factor") * scales.r90 / np.sqrt(q_sdss)
    sma_max = cfg.get(gcfg + "outer_r90_max_factor") * scales.r90 / np.sqrt(q_sdss)
    fit = geometry.band_moment_geometry(image_bs, mask, (centre.x, centre.y), sma_min, sma_max,
                                        q_sdss, theta_sdss,
                                        smooth_fwhm_px=cfg.get(gcfg + "bands.smooth_fwhm_px"),
                                        n_bands=cfg.get(gcfg + "bands.n_bands"),
                                        n_iter=cfg.get(gcfg + "bands.n_iter"),
                                        min_pixels=cfg.get(gcfg + "bands.min_pixels"))
    if fit is not None and fit[4] >= cfg.get(gcfg + "bands.min_bands"):
        q, theta, q_err, theta_err, n_iso = fit
        geom = geometry.Geometry(q=min(q, 1.0), theta=theta, q_err=max(q_err, 0.01),
                                 theta_err=max(theta_err, np.radians(1.0)), source="band_moments",
                                 n_isophotes=n_iso, q_sdss=q_sdss, theta_sdss=theta_sdss)
    else:
        geom = geometry.Geometry(q=q_sdss, theta=theta_sdss, q_err=0.05, theta_err=np.radians(5.0),
                                 source="sdss", n_isophotes=0 if fit is None else fit[4],
                                 q_sdss=q_sdss, theta_sdss=theta_sdss)
    dpa_tol, dq_tol = cfg.get(gcfg + "pa_q_tolerance_vs_sdss")
    dpa = np.degrees(geometry.angle_difference(geom.theta, theta_sdss))
    flags["dPA_vs_sdss_deg"] = dpa
    flags["dq_vs_sdss"] = geom.q - q_sdss
    flags["geometry_disagrees"] = bool((dpa > dpa_tol and geom.q < 0.9) or abs(geom.q - q_sdss) > dq_tol)
    incl = float(geometry.inclination_deg(geom.q, cfg.get("geometry.q0")))
    flags["inclination_deg_measured"] = incl
    flags["too_inclined"] = incl > cfg.get(gcfg + "inclination_max_deg")
    flags["masked_frac_R90"] = float(mask[rell < scales.r90 / np.sqrt(q_sdss)].mean())
    return Prepared(image=image_bs, sigma=sigma, mask=mask, centre=centre, geom=geom, back=back,
                    scales=scales, flags=flags, target=target, star_xy=star_xy,
                    mask_parts={"segments": segments_only, "companions": companions, "stars": stars})


# ---------------------------------------------------------------------------
# Monte Carlo and the empirical null
# ---------------------------------------------------------------------------


def _perturbed_geometry(prep: Prepared, rng, cfg):
    mc = "validation.monte_carlo."
    cx, cy = prep.centre.x, prep.centre.y
    if cfg.get(mc + "perturb_centre"):
        cx += rng.normal(0, prep.centre.sigma / np.sqrt(2))
        cy += rng.normal(0, prep.centre.sigma / np.sqrt(2))
    q, theta = prep.geom.q, prep.geom.theta
    if cfg.get(mc + "perturb_geometry"):
        q = float(np.clip(q + rng.normal(0, prep.geom.q_err), 0.2, 1.0))
        theta = theta + rng.normal(0, prep.geom.theta_err)
    return (cx, cy), q, theta


def monte_carlo(prep: Prepared, cfg, rng, n: int, edges) -> list[dict]:
    """Perturb noise, centre, geometry and background together (methods 7.4)."""
    mc = "validation.monte_carlo."
    out = []
    for _ in range(n):
        img = prep.image
        if cfg.get(mc + "perturb_noise"):
            img = img + rng.normal(0, 1, img.shape) * np.nan_to_num(prep.sigma)
        if cfg.get(mc + "perturb_background") and np.isfinite(prep.back.sector_scatter):
            img = img - rng.normal(0, prep.back.sector_scatter)
        c, q, theta = _perturbed_geometry(prep, rng, cfg)
        _, _, s = measure(img, prep.sigma, prep.mask, c, q, theta, prep.scales, cfg, edges=edges)
        out.append(s)
    return out


def symmetric_model(prep: Prepared, prof_radius, a0, valid) -> np.ndarray:
    """Axisymmetric model image from the galaxy's own A0(R) profile.

    It inherits the galaxy's PSF-convolved light distribution, inclination and
    S/N, so a symmetric mock built from it is matched to the galaxy by
    construction (RD8).
    """
    radius, _ = disk_plane_coordinates(prep.image.shape, (prep.centre.x, prep.centre.y),
                                       prep.geom.q, prep.geom.theta)
    good = valid & np.isfinite(a0)
    if good.sum() < 2:
        return np.full(prep.image.shape, np.nan)
    r, v = prof_radius[good], a0[good]
    model = np.interp(radius, r, v, left=v[0], right=v[-1])
    # beyond the last annulus the light keeps falling: continue exponentially
    outer = radius > r[-1]
    if good.sum() >= 3 and v[-1] > 0 and v[-2] > v[-1]:
        h_out = (r[-1] - r[-2]) / np.log(v[-2] / v[-1])
        model[outer] = v[-1] * np.exp(-(radius[outer] - r[-1]) / h_out)
    return model


def null_distribution(prep: Prepared, model: np.ndarray, cfg, rng, n: int, edges) -> list[dict]:
    """Measure n symmetric mocks with the galaxy's noise, mask and observational errors."""
    out = []
    sig = np.nan_to_num(prep.sigma)
    for _ in range(n):
        img = model + rng.normal(0, 1, model.shape) * sig
        if np.isfinite(prep.back.sector_scatter):
            img = img - rng.normal(0, prep.back.sector_scatter)
        c, q, theta = _perturbed_geometry(prep, rng, cfg)
        _, _, s = measure(img, prep.sigma, prep.mask, c, q, theta, prep.scales, cfg, edges=edges)
        out.append(s)
    return out
