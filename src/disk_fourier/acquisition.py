"""SDSS DR17 image acquisition and cutouts.

- Frame URLs are built from run, rerun, camcol and field with the template in
  the configuration (verified by hand against the DR17 Science Archive Server).
- Downloads use timeouts, retries with exponential backoff and a global rate
  limit.
- Each galaxy gets a stamp of the calibrated image (nanomaggies per pixel) and
  a per-pixel sigma map built from the SDSS frame data model; frames are
  deleted after cutting when ``keep_frames`` is false, and the URL manifest is
  kept so anything can be fetched again.
"""

from __future__ import annotations

import bz2
import hashlib
import io
import threading
import time
import urllib.error
import urllib.request
from dataclasses import dataclass

import numpy as np
from astropy.io import fits
from astropy.nddata import Cutout2D
from astropy.wcs import WCS
from scipy.interpolate import RectBivariateSpline

# ---------------------------------------------------------------------------
# URLs and downloading
# ---------------------------------------------------------------------------


def frame_url(pattern: str, band: str, run: int, rerun: int, camcol: int, field: int) -> str:
    """Fill the frame URL template. The template is a ``str.format`` pattern."""
    return pattern.format(band=band, run=int(run), rerun=int(rerun),
                          camcol=int(camcol), field=int(field))


class RateLimiter:
    """Allow at most `rate` calls per second across threads."""

    def __init__(self, rate: float) -> None:
        if rate <= 0:
            raise ValueError("rate must be positive")
        self.interval = 1.0 / rate
        self._lock = threading.Lock()
        self._next = 0.0

    def wait(self) -> None:
        with self._lock:
            now = time.monotonic()
            delay = self._next - now
            self._next = max(now, self._next) + self.interval
        if delay > 0:
            time.sleep(delay)


def download_bytes(url: str, *, timeout: float, retries: int, backoff: float,
                   limiter: RateLimiter | None = None) -> bytes:
    """GET a URL with retries and exponential backoff; raise after `retries`."""
    last: Exception | None = None
    for attempt in range(retries + 1):
        if limiter is not None:
            limiter.wait()
        try:
            with urllib.request.urlopen(url, timeout=timeout) as response:
                return response.read()
        except (urllib.error.URLError, TimeoutError, ConnectionError) as error:
            last = error
            if isinstance(error, urllib.error.HTTPError) and error.code == 404:
                break
            time.sleep(backoff * (2 ** attempt))
    raise RuntimeError(f"download failed after {retries + 1} attempts: {url}: {last}")


# ---------------------------------------------------------------------------
# The frame data model
# ---------------------------------------------------------------------------


@dataclass
class Frame:
    image: np.ndarray        # calibrated, sky-subtracted, nanomaggies per pixel
    sigma: np.ndarray        # per-pixel standard deviation, nanomaggies
    wcs: WCS
    header: fits.Header


def read_frame(raw: bytes, gain: float, dark_variance: float) -> Frame:
    """Decode a ``frame-*.fits.bz2`` and build its sigma map.

    Follows the SDSS ``frame`` data model: HDU1 is the calibration vector
    (nanomaggies per count, one value per column) and HDU2 the sky in counts
    on a coarse grid with interpolation coordinates. Then

        counts  = image / calib + sky
        sigma   = calib * sqrt(counts / gain + darkVariance)
    """
    data = bz2.decompress(raw) if raw[:3] == b"BZh" else raw
    with fits.open(io.BytesIO(data)) as hdul:
        image = np.asarray(hdul[0].data, dtype=np.float64)
        header = hdul[0].header.copy()
        calib = np.asarray(hdul[1].data, dtype=np.float64)
        sky_table = hdul[2].data
        allsky = np.asarray(sky_table["ALLSKY"][0], dtype=np.float64)
        xinterp = np.asarray(sky_table["XINTERP"][0], dtype=np.float64)
        yinterp = np.asarray(sky_table["YINTERP"][0], dtype=np.float64)
    sky = sky_image(allsky, xinterp, yinterp)
    calib_image = np.broadcast_to(calib[np.newaxis, :], image.shape)
    counts = image / calib_image + sky
    variance_counts = np.clip(counts, 0.0, None) / gain + dark_variance
    sigma = calib_image * np.sqrt(variance_counts)
    return Frame(image=image, sigma=sigma, wcs=WCS(header), header=header)


def sky_image(allsky: np.ndarray, xinterp: np.ndarray, yinterp: np.ndarray) -> np.ndarray:
    """Bilinearly interpolate the coarse sky grid onto the frame pixels.

    ``allsky`` is indexed [y, x] on the coarse grid; ``xinterp``/``yinterp``
    give, for every frame column/row, its fractional coarse-grid coordinate.
    Coordinates outside the grid are clamped to its edge, as in the SDSS
    reference implementation.
    """
    ny, nx = allsky.shape
    spline = RectBivariateSpline(np.arange(ny), np.arange(nx), allsky, kx=1, ky=1)
    yy = np.clip(yinterp, 0, ny - 1)
    xx = np.clip(xinterp, 0, nx - 1)
    return spline(yy, xx, grid=True)


def make_cutout(frame: Frame, ra: float, dec: float, size_px: int) -> tuple[np.ndarray, np.ndarray, WCS, float]:
    """Cut a square stamp centred on (ra, dec); pixels off the frame are NaN.

    Returns image, sigma, the stamp WCS and the fraction of the stamp that fell
    off the frame.
    """
    from astropy.coordinates import SkyCoord
    import astropy.units as u

    position = SkyCoord(ra * u.deg, dec * u.deg)
    cut = Cutout2D(frame.image, position, (size_px, size_px), wcs=frame.wcs,
                   mode="partial", fill_value=np.nan, copy=True)
    cut_sigma = Cutout2D(frame.sigma, position, (size_px, size_px), wcs=frame.wcs,
                         mode="partial", fill_value=np.nan, copy=True)
    off = float(np.mean(~np.isfinite(cut.data)))
    return cut.data, cut_sigma.data, cut.wcs, off


def cutout_size(r90_arcsec: float, factor: float, min_px: int, pixel_scale: float) -> int:
    """Full stamp size in pixels: odd, at least `min_px`, ``2 * factor * R90``."""
    half = int(np.ceil(factor * r90_arcsec / pixel_scale))
    size = max(2 * half + 1, int(min_px))
    return size if size % 2 == 1 else size + 1


def pixel_scale_from_wcs(wcs: WCS) -> float:
    """Mean pixel scale in arcsec from the WCS CD matrix."""
    from astropy.wcs.utils import proj_plane_pixel_scales
    return float(np.mean(proj_plane_pixel_scales(wcs)) * 3600.0)


def sha256(raw: bytes) -> str:
    return hashlib.sha256(raw).hexdigest()
