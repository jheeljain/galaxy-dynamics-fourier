"""Catalogue acquisition and the master galaxy table.

WHAT THIS DOES
    Downloads the external catalogues, queries SDSS DR17, joins the two, and
    derives the physical quantities the analysis needs. The product is one
    table, `data/processed/master_catalog.parquet`, with a data dictionary.

WHY IT IS SEPARATE FROM EVERYTHING ELSE
    This is the only module that reaches out to the network. Keeping it apart
    means the science code can be tested without a connection, and it means
    every external dependency is visible in one place.

PROVENANCE
    Every download records its URL, retrieval date, byte size and SHA-256 in
    `data/README.md`. Files already present with a matching checksum are not
    re-fetched, so a rerun is cheap and the record does not drift.

SERVER ETIQUETTE
    At most two requests per second, streaming downloads, timeouts, and
    retries with exponential backoff. These are public services and the
    project takes no more than it needs.

UNITS
    Angles from the catalogues are in degrees, radii in arcsec unless a name
    says otherwise, magnitudes in the SDSS system, stellar masses as
    log10(M/Msun). Derived radii are in kpc and derived angles in radians,
    following the project convention that code works in radians.
"""

from __future__ import annotations

import hashlib
import time
from dataclasses import dataclass
from datetime import date
from pathlib import Path

import requests

__all__ = [
    "USER_AGENT",
    "MIN_REQUEST_INTERVAL_S",
    "GZ2_HART_FITS_URL",
    "GZ2_HART_NOTES_URL",
    "SKYSERVER_SQL_URL",
    "SDSS_DATA_RELEASE",
    "SDSS_COLUMNS",
    "SDSS_PRECUTS",
    "DownloadRecord",
    "QueryResult",
    "sha256_of",
    "download_file",
    "build_sdss_query",
    "query_sdss",
]

#: Identifies this project to the services it queries, so an operator can see
#: who is making the requests.
USER_AGENT = "geds2-disk-fourier/0.1 (academic research; catalogue acquisition)"

#: At most two requests per second, as a minimum gap between them.
MIN_REQUEST_INTERVAL_S = 0.5

#: Hart et al. (2016) debiased Galaxy Zoo 2 vote fractions. The FITS version is
#: smaller than the CSV and carries typed columns, so it is preferred.
GZ2_HART_FITS_URL = "https://gz2hart.s3.amazonaws.com/gz2_hart16.fits.gz"
GZ2_HART_NOTES_URL = "https://gz2hart.s3.amazonaws.com/gz2_hart16.txt"

_last_request_time = 0.0


def _throttle() -> None:
    """Sleep as needed so requests are never closer than the minimum gap."""
    global _last_request_time
    elapsed = time.monotonic() - _last_request_time
    if elapsed < MIN_REQUEST_INTERVAL_S:
        time.sleep(MIN_REQUEST_INTERVAL_S - elapsed)
    _last_request_time = time.monotonic()


@dataclass(frozen=True)
class DownloadRecord:
    """Provenance of one downloaded file, for `data/README.md`."""

    path: Path
    url: str
    retrieved: str
    size_bytes: int
    sha256: str
    reused: bool

    @property
    def size_mb(self) -> float:
        return self.size_bytes / 1e6

    def as_markdown_row(self, notes: str = "") -> str:
        """One row of the provenance table in `data/README.md`."""
        return (
            f"| `{self.path.as_posix()}` | {self.url} | {self.retrieved} | "
            f"{self.size_mb:.2f} MB | `{self.sha256}` | {notes} |"
        )


def sha256_of(path: str | Path, chunk_bytes: int = 1 << 20) -> str:
    """SHA-256 of a file, read in chunks so a large file never loads at once."""
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(chunk_bytes), b""):
            digest.update(chunk)
    return digest.hexdigest()


def download_file(
    url: str,
    destination: str | Path,
    *,
    expected_sha256: str | None = None,
    timeout_s: float = 120.0,
    retries: int = 4,
    backoff_s: float = 2.0,
    chunk_bytes: int = 1 << 20,
) -> DownloadRecord:
    """Download `url` to `destination`, streaming, with retries and a checksum.

    An existing file is reused rather than re-fetched. If `expected_sha256` is
    given it must match, and a mismatch raises instead of silently overwriting:
    `data/external/` is read-only once written, so a surprise there is a
    problem to look at, not to paper over.

    The download goes to a temporary name and is renamed only on success, so an
    interrupted transfer can never be mistaken for a complete file.

    Returns
    -------
    DownloadRecord
        Provenance, with `reused` telling you whether the network was touched.
    """
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)

    if destination.exists():
        digest = sha256_of(destination)
        if expected_sha256 is not None and digest != expected_sha256:
            raise ValueError(
                f"{destination} already exists but its SHA-256 is {digest}, "
                f"not the expected {expected_sha256}. Inspect it rather than "
                "overwriting: data/external/ is read-only once written."
            )
        return DownloadRecord(
            path=destination,
            url=url,
            retrieved=date.fromtimestamp(destination.stat().st_mtime).isoformat(),
            size_bytes=destination.stat().st_size,
            sha256=digest,
            reused=True,
        )

    temporary = destination.with_suffix(destination.suffix + ".part")
    last_error: Exception | None = None
    for attempt in range(retries):
        try:
            _throttle()
            with requests.get(
                url, headers={"User-Agent": USER_AGENT}, timeout=timeout_s, stream=True
            ) as response:
                response.raise_for_status()
                with temporary.open("wb") as handle:
                    for chunk in response.iter_content(chunk_size=chunk_bytes):
                        if chunk:
                            handle.write(chunk)
            break
        except Exception as error:  # noqa: BLE001 - retried below, re-raised after
            last_error = error
            temporary.unlink(missing_ok=True)
            if attempt == retries - 1:
                raise RuntimeError(
                    f"failed to download {url} after {retries} attempts: {error!r}"
                ) from error
            time.sleep(backoff_s * 2.0**attempt)
    else:  # pragma: no cover - the loop always breaks or raises
        raise RuntimeError(f"failed to download {url}: {last_error!r}")

    digest = sha256_of(temporary)
    if expected_sha256 is not None and digest != expected_sha256:
        temporary.unlink(missing_ok=True)
        raise ValueError(
            f"{url} downloaded with SHA-256 {digest}, expected {expected_sha256}"
        )
    temporary.replace(destination)

    return DownloadRecord(
        path=destination,
        url=url,
        retrieved=date.today().isoformat(),
        size_bytes=destination.stat().st_size,
        sha256=digest,
        reused=False,
    )


# ---------------------------------------------------------------------------
# SDSS DR17
# ---------------------------------------------------------------------------

#: Direct SkyServer endpoint, used when astroquery is unavailable or fails.
SKYSERVER_SQL_URL = "https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch"

#: Data release queried. Fixed here rather than in the SQL so both query paths
#: agree, and mirrored by `sdss.data_release` in the configuration.
SDSS_DATA_RELEASE = 17

#: Columns requested from the server, grouped by purpose. Written out rather
#: than globbed so that a column vanishing between data releases is a loud
#: failure instead of a silently missing array.
#:
#: Table aliases: `gz` = zoo2MainSpecz, `p` = PhotoObj, `s` = SpecObj,
#: `ge` = galSpecExtra, `f` = Field. Note that `z` is deliberately NOT used as
#: an alias: `s.z` is the redshift column, and the collision is a real source
#: of silently wrong SQL.
SDSS_COLUMNS: dict[str, tuple[str, ...]] = {
    "identifiers": ("gz.dr8objid", "gz.dr7objid", "gz.specobjid"),
    "position": (
        "p.ra", "p.dec",
        "p.run", "p.rerun", "p.camcol", "p.field",
        "p.rowc_r", "p.colc_r", "p.rowc_i", "p.colc_i", "p.rowc_g", "p.colc_g",
    ),
    "photometry": (
        "p.petroMag_r", "p.petroR50_r", "p.petroR90_r",
        "p.modelMag_g", "p.modelMag_r", "p.modelMag_i",
        "p.extinction_g", "p.extinction_r", "p.extinction_i",
    ),
    "shape": (
        "p.expAB_r", "p.expPhi_r", "p.expRad_r", "p.fracDeV_r", "p.psffwhm_r",
    ),
    "quality": ("p.flags",),
    "spectroscopy": ("s.z AS redshift", "s.zWarning"),
    "derived_physics": (
        "ge.lgm_tot_p50", "ge.sfr_tot_p50", "ge.specsfr_tot_p50",
    ),
    "field": (
        "f.gain_r", "f.darkVariance_r", "f.skySig_r", "f.psfWidth_r",
        "f.gain_i", "f.darkVariance_i", "f.skySig_i", "f.psfWidth_i",
        "f.gain_g", "f.darkVariance_g", "f.skySig_g", "f.psfWidth_g",
    ),
}

#: Loose server-side pre-cuts. These exist only to keep the transfer small;
#: the scientific selection happens later, on the saved table, where it can be
#: reported as a funnel. Deliberately generous.
SDSS_PRECUTS = (
    "s.z > 0.005",
    "s.z < 0.06",
    "s.zWarning = 0",
    "p.petroR50_r > 2",
)


def build_sdss_query(
    *,
    top: int | None = None,
    ra_min: float | None = None,
    ra_max: float | None = None,
) -> str:
    """Return the SQL for the master catalogue join.

    Parameters
    ----------
    top : int, optional
        Emit ``SELECT TOP n``, for the test query.
    ra_min, ra_max : float, optional
        Restrict to a right-ascension slice, in degrees. Used to split the
        query when the server times out on the whole sky.

    Notes
    -----
    The join is done server-side so only the rows we want cross the network.
    `zoo2MainSpecz` is the Galaxy Zoo 2 main spectroscopic sample of Willett
    et al. (2013); it carries `dr8objid`, which is what joins to DR17
    photometry, and `dr7objid`, which is what joins to the Hart et al. (2016)
    debiased table locally.
    """
    columns = [column for group in SDSS_COLUMNS.values() for column in group]
    select = "SELECT " + (f"TOP {int(top)} " if top else "")
    conditions = list(SDSS_PRECUTS)
    if ra_min is not None:
        conditions.append(f"p.ra >= {ra_min}")
    if ra_max is not None:
        conditions.append(f"p.ra < {ra_max}")

    return (
        select
        + ",\n       ".join(columns)
        + "\n  FROM zoo2MainSpecz AS gz"
        + "\n  JOIN PhotoObj      AS p  ON p.objid = gz.dr8objid"
        + "\n  JOIN SpecObj       AS s  ON s.specobjid = p.specobjid"
        + "\n  JOIN galSpecExtra  AS ge ON ge.specobjid = p.specobjid"
        + "\n  JOIN Field         AS f  ON f.fieldID = p.fieldID"
        + "\n WHERE "
        + "\n   AND ".join(conditions)
    )


@dataclass(frozen=True)
class QueryResult:
    """Rows returned by a query, plus which route fetched them."""

    frame: "pandas.DataFrame"  # noqa: F821 - imported lazily
    route: str
    sql: str

    @property
    def n_rows(self) -> int:
        return len(self.frame)


def query_sdss(sql: str, *, timeout_s: float = 900.0) -> QueryResult:
    """Run one SQL query against SDSS DR17 and return a DataFrame.

    Tries `astroquery.sdss` first, then the SkyServer CSV endpoint. Both are
    wrapped here so callers never care which one answered; the route actually
    used is recorded on the result and in `docs/decisions.md`.

    The fallback exists because this project runs on deliberately recent
    versions of numpy, pandas and astropy, and astroquery is the dependency
    most likely to break against them.
    """
    import pandas as pd

    errors: list[str] = []

    try:
        from astroquery.sdss import SDSS

        _throttle()
        table = SDSS.query_sql(sql, data_release=SDSS_DATA_RELEASE, timeout=timeout_s)
        if table is None:
            raise RuntimeError("astroquery returned no table")
        return QueryResult(frame=table.to_pandas(), route="astroquery.sdss", sql=sql)
    except Exception as error:  # noqa: BLE001 - fall through to the CSV route
        errors.append(f"astroquery: {error!r}")

    try:
        _throttle()
        response = requests.get(
            SKYSERVER_SQL_URL,
            params={"format": "csv", "cmd": sql},
            headers={"User-Agent": USER_AGENT},
            timeout=timeout_s,
        )
        response.raise_for_status()
        text = response.text
        # SkyServer prefixes the payload with a "#Table1" comment line, and
        # reports SQL errors as plain text with HTTP 200, so both need handling.
        if text.lstrip().lower().startswith("error") or "syntax error" in text.lower():
            raise RuntimeError(f"SkyServer reported: {text[:400]}")
        import io

        lines = text.splitlines()
        start = 1 if lines and lines[0].startswith("#") else 0
        frame = pd.read_csv(io.StringIO("\n".join(lines[start:])))
        return QueryResult(frame=frame, route="skyserver-csv", sql=sql)
    except Exception as error:  # noqa: BLE001
        errors.append(f"skyserver: {error!r}")

    raise RuntimeError("both SDSS query routes failed:\n  " + "\n  ".join(errors))
