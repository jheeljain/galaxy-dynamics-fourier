"""Tests for catalogue acquisition.

These run offline. The network paths are exercised by actually building the
catalogue, which is not something a test suite should do on every run; what is
tested here is the logic that decides *whether* to touch the network, the
integrity checking, and the SQL construction — the parts where a silent mistake
would corrupt the provenance record rather than fail loudly.
"""

from __future__ import annotations

import hashlib

import pytest

from disk_fourier.catalog import (
    MIN_REQUEST_INTERVAL_S,
    SDSS_COLUMNS,
    SDSS_DATA_RELEASE,
    SDSS_PRECUTS,
    build_sdss_query,
    download_file,
    sha256_of,
)


def test_sha256_matches_hashlib(tmp_path):
    """Chunked hashing must equal hashing the whole file at once."""
    payload = b"non-axisymmetric structures in disk galaxies" * 5000
    path = tmp_path / "payload.bin"
    path.write_bytes(payload)
    assert sha256_of(path) == hashlib.sha256(payload).hexdigest()
    # And the chunk size must not change the answer.
    assert sha256_of(path, chunk_bytes=7) == hashlib.sha256(payload).hexdigest()


def test_existing_file_is_reused_without_a_request(tmp_path):
    """A present file must not be re-fetched.

    The URL here is deliberately unreachable: if the function tried the network
    this test would fail, which is exactly the guarantee wanted. Re-downloading
    would also rewrite a file in `data/external/`, which is read-only once
    written.
    """
    path = tmp_path / "already_here.txt"
    path.write_bytes(b"content")
    record = download_file("https://invalid.invalid/never-fetched", path)

    assert record.reused is True
    assert record.size_bytes == 7
    assert record.sha256 == hashlib.sha256(b"content").hexdigest()


def test_checksum_mismatch_on_an_existing_file_raises(tmp_path):
    """A file that is not what we expected is a problem to look at, not to fix.

    Overwriting would destroy the evidence, so the function refuses.
    """
    path = tmp_path / "surprise.txt"
    path.write_bytes(b"not what was expected")
    with pytest.raises(ValueError, match="read-only once written"):
        download_file(
            "https://invalid.invalid/never-fetched", path, expected_sha256="0" * 64
        )


def test_download_record_renders_a_provenance_row(tmp_path):
    """The provenance row must carry URL, date, size and checksum."""
    path = tmp_path / "file.bin"
    path.write_bytes(b"x" * 2_500_000)
    record = download_file("https://example.org/file.bin", path)
    row = record.as_markdown_row("a note")

    assert "https://example.org/file.bin" in row
    assert "2.50 MB" in row
    assert record.sha256 in row
    assert "a note" in row
    assert row.startswith("|") and row.endswith("|")


def test_throttle_interval_respects_two_requests_per_second():
    """Server etiquette is a project rule, so it is pinned by a test."""
    assert MIN_REQUEST_INTERVAL_S >= 0.5


# ---------------------------------------------------------------------------
# SQL construction
# ---------------------------------------------------------------------------


def test_query_requests_every_documented_column():
    sql = build_sdss_query()
    for group in SDSS_COLUMNS.values():
        for column in group:
            # `s.z AS redshift` appears as written; others as themselves.
            assert column in sql, f"{column} missing from the SQL"


def test_query_joins_all_five_tables_on_the_documented_keys():
    sql = build_sdss_query()
    for fragment in (
        "FROM zoo2MainSpecz AS gz",
        "p.objid = gz.dr8objid",
        "s.specobjid = p.specobjid",
        "ge.specobjid = p.specobjid",
        "f.fieldID = p.fieldID",
    ):
        assert fragment in sql, f"join fragment missing: {fragment}"


def test_redshift_column_is_aliased_away_from_the_table_alias():
    """`s.z` must be renamed, and `z` must never be a table alias.

    `zoo2MainSpecz` aliased to `z` would collide with `SpecObj.z`, the
    redshift. The result would be SQL that runs and returns the wrong column,
    which is the worst kind of bug, so both halves are pinned here.
    """
    sql = build_sdss_query()
    assert "s.z AS redshift" in sql
    assert " AS z\n" not in sql
    assert "AS z " not in sql


def test_precuts_are_loose_and_present():
    """The server-side cuts exist only to keep the transfer small."""
    sql = build_sdss_query()
    for condition in SDSS_PRECUTS:
        assert condition in sql

    # The scientific cuts must NOT be here; they belong to sample selection,
    # where the funnel can be reported galaxy by galaxy. Only the WHERE clause
    # is inspected: these quantities are legitimately *selected* as columns,
    # and an earlier version of this test wrongly matched the SELECT list.
    where_clause = sql.split(" WHERE ", 1)[1]
    assert len(where_clause.splitlines()) == len(SDSS_PRECUTS), (
        "the WHERE clause has conditions beyond the documented pre-cuts"
    )
    for leaked in ("expAB_r", "psffwhm", "lgm_tot_p50", "petroMag_r"):
        assert leaked not in where_clause, (
            f"a scientific cut leaked into the WHERE clause: {leaked}"
        )


def test_top_and_ra_slice_options():
    assert build_sdss_query(top=5).startswith("SELECT TOP 5 ")
    assert "TOP" not in build_sdss_query()

    sliced = build_sdss_query(ra_min=30.0, ra_max=60.0)
    assert "p.ra >= 30.0" in sliced
    assert "p.ra < 60.0" in sliced


def test_data_release_is_seventeen():
    """The project is fixed to DR17; a silent change would break provenance."""
    assert SDSS_DATA_RELEASE == 17
