# data/ — provenance

Nothing in `data/` is committed (see `.gitignore`). This file is the record of
what was downloaded, from where and when, so any result can be reproduced from
scratch.

## Rules

- `data/external/` and `data/raw/` are **read-only once written**. Never modify
  or overwrite them. If something is wrong, download again to a new file and
  record both rows.
- Derived products go to `data/interim/` or `data/processed/`, and each one
  carries `dr8objid`, the band, the `git describe` version and the config hash
  (`disk_fourier.config.config_hash()`).
- Add a row below for **every** file that enters `data/external/` or
  `data/raw/`. Compute the checksum with:

  ```
  .venv\Scripts\python.exe -c "import hashlib,sys;print(hashlib.sha256(open(sys.argv[1],'rb').read()).hexdigest())" <path>
  ```

  For SDSS cutouts, one row per *manifest* is enough; the manifest lists the
  per-frame URLs and checksums.

## Layout

| directory | contents | written by |
|---|---|---|
| `data/external/` | downloaded catalogues: GZ2 (Willett 2013, Hart 2016), SDSS query results, Gaia DR3 | catalogue build, preprocessing |
| `data/raw/` | per-galaxy cutouts, sigma maps, URL manifest | image acquisition |
| `data/interim/` | masks, background models, centres, geometry | preprocessing, geometry |
| `data/processed/` | master catalogue, samples, per-annulus profiles, summary tables | catalogue build, sample selection, Fourier decomposition, pilot run |

## Provenance table

| file | source URL | date | size | SHA-256 | notes |
|---|---|---|---|---|---|
| `data/external/gz2/gz2_hart16.fits.gz` | https://gz2hart.s3.amazonaws.com/gz2_hart16.fits.gz | 2026-09-25 | 66.80 MB | `3d7ff81a76883675cb74f98c2bd5fdad236c98a1f71196a1a5ade7f0e5cde52d` | Hart et al. (2016) debiased GZ2 vote fractions; 239,695 rows x 231 columns |
| `data/external/gz2/gz2_hart16.txt` | https://gz2hart.s3.amazonaws.com/gz2_hart16.txt | 2026-09-25 | 0.04 MB | `e17c04446b93986e63852ab4ab160460e7d4840e3554e5b5de2efb009b8246ec` | official column notes for the above |
| `data/external/sdss/sdss_dr17_zoo2mainspecz_precut.parquet` | https://skyserver.sdss.org/dr17/ (SQL query, see the build script) | 2026-09-25 | 17.65 MB | `8e285263d326db3191ce82a2e5ff8a48d055b97ad2588c5cc3aec729afaafb9a` | cached SDSS DR17 query result, 55,520 rows; see scripts/build_master_catalog.py for the SQL |


### SDSS DR17 low-redshift spectroscopic galaxies (close-pair test)
- File: `data/external/sdss/specobj_lowz.parquet` (7314214 bytes, SHA-256 85d24546fb25b1a9cbd0917ee81b307c4a7016b98d5630eeeefa1879c1e66211), downloaded 2026-12-04 by `scripts/query_spec_pairs.py`.
- Query: SpecObj joined to PhotoObj on bestObjID; class = 'GALAXY', 0.005 <= z <= 0.055, zWarning = 0, sciencePrimary = 1 (132,615 rows).