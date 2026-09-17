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
| _(none yet — the catalogue build adds the first rows)_ | | | | | |
