"""Catalogue queries and the master galaxy table.

Will do:
- Query SDSS DR17 through astroquery.sdss (SDSS.query_sql with
  data_release=17), joining the Galaxy Zoo 2 main-sample table zoo2MainSpecz
  server-side to PhotoObj, SpecObj, galSpecExtra and Field.
- Merge the Hart et al. (2016) debiased GZ2 vote fractions.
- Inspect column names and dtypes before using them, and write the master
  catalogue to data/processed/ carrying dr8objid, the git describe version and
  the config hash.

Nothing here is implemented yet.
"""
