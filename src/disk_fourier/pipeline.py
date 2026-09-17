"""The per-galaxy pipeline.

Will do:
- process_galaxy(dr8objid, band, config): background, then masks, centre,
  geometry, decomposition, metrics and uncertainties, in that order.
- Write the per-annulus profile table, one summary row, and a status record
  (ok or failed, with reason codes and all quality flags).
- Never crash a batch: catch the failure, log it, move on.
- One galaxy at a time, at most 4 worker processes on the laptop.

Nothing here is implemented yet.
"""
