"""Galaxy centre determination.

Why it matters: the centre must be the nucleus. The flux-weighted centroid of
the whole galaxy cancels m = 1 by construction and must never be used.

Will do:
- Primary method, following Reichard et al. (2008): lightly smooth the inner
  region, find the brightest pixel near the catalogue position, then take the
  flux-weighted first moment in a small box around it (box size from config).
- Compute the alternatives set in config (catalogue RA/Dec converted to pixels,
  and others) for comparison, and propagate a centring uncertainty sigma_c.

Nothing here is implemented yet.
"""
