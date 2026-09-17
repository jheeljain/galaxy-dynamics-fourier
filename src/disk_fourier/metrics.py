"""Summary statistics derived from the Fourier profiles.

Will do:
- Mean a1 over R50-R90 (the primary statistic, following Reichard et al. 2008)
  and over 1.5-2.5 h (the range used in the Rix and Zaritsky 1995 line of
  work), as both an equal-weight mean in ln R and an inverse-variance weighted
  mean. Require a minimum fraction of valid annuli, otherwise return NaN with a
  reason code.
- Circular spread (coherence) of phi_1 over the same ranges.
- a2_max and R(a2_max) inside R90, and a phase-constancy bar length.

Nothing here is implemented yet.
"""
