"""Mock-galaxy generator for the validation suite.

Will do:
- Return an SDSS-like cutout (image, sigma map, mask) plus a dict of the true
  parameters, with every component optional and set by arguments: exponential
  disk (scale length h), Sersic bulge (n, R_e, B/T), bar (an elongated Ferrers
  or Gaussian component), two-armed logarithmic spiral, and a prescribed
  lopsidedness.
- Apply PSF convolution, noise and inclination, so recovered a_m can be
  compared against a known answer.

This module and the pilot visual inspection are the only places pipeline
parameters may be tuned, and only before the v1.0-pipeline freeze. Never tune
on science correlations.

Nothing here is implemented yet.
"""
