"""Residual background estimation.

Why it matters: DR8+ SDSS frames are already sky-subtracted (Blanton et al.
2011), but residual offsets and gradients remain, and a gradient across the
galaxy manufactures a spurious m = 1 signal in the faint outer disk.

Will do:
- Fit, on pixels outside a dilated source mask and outside an ellipse of size
  f_bg * R90 around the target: (i) a sigma-clipped constant, and (ii) a plane
  by robust least squares.
- Save both models; use the plane by default, switchable from config.

Nothing here is implemented yet.
"""
