"""The Fourier decomposition engine.

Will do:
- fit_annulus(values, phi, weights, m_max): weighted linear least squares on
  the unmasked pixels passed in, with design matrix
  [1, cos phi, sin phi, ..., cos(m_max phi), sin(m_max phi)]. Returns A0, A_m
  and phi_m (the phase of the mode maximum, in [0, 2 pi / m)), their
  covariance, the residual RMS and N_pix.
- Radial profiles of a_m = A_m / A0 over deprojected annuli.

Convention: I = A0 + sum_m A_m cos[m (phi - phi_m)], fitted as
c0 + sum (a_m cos m phi + b_m sin m phi), then A_m = hypot(a_m, b_m) and
phi_m = atan2(b_m, a_m) / m. This is the one-sided cosine convention, so
I = I0 [1 + eps cos phi] gives a_1 = eps, whereas the pixel-sum convention
gives eps / 2. Convert before comparing with literature values.

Nothing here is implemented yet.
"""
