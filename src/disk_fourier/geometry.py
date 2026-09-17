"""Disk geometry: position angle, axis ratio, inclination, deprojection.

Will do:
- Measure PA and q = b/a in the outer disk, where bars and spirals do not
  distort the isophotes, by two methods: photutils.isophote.Ellipse with the
  centre fixed at the measured nucleus, and flux-weighted second moments in an outer
  annulus. Compare both with the SDSS expAB_r and expPhi_r.
- Inclination from cos^2 i = (q^2 - q0^2) / (1 - q0^2), with q0 from config.
- Deprojected coordinates, theta being the major-axis angle in the image frame
  (radians, counter-clockwise from +x):
      x_p = dx cos(theta) + dy sin(theta)
      y_p = (-dx sin(theta) + dy cos(theta)) / q
      R = hypot(x_p, y_p),  phi = atan2(y_p, x_p)
- Convert SDSS PA values (degrees east of north) through the WCS before
  comparing them with image-frame angles: SDSS frames are not north-up.

Nothing here is implemented yet.
"""
