"""Source detection and masking, including foreground stars.

Will do:
- Detect sources with photutils segmentation on a lightly smoothed image; the
  target is the segment containing the centre. Mask every other segment lying
  outside the dilated target footprint.
- Flag stars projected on the disk using Gaia DR3 (the most dangerous m = 1
  contaminant), with queries batched and cached under data/external/gaia/.
- Leave candidate HII regions unmasked but listed for a visual check.

Nothing here is implemented yet.
"""
