"""Per-galaxy Monte Carlo uncertainties.

Will do:
- Run N_mc realisations (from config, starting at 50) that perturb together:
  pixel noise from the sigma map, the centre within sigma_c, q and PA within
  their uncertainties, and the background model.
- Return the resulting distribution of the summary statistics, so every
  reported number carries an error bar.

Nothing here is implemented yet.
"""
