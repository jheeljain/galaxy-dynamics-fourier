# Master catalogue: data dictionary

`data/processed/master_catalog.parquet` — **54,219 rows × 125 columns**.

Built by `scripts/build_master_catalog.py`. Generated from the saved table,
so it cannot drift out of step with the data. Galaxy Zoo 2 column meanings,
the decision-tree conditionality and the marginal probabilities are in
`docs/gz2_columns.md`.

Every row carries `git_describe` and `config_hash`, so any result can be
traced to the code and parameters that produced it.

| column | unit | source | definition | non-null | min | median | max |
|---|---|---|---|---|---|---|---|
| `dr8objid` | - | SDSS zoo2MainSpecz | DR8/DR17 photometric object id; joins to PhotoObj.objid | 54,219 | 1.238e+18 | 1.238e+18 | 1.238e+18 |
| `dr7objid` | - | SDSS zoo2MainSpecz | DR7 object id; the key that joins to Hart et al. (2016) | 54,219 | 5.877e+17 | 5.877e+17 | 5.888e+17 |
| `specobjid` | - | SDSS zoo2MainSpecz | spectroscopic object id | 54,219 | 0 | 1.922e+18 | 3.384e+18 |
| `ra` | deg | SDSS PhotoObj | right ascension, J2000 | 54,219 | 110.6 | 185.5 | 359.7 |
| `dec` | deg | SDSS PhotoObj | declination, J2000 | 54,219 | -3.741 | 26.57 | 70.13 |
| `run` | - | SDSS PhotoObj | imaging run; part of the frame address | 54,219 | 752 | 3894 | 6160 |
| `rerun` | - | SDSS PhotoObj | reprocessing number; expected to be 301 | 54,219 | 301 | 301 | 301 |
| `camcol` | - | SDSS PhotoObj | camera column, 1-6 | 54,219 | 1 | 4 | 6 |
| `field` | - | SDSS PhotoObj | field number within the run | 54,219 | 11 | 171 | 848 |
| `rowc_r` | px | SDSS PhotoObj | row centre of the object in the r-band frame | 54,219 | 63.62 | 744.1 | 1425 |
| `colc_r` | px | SDSS PhotoObj | column centre of the object in the r-band frame | 54,219 | 64.27 | 1026 | 1987 |
| `rowc_i` | px | SDSS PhotoObj | row centre of the object in the i-band frame | 54,219 | 66.34 | 747.2 | 1429 |
| `colc_i` | px | SDSS PhotoObj | column centre of the object in the i-band frame | 54,219 | 63.52 | 1026 | 1988 |
| `rowc_g` | px | SDSS PhotoObj | row centre of the object in the g-band frame | 54,219 | 73.87 | 754.5 | 1437 |
| `colc_g` | px | SDSS PhotoObj | column centre of the object in the g-band frame | 54,219 | 59.81 | 1027 | 1992 |
| `petroMag_r` | mag | SDSS PhotoObj | Petrosian magnitude, r band, not extinction corrected | 54,219 | 11.6 | 15.98 | 24.8 |
| `petroR50_r` | arcsec | SDSS PhotoObj | circular-aperture Petrosian half-light radius, r band | 54,219 | 2 | 3.89 | 86.52 |
| `petroR90_r` | arcsec | SDSS PhotoObj | circular-aperture Petrosian 90%-light radius, r band | 54,219 | 3.575 | 9.741 | 147.2 |
| `modelMag_g` | mag | SDSS PhotoObj | model magnitude, g band, not extinction corrected | 54,219 | 12.34 | 16.57 | 25.59 |
| `modelMag_r` | mag | SDSS PhotoObj | model magnitude, r band, not extinction corrected | 54,219 | 11.51 | 15.92 | 28.19 |
| `modelMag_i` | mag | SDSS PhotoObj | model magnitude, i band, not extinction corrected | 54,219 | 11.11 | 15.56 | 26.85 |
| `extinction_g` | mag | SDSS PhotoObj | Galactic extinction, g band | 54,219 | 0.01092 | 0.08216 | 0.7856 |
| `extinction_r` | mag | SDSS PhotoObj | Galactic extinction, r band | 54,219 | 0.007555 | 0.05684 | 0.5435 |
| `extinction_i` | mag | SDSS PhotoObj | Galactic extinction, i band | 54,219 | 0.005615 | 0.04224 | 0.4038 |
| `expAB_r` | - | SDSS PhotoObj | axis ratio b/a of the exponential fit, r band | 54,219 | 0.08546 | 0.6 | 1 |
| `expPhi_r` | deg | SDSS PhotoObj | position angle of the exponential fit, degrees east of north; -1 replaced by NaN | 54,218 | -65.79 | 90.45 | 250.7 |
| `expRad_r` | arcsec | SDSS PhotoObj | exponential-fit half-light radius; the scale length is expRad/1.678 | 54,219 | 0.6042 | 4.445 | 59.34 |
| `fracDeV_r` | - | SDSS PhotoObj | de Vaucouleurs fraction of the composite fit, r band | 54,219 | 0 | 0.3459 | 1 |
| `psffwhm_r` | arcsec | SDSS PhotoObj | per-object PSF FWHM, r band; used for the resolution parameter | 54,219 | 0.5929 | 1.163 | 2.053 |
| `flags` | - | SDSS PhotoObj | photometric processing flags, bitmask | 54,219 | 2.684e+08 | 3.525e+13 | 1.153e+18 |
| `redshift` | - | SDSS SpecObj | spectroscopic redshift (SpecObj.z, renamed to avoid the alias clash) | 54,219 | 0.007557 | 0.03892 | 0.06 |
| `zWarning` | - | SDSS SpecObj | redshift warning bitmask; pre-cut to 0 | 54,219 | 0 | 0 | 0 |
| `lgm_tot_p50` | dex | SDSS galSpecExtra (MPA-JHU) | median log10 total stellar mass; -9999 replaced by NaN | 54,219 | 6.177 | 10.17 | 12.45 |
| `sfr_tot_p50` | dex | SDSS galSpecExtra (MPA-JHU) | median log10 total star formation rate; -9999 replaced by NaN | 53,878 | -3.49 | -0.4216 | 3.875 |
| `specsfr_tot_p50` | dex | SDSS galSpecExtra (MPA-JHU) | median log10 specific star formation rate; -9999 replaced by NaN | 53,600 | -13.63 | -10.39 | -6.653 |
| `gain_r` | e-/DN | SDSS Field | detector gain, r band; needed for the per-pixel noise model | 54,219 | 4.6 | 4.725 | 4.895 |
| `darkVariance_r` | DN2 | SDSS Field | dark variance, r band; needed for the per-pixel noise model | 54,219 | 0.81 | 1.323 | 1.823 |
| `skySig_r` | DN | SDSS Field | sky sigma of the field, r band | 54,219 | 4.14 | 5.328 | 12.33 |
| `psfWidth_r` | arcsec | SDSS Field | per-field PSF width, r band; differs from the per-object psffwhm | 54,219 | 0.8093 | 1.312 | 2.335 |
| `gain_i` | e-/DN | SDSS Field | detector gain, i band; needed for the per-pixel noise model | 54,219 | 4.64 | 4.885 | 6.565 |
| `darkVariance_i` | DN2 | SDSS Field | dark variance, i band; needed for the per-pixel noise model | 54,219 | 4.622 | 6.25 | 7.84 |
| `skySig_i` | DN | SDSS Field | sky sigma of the field, i band | 54,219 | 4.719 | 6.784 | 11.46 |
| `psfWidth_i` | arcsec | SDSS Field | per-field PSF width, i band; differs from the per-object psffwhm | 54,219 | 0.6983 | 1.24 | 2.388 |
| `gain_g` | e-/DN | SDSS Field | detector gain, g band; needed for the per-pixel noise model | 54,219 | 3.32 | 3.995 | 4.05 |
| `darkVariance_g` | DN2 | SDSS Field | dark variance, g band; needed for the per-pixel noise model | 54,219 | 1.103 | 1.44 | 15.6 |
| `skySig_g` | DN | SDSS Field | sky sigma of the field, g band | 54,219 | 3.382 | 4.405 | 9.444 |
| `psfWidth_g` | arcsec | SDSS Field | per-field PSF width, g band; differs from the per-object psffwhm | 54,219 | 0.9188 | 1.428 | 2.596 |
| `sample` | - | Hart et al. (2016) | GZ2 sub-sample: original, extra or stripe82, all normal depth | 54,219 | - | - | - |
| `gz2_class` | - | Hart et al. (2016) | shorthand consensus morphology string | 54,219 | - | - | - |
| `total_classifications` | - | Hart et al. (2016) | number of independent classifications of this galaxy | 54,219 | 16 | 41 | 79 |
| `total_votes` | - | Hart et al. (2016) | total votes summed over all responses and classifications | 54,219 | 31 | 168 | 604 |
| `p_features` | - | Hart et al. (2016) | debiased vote fraction, T01 features/disk | 54,219 | 0 | 0.588 | 1 |
| `p_features_raw` | - | Hart et al. (2016) | raw (undebiased) vote fraction, T01 features/disk | 54,219 | 0 | 0.378 | 1 |
| `p_features_clean_flag` | - | Hart et al. (2016) | 1 if in the clean sample for T01 features/disk | 54,219 | 0 | 0 | 1 |
| `p_not_edgeon` | - | Hart et al. (2016) | debiased vote fraction, T02 not edge-on | 54,214 | 0 | 0.964 | 1 |
| `p_not_edgeon_raw` | - | Hart et al. (2016) | raw (undebiased) vote fraction, T02 not edge-on | 54,219 | 0 | 0.947 | 1 |
| `p_not_edgeon_clean_flag` | - | Hart et al. (2016) | 1 if in the clean sample for T02 not edge-on | 54,219 | 0 | 1 | 1 |
| `p_bar` | - | Hart et al. (2016) | debiased vote fraction, T03 bar | 54,219 | 0 | 0.1204 | 1 |
| `p_bar_raw` | - | Hart et al. (2016) | raw (undebiased) vote fraction, T03 bar | 54,219 | 0 | 0.1 | 1 |
| `p_bar_clean_flag` | - | Hart et al. (2016) | 1 if in the clean sample for T03 bar | 54,219 | 0 | 0 | 1 |
| `p_spiral` | - | Hart et al. (2016) | debiased vote fraction, T04 spiral | 54,219 | 0 | 0.4907 | 1 |
| `p_spiral_raw` | - | Hart et al. (2016) | raw (undebiased) vote fraction, T04 spiral | 54,219 | 0 | 0.333 | 1 |
| `p_spiral_clean_flag` | - | Hart et al. (2016) | 1 if in the clean sample for T04 spiral | 54,219 | 0 | 0 | 1 |
| `p_no_bulge` | - | Hart et al. (2016) | debiased vote fraction, T05 no bulge | 54,219 | 0 | 0 | 1 |
| `p_no_bulge_raw` | - | Hart et al. (2016) | raw (undebiased) vote fraction, T05 no bulge | 54,219 | 0 | 0 | 1 |
| `p_no_bulge_clean_flag` | - | Hart et al. (2016) | 1 if in the clean sample for T05 no bulge | 54,219 | 0 | 0 | 1 |
| `p_bulge_obvious` | - | Hart et al. (2016) | debiased vote fraction, T05 obvious bulge | 54,219 | 0 | 0.2458 | 1 |
| `p_bulge_obvious_raw` | - | Hart et al. (2016) | raw (undebiased) vote fraction, T05 obvious bulge | 54,219 | 0 | 0.2 | 1 |
| `p_bulge_obvious_clean_flag` | - | Hart et al. (2016) | 1 if in the clean sample for T05 obvious bulge | 54,219 | 0 | 0 | 1 |
| `p_bulge_dominant` | - | Hart et al. (2016) | debiased vote fraction, T05 dominant bulge | 54,214 | 0 | 0 | 1 |
| `p_bulge_dominant_raw` | - | Hart et al. (2016) | raw (undebiased) vote fraction, T05 dominant bulge | 54,219 | 0 | 0 | 1 |
| `p_bulge_dominant_clean_flag` | - | Hart et al. (2016) | 1 if in the clean sample for T05 dominant bulge | 54,219 | 0 | 0 | 1 |
| `p_odd` | - | Hart et al. (2016) | debiased vote fraction, T06 anything odd | 54,214 | 0 | 0.1422 | 1 |
| `p_odd_raw` | - | Hart et al. (2016) | raw (undebiased) vote fraction, T06 anything odd | 54,219 | 0 | 0.128 | 1 |
| `p_odd_clean_flag` | - | Hart et al. (2016) | 1 if in the clean sample for T06 anything odd | 54,219 | 0 | 0 | 1 |
| `p_ring_given_odd` | - | Hart et al. (2016) | debiased vote fraction, T08 ring | odd | 54,219 | 0 | 0 | 1 |
| `p_ring_given_odd_raw` | - | Hart et al. (2016) | raw (undebiased) vote fraction, T08 ring | odd | 54,219 | 0 | 0 | 1 |
| `p_ring_given_odd_clean_flag` | - | Hart et al. (2016) | 1 if in the clean sample for T08 ring | odd | 54,219 | 0 | 0 | 1 |
| `p_disturbed_given_odd` | - | Hart et al. (2016) | debiased vote fraction, T08 disturbed | odd | 54,219 | 0 | 0.031 | 1 |
| `p_disturbed_given_odd_raw` | - | Hart et al. (2016) | raw (undebiased) vote fraction, T08 disturbed | odd | 54,219 | 0 | 0.036 | 1 |
| `p_disturbed_given_odd_clean_flag` | - | Hart et al. (2016) | 1 if in the clean sample for T08 disturbed | odd | 54,219 | 0 | 0 | 1 |
| `p_irregular_given_odd` | - | Hart et al. (2016) | debiased vote fraction, T08 irregular | odd | 54,219 | 0 | 0 | 1 |
| `p_irregular_given_odd_raw` | - | Hart et al. (2016) | raw (undebiased) vote fraction, T08 irregular | odd | 54,219 | 0 | 0 | 1 |
| `p_irregular_given_odd_clean_flag` | - | Hart et al. (2016) | 1 if in the clean sample for T08 irregular | odd | 54,219 | 0 | 0 | 1 |
| `p_merger_given_odd` | - | Hart et al. (2016) | debiased vote fraction, T08 merger | odd | 54,219 | 0 | 0 | 1 |
| `p_merger_given_odd_raw` | - | Hart et al. (2016) | raw (undebiased) vote fraction, T08 merger | odd | 54,219 | 0 | 0 | 1 |
| `p_merger_given_odd_clean_flag` | - | Hart et al. (2016) | 1 if in the clean sample for T08 merger | odd | 54,219 | 0 | 0 | 1 |
| `p_arms_tight` | - | Hart et al. (2016) | debiased vote fraction, T10 tight arms | 54,219 | 0 | 0.1565 | 1 |
| `p_arms_tight_raw` | - | Hart et al. (2016) | raw (undebiased) vote fraction, T10 tight arms | 54,219 | 0 | 0.143 | 1 |
| `p_arms_tight_clean_flag` | - | Hart et al. (2016) | 1 if in the clean sample for T10 tight arms | 54,219 | 0 | 0 | 1 |
| `p_arms_loose` | - | Hart et al. (2016) | debiased vote fraction, T10 loose arms | 54,219 | 0 | 0 | 1 |
| `p_arms_loose_raw` | - | Hart et al. (2016) | raw (undebiased) vote fraction, T10 loose arms | 54,219 | 0 | 0 | 1 |
| `p_arms_loose_clean_flag` | - | Hart et al. (2016) | 1 if in the clean sample for T10 loose arms | 54,219 | 0 | 0 | 1 |
| `p_arms_1` | - | Hart et al. (2016) | debiased vote fraction, T11 one arm | 54,219 | 0 | 0 | 1 |
| `p_arms_1_raw` | - | Hart et al. (2016) | raw (undebiased) vote fraction, T11 one arm | 54,219 | 0 | 0 | 1 |
| `p_arms_1_clean_flag` | - | Hart et al. (2016) | 1 if in the clean sample for T11 one arm | 54,219 | 0 | 0 | 1 |
| `p_arms_2` | - | Hart et al. (2016) | debiased vote fraction, T11 two arms | 54,218 | 0 | 0 | 1 |
| `p_arms_2_raw` | - | Hart et al. (2016) | raw (undebiased) vote fraction, T11 two arms | 54,219 | 0 | 0 | 1 |
| `p_arms_2_clean_flag` | - | Hart et al. (2016) | 1 if in the clean sample for T11 two arms | 54,219 | 0 | 0 | 1 |
| `n_votes_t01` | - | derived | total votes on task T01, summed over its answers; the denominator the Willett et al. (2013) thresholds apply to | 54,219 | 16 | 41 | 79 |
| `n_votes_t02` | - | derived | total votes on task T02, summed over its answers; the denominator the Willett et al. (2013) thresholds apply to | 54,219 | 0 | 15 | 73 |
| `n_votes_t03` | - | derived | total votes on task T03, summed over its answers; the denominator the Willett et al. (2013) thresholds apply to | 54,219 | 0 | 8 | 72 |
| `n_votes_t04` | - | derived | total votes on task T04, summed over its answers; the denominator the Willett et al. (2013) thresholds apply to | 54,219 | 0 | 8 | 72 |
| `n_votes_t05` | - | derived | total votes on task T05, summed over its answers; the denominator the Willett et al. (2013) thresholds apply to | 54,219 | 0 | 8 | 72 |
| `n_votes_t06` | - | derived | total votes on task T06, summed over its answers; the denominator the Willett et al. (2013) thresholds apply to | 54,219 | 3 | 40 | 77 |
| `n_votes_t08` | - | derived | total votes on task T08, summed over its answers; the denominator the Willett et al. (2013) thresholds apply to | 54,219 | 0 | 5 | 61 |
| `n_votes_t10` | - | derived | total votes on task T10, summed over its answers; the denominator the Willett et al. (2013) thresholds apply to | 54,219 | 0 | 2 | 71 |
| `n_votes_t11` | - | derived | total votes on task T11, summed over its answers; the denominator the Willett et al. (2013) thresholds apply to | 54,219 | 0 | 2 | 71 |
| `kpc_per_arcsec` | kpc/arcsec | derived, Planck18 | proper transverse scale at the galaxy redshift | 54,219 | 0.1608 | 0.7974 | 1.199 |
| `M_r` | mag | derived, Planck18 | absolute Petrosian r magnitude, Galactic extinction corrected, NO k-correction | 54,219 | -23.79 | -20.39 | -9.103 |
| `R50_kpc` | kpc | derived | petroR50_r x kpc_per_arcsec | 54,219 | 0.4408 | 3.037 | 57.2 |
| `R90_kpc` | kpc | derived | petroR90_r x kpc_per_arcsec | 54,219 | 1.086 | 7.628 | 92.9 |
| `concentration` | - | derived | petroR90_r / petroR50_r; unit-free so identical in arcsec or kpc | 54,219 | 1.028 | 2.505 | 11.87 |
| `g_minus_r` | mag | derived | extinction-corrected modelMag g - r colour | 54,219 | -10.5 | 0.6597 | 9.256 |
| `sigma_star` | Msun/kpc2 | derived | M*/(2 pi R50_kpc^2), using the r-band R50 rather than the z-band used by Kauffmann et al. (2003) and Reichard et al. (2008) | 54,219 | 3582 | 2.459e+08 | 3.452e+10 |
| `log_sigma_star` | dex | derived | log10(sigma_star) | 54,219 | 3.554 | 8.391 | 10.54 |
| `resolution_S` | - | derived | S = 2 petroR50_r / psffwhm_r, the resolution parameter of Reichard et al. (2008) | 54,219 | 2.15 | 6.694 | 171.3 |
| `inclination_unphysical` | - | derived | True where q < q0, so cos^2 i < 0 and the inclination was clipped | 52 True | False | - | True |
| `inclination_deg` | deg | derived | from cos^2 i = (q^2-q0^2)/(1-q0^2) with q = expAB_r and q0 from configuration; clipped at 90 deg | 54,219 | 0.1065 | 53.73 | 90 |
| `p_merger_marg` | - | derived | marginal probability, p_odd x p_merger_given_odd; see docs/gz2_columns.md | 54,214 | 0 | 0 | 0.9275 |
| `p_disturbed_marg` | - | derived | marginal probability, p_odd x p_disturbed_given_odd; see docs/gz2_columns.md | 54,214 | 0 | 0.01901 | 0.4616 |
| `p_irregular_marg` | - | derived | marginal probability, p_odd x p_irregular_given_odd; see docs/gz2_columns.md | 54,214 | 0 | 0 | 0.8409 |
| `p_ring_marg` | - | derived | marginal probability, p_odd x p_ring_given_odd; see docs/gz2_columns.md | 54,214 | 0 | 0 | 1 |
| `git_describe` | - | provenance | git describe of the code that wrote this row | 54,219 | - | - | - |
| `config_hash` | - | provenance | hash of config/config.yaml at write time | 54,219 | - | - | - |
