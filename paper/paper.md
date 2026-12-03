# Quantifying Non-Axisymmetric Structures in Disk Galaxies: A Computational Probe of Dynamical Evolution

**Kuldeep Das**

*Draft for GEDS-II, IIT Indore, 8–10 December 2026.*

## Abstract

<!-- ABSTRACT -->

## 1. Introduction

Disk galaxies are rarely axisymmetric. Two departures dominate their optical
and near-infrared light. The first is lopsidedness, an m = 1 distortion in
which one half of the disk is brighter or more extended than the other; it is
common: in the near-infrared sample of Rix & Zaritsky (1995), 30% of face-on
spirals have an m = 1 amplitude above 0.20 at 2.5 disk scale lengths (as
summarised by Jog & Combes 2009). The second is the
m = 2 family of bars and two-armed spirals, which redistribute angular
momentum and drive secular evolution (Athanassoula & Misiriotis 2002;
Díaz-García et al. 2016).

The origin of lopsidedness is still debated. Tidal interactions and minor
mergers, asymmetric gas accretion, and an off-centred or lopsided dark halo
have all been proposed, and each predicts a different link between the
asymmetry and the rest of the galaxy (Bournaud et al. 2005; Jog & Combes
2009; Ghosh et al. 2022). Measuring how the strength of the m = 1 and m = 2
modes depends on radius, on visual morphology and on structural properties in
a large, homogeneously measured sample is therefore a direct observational
test of those scenarios.

The standard measurement is an azimuthal Fourier decomposition of the
surface brightness in concentric annuli. Rix & Zaritsky (1995) introduced it
for near-infrared images of face-on spirals; Reichard et al. (2008) applied it
to 25,155 SDSS galaxies and found lopsidedness strongest in galaxies of low
stellar surface mass density, low concentration and low mass; Zaritsky et al.
(2013) found the same trends at 3.6 µm in S4G. Galaxy Zoo 2 (GZ2; Willett et
al. 2013; Hart et al. 2016) now provides crowd-sourced, debiased vote
fractions for bars, spiral-arm number and disturbed or merging morphology for
the same SDSS galaxies, which makes a direct comparison between the measured
Fourier modes and visual classifications possible.

The measurement is easy to describe and easy to get wrong. A centre that is
off by one pixel manufactures an m = 1 amplitude as large as the signal, a
residual sky gradient does the same in the faint outer disk, and an amplitude
built from squared coefficients is biased high by noise. This paper therefore
treats the systematics as part of the result. We measure the m = 1 and m = 2
modes of 525 GZ2 disk galaxies in SDSS i-band imaging with a pipeline
validated on synthetic galaxies of known structure, test five hypotheses that
were fixed in a dated analysis plan before any galaxy was measured, and report
the noise, inclination, resolution and contamination systematics alongside
them.

<!-- REST -->
