# A within-transit colour response in 52 HST Cepheid anchors

Proposed A+ / E2 / [PHYS] for the measured response, submitted only for local review in the [distance-ladder hunt](https://skydex.org/hunts/resolve-hubble-tension). E1 for interpreting the projection as a correction to individual catalogue parallaxes. No new estimate of H0.

## What was measured

The position difference between astrometric CCDs during a single Gaia transit follows the instantaneous BP-RP colour of a pulsating star, with the sign expected from the published colour derivative. All 52 stars have a negative fitted slope in both the within-transit and between-transit measurements. A free position for every transit removes a common sky displacement, including the pulsation's common photocentre motion on those timescales. The experiment measures the dependence left across CCDs and asks how much of it transfers to transit positions. The sign and the existence of chromatic effects were anticipated. The narrow claim concerns this differential measurement and the resulting signed projection on the HST anchors. See V0.md for closely related earlier work, especially Kadlec and the VIM analyses.

## Data and estimator

DESIGN.md records the plan before inspection of residuals. The R21 table has 74 named data rows. We retain the 52 matched six-parameter Gaia DR4 Cepheids after the published flags and positional, image and astrometric cuts in the design. Missing IPD multiple-peak fractions are treated as zero. The brightness groups have 14, 23 and 15 stars. Match photometry and astrometry by source and exact transit identifier. Require finite G and colour, BP and RP flux S/N above 30 and colour within 0.91 mag of the catalogue value. Use AGIS-selected along-scan positions after the first CCD, at least four per transit and 18 transits per star. There are 40,223 positions in 4,567 transits.

For each transit use z = nu - mean(nu) for its star, with nu = 1.76 - 1.61/pi atan(0.531 BP_RP) in inverse microns. This broad-band proxy only sets the scale. Let C be colour_factor_al, y be centroid_pos_al in mas. Correct for the small rotation of the astrometric design along the transit. With inverse centroid-variance weights, subtract each transit mean from C and y. Regress the resulting position differences on the centred C times (star offset + beta z). The expected raw response is negative since applying a change in colour to the position adds C z.

A second estimator uses transit means and fits a separate position, proper motion, parallax and pseudocolour per star plus a common coefficient for mean(C) z. Add a 0.030 mas floor in quadrature to the transit uncertainty. These estimators share observations. Quoted uncertainties below use a delete-one-star jackknife, including the pairing when taking differences.

- Within transits beta = -0.945 +/- 0.035. From bright to faint the estimates are -0.821, -1.006 and -0.981.
- Between transits beta = -0.666 +/- 0.030. The paired difference is -0.279 +/- 0.052. Transferring the within-transit coefficient lowers weighted residual sums of squares in 45 stars. The summed ratio is 0.891.
- With gate offsets the two slopes are -0.928 +/- 0.038 and -0.659 +/- 0.032. A variability-induced motion term based on inverse flux gives -0.652 +/- 0.030 between visits with gate offsets. With gate and quadratic brightness terms including interactions with C the slopes are -0.658 +/- 0.066 and -0.536 +/- 0.055. Their difference shrinks to -0.123 +/- 0.075. Magnitude, gate, saturation, colour and CCD selection can covary. The unadjusted gap is descriptive. These data do not isolate a universal wavelength law.
- Shuffle visit colours within each star, preserving the pairing of CCDs and both estimators. None of 499 shuffles reaches the observed absolute slope for either estimator. This is a diagnostic control, with no global discovery probability attached. Add +0.75 C z to individual positions on the first permuted background. The same rules return +0.738 +/- 0.029 and +0.765 +/- 0.030, starting at -0.012 and +0.015.

## Conditional parallax projection

Project -beta mean(C) z through each six-parameter weighted fit. The resulting parallax component D has RMS 6.03 microarcsec and range -20.52 to +15.88. D exceeds one catalogue formal error in magnitude for X-Cyg, V-Car, RY-Sco, AD-Pup and KK-Cen. Those ratios describe scale only. RMS is 4.25 with the between-transit slope, 6.04 with the target excluded from the within-transit calibration, and 6.18 or 5.94 with zero or 0.080 mas error floors. Local unadjusted fits differ from released parallaxes by a median absolute 2.87 microarcsec, maximum 18.03. Selected epochs, local weights and the lack of a global AGIS solution preclude applying D directly to the catalogue.

Regress D in mas on R16 photometric parallax and an intercept, using the inverse summed variances of both catalogue and photometric parallax. Multiply the dimensionless slope by the reference 73.24 km/s/Mpc. The differential scale is -0.134 +/- 0.291 km/s/Mpc with floating intercept and -0.127 +/- 0.108 at fixed zero. The former intercept is +0.04 +/- 2.07 microarcsec. This diagnostic omits spatial covariance and intrinsic scatter. It does not show a coherent shift that would resolve the Hubble tension.

## Offline replay

Use the project Python environment with NumPy, pandas and Matplotlib. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS and MKL_NUM_THREADS to 1 and PYTHONHASHSEED to 0. Copy only input/ and verify_offline.py to an empty directory and run the project's Python executable with -B -W error::RuntimeWarning verify_offline.py. The verifier checks the input hashes and writes replay/. ORIGIN.json records provenance. COLD_REPLAY.json records two independent clean-directory runs with matching outputs, zero exit codes and empty stderr. Both plots were inspected at full size. The literature notes and the archived outputs are unnecessary for computation.
