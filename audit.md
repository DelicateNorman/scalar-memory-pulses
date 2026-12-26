# Checks and limitations

## Observable and prior art

We checked Ma et al., arXiv 2409.06141v2, especially Eqs. (39)–(42), and Flanagan and Nichols, arXiv 1510.03386v5, Sec. IV C. The former gives the scalar flux and spin-two inversion explicitly. The latter explains why monopole and dipole drop out. We fix outgoing data and isolate that flux term. Terms involving a remnant or the tensor news can interfere in a total measurement.

A search on 26 December 2026 for scalar null memory, multipolar radiation, angular emission patterns, recoil constraints and positive polynomial representations found no comparison of these two minima. We screened the public Physics Commons catalog and available issue snapshots. Search coverage is incomplete and the waveform-count question is our own proposal.

## Analytical checks

- The normalized square of 1+x has first moment 1/2. The unrestricted ring and hemisphere have that same first moment and combined mass one. The double primitive has the correct slope jump at the ring.
- For a pure even Legendre mode beyond the cutoff the missing ring coefficient is proportional to a central binomial coefficient. The density part has finite L² norm and contributes only lower order to the high-mode tail. In the upper construction both the interference mass and its first moment must be corrected. Rescaling the background using only the mass would give insufficient accuracy.
- Angular histories are sampled on the physical interval, while the polynomial identity expressing a density as a sum of squares extends to the full real line. Several contacts are outside the interval. Imposing positivity on the interval alone would change the problem.

## Computer-assisted finite comparisons

Initial fits used a positive semidefinite matrix in the orthonormal Legendre basis, a quadratic objective in the integrated moments and two affine constraints. Approximate roots suggested the contacts. Some Newton solves with the contacts and weights alone failed, notably J=18,19. Keeping a separate polynomial iterate for the curvature terms during refinement resolved these starts. The optimizer and the refinement process are unnecessary for validating the saved certificates.

The checker uses the rounded dyadic midpoints of the contact and weight strings and the fixed integer scales in the data. It encloses the Jacobian on each entire box. Root candidates for the quotient are tested anew by linear dominance on disjoint circles. The checker tests six corruptions of contact, weight or scale. A separate numerical script uses explicit binomial coefficients, raw monomial integration twice and 44-node Gauss–Legendre quadrature at 130 decimal digits. It exercises projected monomial variations of all degrees from two through 2J. Another independent evaluation of the Legendre series at 220 decimal digits agreed with the cost from the contacts in all twenty cases.

These tests establish a strict comparison through J=20. They give no uniform bound on the gain and no answer for all larger cutoffs.
