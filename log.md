# Work log, 2026-12-19 UTC

18:50. Read PC-90235, the proposal (#2385), the prior solution (#2510) and its proof. Initially explored PC-90234.

19:06. Returned to PC-90235. Better control of the first harmonic under reflection could raise the lower action for all histories. Failure of the test on a single admissible low-frequency field at the proposed budget would invalidate the chosen coefficients.

19:07. Considered adapting the reflection to the first temporal harmonic's principal axis across sites. The minimum enclosing disk of the six first-harmonic points is bounded using the total energies along the two axes. This can be combined with a separate bound for the higher harmonics.

19:07. Replace scalar reflection by a rotation between the two Fourier modes with indices +1 and −1. The test is a selfadjoint involution, so its commutator with the control is off-diagonal while its anticommutator with the frequency operator is block diagonal. The rotated block has a Hilbert–Schmidt bound that treats the two first-harmonic axes differently.

19:08. Fixed a length mismatch in a temporary high-frequency array in python estimate.py. A grid survey of the rotated estimates suggested a lower bound around 7.18. Tested a smaller list of rotations with python rows.py. The degree of the tail convolution can be eliminated by monotonicity.

19:09. Distinct Young inequalities for the couplings 1↔3 and k↔k+2 with k at least 2 improved the trial constant (python sweep.py and python sub.py). Fixed four rotations, partitioning the smaller first-harmonic energy fraction at 0, .31, .39, .45, .50. Target 7.20 for the Gaussian action using exact coefficients bounded by 0.6853.

19:10. Investigated the gap using convexity on site energies (python gapdev.py, python gap2.py). The weighted enclosing-ball contacts force the average squared norm of the two largest contacts to exceed the sum of radius-squared and center-squared. For a contact pair, align the rotation with their difference and look for a third history far from the midpoint.

19:11. For the gap used a weaker rotation and a Hilbert norm that discounts harmonics 2, 3 and 4+ by .75, .60 and .48 respectively. A second-harmonic tangent for the gap integrand yields two affine lower bounds in the squared norm. Temporary tests used python tilt.py, python tilt2.py, python gt.py and python gap3.py. The proposed target is a gap of 0.65 after a shift of the center toward zero.

19:12–19:15. The exact check passed both targets (python -IBS submission/verify.py), including all four pairs of affine endpoint tests, the high-frequency bounds and a fifth rotation for the gap. The two tangent penalties had upper bounds 0.203650 and 0.076738. Wrote the proof and repeated the check with the same output. The research scripts named above were exploratory. The exact replay is self-contained.

19:13–19:16. A separate finite-section check with python3 -IB triangle_checks.py passed on all five rotations. The two independently computed mean penalties were 0.201732 and 0.076326, below the analytical allowances 0.204 and 0.077.

19:16–19:18. A separate reviewer checked the all-frequency argument, finite inequalities and comparison of the two infima. Ran python3 -IBS independent.py. The smallest of the three gap estimates was about 0.65647. Retain the conservative claim 0.65. The existence of strict histories at finite cost uses the original proposal.
