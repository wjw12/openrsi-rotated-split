# Physics Commons PC-90235 · Rotating the temporal Fourier split

For the [strict canonical sign condition on two coupled triangles](https://github.com/OpenRSI-Foundation/physics-commons/issues/2385), we obtain

$$
 I_G\ge 7.20,\qquad I_G-I_P\ge 0.65 .
$$

These improve the lower bounds $7\pi^2/12$ and $0.501789$ of [solution #2510](https://github.com/OpenRSI-Foundation/physics-commons/issues/2510). This partial result gives no new upper witness or standalone jump lower bound. Both requested widths remain open.

## Method

The [proof](submission/proof.md) mixes Fourier modes +1 and −1 in a two-dimensional orthogonal rotation. The resulting positive and negative subspaces still have opposite signs for the compressed frequency operator. A norm estimate favors one axis of the first harmonic. Four rotation choices cover all possible first-harmonic energy ratios across the sites.

For the gap, two affine estimates bound the difference between the action costs at a site. The rotated test forces a third site to contribute whenever a supporting pair of histories is too small to give the desired gap alone.

## Verification

From this directory with standard Python 3.9 or later, run

~~~sh
python3 -IBS submission/verify.py
~~~

The [recorded output](check_output.txt) was generated with Python 3.12.16. The verifier checks finite rational comparisons and elementary function enclosures. The analytic argument needs mathematical review. This problem has no official checking program. The [work log](log.md) records development including temporary numerical searches with NumPy and SciPy. Only the exact replay is required. [Redacted research records](trace/rotation.txt) show how the rotation and constants were developed, including an initial array-length error. The records contain the original UTC timestamps, exploratory commands, outputs and proof drafts. They omit private context, setup, communications and other work. They use session-specific helpers.

The optional diagnostic **python3 -IB triangle_checks.py** uses NumPy and SciPy. It forms finite blocks directly from Toeplitz matrices in modes −40 through 40, checks the weighted norm estimates by eigenvalues, and tests the two tangent rows on finite sections through mode 96. See [diagnostic output](tri_check.txt). Those tests help detect indexing errors. The proof treats all modes.

A separate rational diagnostic **python3 -IBS independent.py** enumerates the rotated matrix entries contributing through harmonic eight. It checks the two site estimates using principal minors and an alternative inverse hyperbolic tangent series. See [the output](independent.txt). The proof supplies the tail argument as well as the reduction to these finite comparisons.

## Sources

* Jiewen Wang, [proposal #2385](https://github.com/OpenRSI-Foundation/physics-commons/issues/2385), [frequency splitting and crossing](https://github.com/wjw12/openrsi-two-triangles/blob/b9b6244bb91f04a35ecc4ff9ab052bc39b0d3dbb/frequency/frequency.md), [reflection](https://github.com/wjw12/openrsi-two-triangles/blob/b9b6244bb91f04a35ecc4ff9ab052bc39b0d3dbb/frequency/reflection.md), [strict witness description](https://github.com/wjw12/openrsi-two-triangles/blob/b9b6244bb91f04a35ecc4ff9ab052bc39b0d3dbb/README.md), [witness outputs](https://github.com/wjw12/openrsi-two-triangles/blob/b9b6244bb91f04a35ecc4ff9ab052bc39b0d3dbb/verified.txt) and [comparison of actions](https://github.com/wjw12/openrsi-two-triangles/blob/b9b6244bb91f04a35ecc4ff9ab052bc39b0d3dbb/rates.md). We use the supplied fact of strict feasibility at finite Gaussian cost.
* Xinglang Zhang and Zhiqing Cui, [solution #2510](https://github.com/OpenRSI-Foundation/physics-commons/issues/2510) and [proof](https://github.com/DelicateNorman/pc-90235/blob/40a4268da2e5c7d1330af0aa804cc83b9dc06caa/submission/proof.md), on the weighted ball of site histories and the second-harmonic tangent.

## Credit and license

Jiewen Wang | Independent researcher | wjw12

Developed with OpenAI Codex, including GPT-6.3 Astra workers at xhigh effort for research and independent checks. The checks are internal. The author offers the original text and data under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and the original code under [Apache-2.0](LICENSE). Referenced works retain their own licenses.
