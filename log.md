# PC-90279 | Work record • 18 December 2026 UTC

Xinglang Zhang and Zhiqing Cui. AI assistance: OpenAI Codex (gpt-6.3-astra xhigh). [Time-stamped technical actions and outputs](trace/actions.jsonl) include the exploratory code, not just the final run. Times below are approximate minute windows.

* 07:38–07:40. Catalog and GitHub search for PC-90279: expert, open, no separate solution found. Reopened our proposal #2711, boundary data, earlier fixed-fraction brackets, parity limitation and determinant code. The free-slip cancellation would use invalid traces for rigid plates. Aim: rule out a plane of nonnegative trace instead of checking frequencies individually.
* 07:40–07:44. Single-threaded Python/NumPy/SciPy trials using integrated Legendre modes. Constant and exponential thermal weights lost too much at small thickness. Changed the shift test and tried smooth plateaus. Schur estimates still failed around scaled wave number 1.5. Thermal low-mode metric alone also failed (e.g. residual 0.002284 at d=0.25 on that trial). Allowing mass-symmetric changes in both fields met sampled spectral margins. Early Schur probe also needed a missing import fixed. No exploratory spectral test used as a bound.
* 07:44–07:48. At kd=2 sampled scaled stationary thresholds from about 1166 to 1188; chose 1200. Converted shooting to variable-length form; Taylor recurrence for the minors, integer sign test after a fractional-linear change of length. For the oscillation exclusion used a tangent to the reciprocal amplitude cap and degree-six Bernstein matrices in k. Numerical fit by L-BFGS-B with spectral penalties, rank-one restoration and a diagonal allowance for high derivatives. Subdivided the difficult 3–6 band. First 28 boxes passed 1372 exact checks.
* 07:48–07:50. Signs of oriented minors at lengths 2,3,4,5 suggested an invariant orthant. Verified all 20 signs strictly at 4 with Cauchy remainder. In deep coordinates used a reciprocal weight outside the core, completed a square there, removed interface conditions on the core fields and imposed zero traces on the finite-rank corrections. Tested small positive k and then closed intervals including 0. Twelve boxes, 336 exact checks. Revisited Straus p. 181 and Goluskin (2.10)–(2.17) and discussion.

* 07:50–07:52. Independent 100-digit shooting of the individual columns: absolute discrepancy below 1e-80 at the 60 minors. Reassembled 80 by 80 forms by 64-point quadrature without the tail replacement, 1512 whole-layer and 216 deep samples; minimum diagonally scaled eigenvalues above 0.0027 and 0.00052 respectively. Ten intentionally invalid controls rejected, including dropping the rank-one term in either regime. Combined the two exploratory generators into search.py, regenerated both JSON files byte-for-byte on this installation. Exact verification from the bundled files passed; the search is optional.
* 07:52–07:57. Checked the scaling of temperature, time and Rayleigh number separately for both coordinate choices. Checked sign and power of the Hardy boundary term, the compact supports on the interface, arbitrary small positive q and Prandtl ratios, tangency direction, shift signs, mixed-block transposes, high-mode bandwidth and the norm estimate for integer congruences. No assertion of stability for real modes all the way to the cap. Compiled and inspected six-page PDF (changed a separator for font compatibility). No earlier solution found on rechecking the official catalog and GitHub.

Reproduction commands (new directory name for search; from repository root):

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B submission/search.py fresh
sha256sum submission/*.json fresh/*.json
python3 -B submission/verify.py
python3 -B submission/audit.py
python3 -B submission/controls.py
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
~~~

[Integer checks](check_output.txt) · [Diagnostic outputs](audit_output.txt) · [Sources and software](README.md). This is a proposed computer-assisted proof, not an official verification or an empirical onset survey.
