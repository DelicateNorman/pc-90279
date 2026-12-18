# PC-90279 | Stationary onset with a thicker stable region

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST), equal solver contributions (50% each: guidance and computational resources). Submitted for review. Research, proofs, search, audits and drafting with OpenAI Codex (gpt-6.3-astra xhigh).

[Question #2711](https://github.com/OpenRSI-Foundation/physics-commons/issues/2711) · [Proof (PDF)](proof.pdf) · [Source](submission/proof.md) · [Verification](check_output.txt) · [Audits](audit_output.txt) · [Log](log.md)

**No.** For the rigid fixed-temperature problem and $0<d\le1/2$, $0<R_s(d)<1200/d^5$. Up to and including $1200/d^5$ we exclude **every nonreal mode with nonnegative real part** for all positive wave numbers and Prandtl numbers. This does not rule out damped oscillations.

* For the stationary upper bound use $kd=2$. Check a determinant on a finite interval; an invariant sign for all 20 oriented minors handles arbitrarily large rescaled depths.
* A nonreal instability would need a real plane with nonnegative total growth. Three shifted form inequalities exclude such a plane even though one growing direction is allowed.
* For small $d$, a reciprocal thermal weight cancels the exterior coupling; a completed square leaves one interface term. The core test allows free traces. We bound all high Legendre modes analytically. Rational Bernstein coefficients and integer congruences cover the remaining continuum without sampling frequency or Prandtl number.

## Reproduce

From this directory, on Python 3.12.3, in an environment with NumPy 2.5.5 and python-flint 0.9.0:

~~~sh
OPENBLAS_NUM_THREADS=1 python3 submission/verify.py
~~~

This is our own certificate verifier, not a platform grading program. It takes the bundled data by default. Keep assertions enabled. Compare with [check_output.txt](check_output.txt). Floating Cholesky only proposes integer preconditioners. Every acceptance test is exact. No network access is needed.


Optional: install mpmath 1.3.0 for the audit and SciPy 1.18.0 for the search.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 submission/audit.py
OPENBLAS_NUM_THREADS=1 python3 submission/controls.py
OPENBLAS_NUM_THREADS=1 python3 submission/search.py fresh
OPENBLAS_NUM_THREADS=1 python3 submission/verify.py fresh/cert.json
~~~

The search creates a **new** directory containing both JSON files. It is heuristic, not needed for certification; different libraries can yield different candidates. The final command reads both files from that directory. The PDF can be built from submission/proof.md using Pandoc with style.tex as a LaTeX header (see log).

## Sources and record

* Our [proposal and earlier work](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/cf2d08894cc2103c34238a2a43296be1e2aee697/heatmode), particularly model.md, exchange.md, shooting.md and galerkin.py. The search reuses the whole-layer basis from that code.
* [Straus (1976)](https://articles.adsabs.harvard.edu/pdf/1976ApJ...209..179S), p. 181, and [Goluskin](https://arxiv.org/pdf/1506.01656v2), following (2.17), for physical context and the distinction between stationary modes and actual onset.
* [Redacted technical session extract](trace/actions.jsonl): paired UTC tool events, including draft fragments, failed trials and output excerpts. Actions include short editorial descriptions. Irrelevant operations, private context, paths and identifiers are omitted. Intermediate fragments are not standalone scripts.

Text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
