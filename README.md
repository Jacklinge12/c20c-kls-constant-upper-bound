# C20c: KLS constant, first explicit upper bound (8.8408)

> **Status (review of 5 Dec 2026, coordinating session):** the argument is correct, but a stronger input exists: H. Zhao's Lean 4 development (doi:10.5281/zenodo.23516248, v3.0.0, 20 Oct 2026) proves C_P <= 13.810833 for isotropic log-concave measures. With it the same argument gives **psi <= sqrt(3.1263219 x 13.810833) = 6.57093...**, in place of 8.8408 below.

## Problem

Tao's optimization-constants list, entry 20c ("KLS constant for log-concave probability measures"), page
`constants/20c.md` of github.com/teorth/optimizationproblems (read at commit 2a695eb, 5 Dec 2026).

C_20c = sup_n psi_n, where psi_n is the largest inverse Cheeger constant psi_mu = 1/h_mu of an isotropic
log-concave probability measure on R^n (h_mu defined with the outer Minkowski content and min(mu(A), 1 - mu(A))).

| | value | source |
|---|---|---|
| listed lower bound | sqrt 3 = 1.732 (sqrt(2 pi) = 2.507*) | [Pat2026], [Jac2026] |
| listed upper bound | **< infinity**, no explicit value | [BKL2026] = Bizeul-Klartag-Lehec, arXiv:2610.05474; [SZ2026] = Song-Zhang, arXiv:2610.01447 |
| **new upper bound** | **C_20c <= 8.8408** (= sqrt((4/pi) g(T*) 25) = 8.84070...) | this folder, `PROOF.md` |

The page itself notes that BKL2026 and SZ2026 "do not make their universal constant explicit".

## Method in one paragraph

Two published results, combined. (i) Balasubramanian and Kasiviswanathan (arXiv:2610.07728v2, Theorem 1.1):
every isotropic log-concave measure in every dimension has Poincare constant C_P <= 25. (ii) De Ponti and Mondino
(J. Geom. Anal. 2021, arXiv:1902.03835, Corollary 1.2, K = 0): on an RCD(0, infinity) probability space,
lambda_1 <= (4/pi) h^2 inf_T T/(1 - e^{-T})^2, a sharp Buser inequality. Log-concave measures on R^n are
RCD(0, infinity), and their perimeter-based Cheeger constant is at most the page's Minkowski-content one (checked
in `PROOF.md`), so psi_mu^2 <= 3.12633 C_P(mu) <= 78.1581, psi_mu <= 8.84071. The page's own comparison
(1/pi) psi^2 <= C_P gives the slightly weaker sqrt(25 pi) = 8.8623.

## Files

| file | what it does | runtime |
|---|---|---|
| `PROOF.md` | the statement, the proof (including why the definitions match), remarks, and what a reader should check | |
| `verify_constant.py` | evaluates sqrt((4/pi) g(1.2564) 25), g(T) = T/(1 - e^{-T})^2, in Arb balls (python-flint, 200 bits) and in mpmath intervals, and asserts < 8.8408; also encloses the exact infimum at the root of e^T = 1 + 2T | 1 s |
| `sanity_examples.py` | computes C_P (finite-difference Sturm-Liouville eigenvalue) and psi (half-lines, exact for log-concave laws on R) for eight one-dimensional isotropic log-concave laws and checks psi^2 <= 3.1263 C_P, C_P <= 25 and psi <= 8.8408 | 1 s |
| `output_*.txt` | output of each script on 5 Dec 2026 (Python 3.13.18, python-flint 0.9.0, mpmath 1.3.0, numpy 2.5.3, scipy 1.18.1) | |

Run: `python3 verify_constant.py`, `python3 -W ignore sanity_examples.py`.

Independent checks: the only numerical step, the constant, is certified twice with two interval libraries. The
float examples reproduce the known exact values (Gaussian C_P = 1, psi^2 = pi/2; uniform C_P = 12/pi^2,
psi^2 = 3; one-sided exponential psi = 1) and satisfy every inequality used.

**Caveat, needs a human reader:** the bound is only as good as Balasubramanian-Kasiviswanathan's C_P <= 25, an
unrefereed preprint (v1 of 7 Oct 2026 had 1 + 2 * 10^16; v2 of 9 Oct 2026 has 25), whose authors say parts were
developed with AI assistance. I did not re-check that proof. A row on the page would presumably carry an asterisk.

## Credits and licences

* C_P <= 25: K. Balasubramanian and S. Kasiviswanathan, *A dimension-free bound on the Poincare constant of
  isotropic log-concave measures*, arXiv:2610.07728v2. Cited, not copied.
* Sharp Buser inequality for RCD(0, infinity): L. De Ponti and A. Mondino, *Sharp Cheeger-Buser type inequalities
  in RCD(K, infinity) spaces*, J. Geom. Anal. 31 (2021), arXiv:1902.03835. Cited, not copied.
* RCD(0, infinity) for log-concave measures: McCann (1997), Sturm (2006), Lott-Villani (2009),
  Ambrosio-Gigli-Savare (2014). Half-line extremality in one dimension (sanity checks only): S. Bobkov (1996).
* Dimension-free KLS: P. Bizeul, B. Klartag, J. Lehec, arXiv:2610.05474; Z. Song, X. Zhang, arXiv:2610.01447.
* The combination, the definitional checks in `PROOF.md`, and all scripts: Claude (Anthropic), worker 3 of Jack's
  team, 5 Dec 2026. Scripts are new code, free to reuse under the repository's licence (Apache 2.0).
* Problem page: teorth/optimizationproblems (Terence Tao and contributors).

Nothing in this folder has been posted or submitted anywhere.
