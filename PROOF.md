# C20c <= 8.8408 (KLS constant), from C_P <= 25 and the sharp Buser inequality for non-negative curvature

Notation as on the problem page (`constants/20c.md`): for a log-concave probability measure mu on R^n,

    mu^+(A) = liminf_{eps -> 0+} (mu(A_eps) - mu(A)) / eps,   A_eps = {x : dist(x, A) <= eps},
    h_mu = inf_A mu^+(A) / min(mu(A), 1 - mu(A)),   psi_mu = 1 / h_mu,
    C_20c = sup_n psi_n,   psi_n = sup { psi_mu : mu isotropic log-concave on R^n }.

C_P(mu) is the Poincare constant: the least C with Var_mu f <= C int |grad f|^2 dmu for all locally Lipschitz f.

**Theorem.** For every n >= 1 and every isotropic log-concave probability measure mu on R^n,

    psi_mu^2 <= (4/pi) * g(T) * C_P(mu)  for every T > 0,   g(T) = T / (1 - e^{-T})^2,          (1)
    C_P(mu) <= 25.                                                                              (2)

Hence, with T = 1.2564,

    C_20c <= sqrt( (4/pi) * g(1.2564) * 25 ) = 8.84070... < 8.8408.

(The infimum of g is at the root T* = 1.256431... of e^T = 1 + 2T, where g(T*) = (1 + 2T*)^2 / (4T*) =
2.455407...; the bound at T* is 8.8407040...; the cruder form lambda_1 < pi h^2 of (1) gives sqrt(25 pi) = 8.8623.)

## Proof

**(2)** is Theorem 1.1 of K. Balasubramanian and S. Kasiviswanathan, *A dimension-free bound on the Poincare
constant of isotropic log-concave measures*, arXiv:2610.07728v2 (9 Oct 2026): for every n >= 1,
sup over isotropic log-concave mu on R^n of sup_f Var_mu f / int |grad f|^2 dmu <= 25, the inner supremum over
locally Lipschitz f in L^2(mu) with non-zero finite gradient energy. (Used as a black box; see "What a human
reader should check".)

**(1)** is the case K = 0 of the sharp Buser-type inequality of L. De Ponti and A. Mondino, *Sharp Cheeger-Buser
type inequalities in RCD(K, infinity) spaces*, J. Geom. Anal. 31 (2021), arXiv:1902.03835, Corollary 1.2, eq. (12):
for an RCD(0, infinity) space (X, d, m) with m(X) = 1,

    lambda_1 <= (4/pi) h(X)^2 inf_{T > 0} T / (1 - e^{-T})^2,                                  (3)

where lambda_1 is the spectral gap (lambda_1 = 1/C_P) and h(X) = inf { Per(A)/m(A) : m(A) <= 1/2 }, Per being the
relaxed perimeter: the infimum of liminf int |grad f_k| dm over bounded Lipschitz f_k -> chi_A in L^1 (|grad f| the
slope). (3) comes from their Theorem 1.1, h >= sup_t (1 - e^{-lambda_1 t}) / J_0(t) with J_0(t) = 2 sqrt(t/pi), by
putting T = lambda_1 t.) Two points connect (3) with the page's definitions.

*(a) mu is an RCD(0, infinity) space.* An isotropic log-concave mu has a density e^{-V}, V convex, on R^n (its
covariance is non-degenerate, so its support is full-dimensional). (R^n, |.|, e^{-V} dx) with V convex is
CD(0, infinity) (displacement convexity of the entropy, McCann, plus convexity of the potential energy; Sturm 2006,
Lott-Villani 2009) and infinitesimally Hilbertian (its Cheeger energy is int |grad f|^2 e^{-V}), hence
RCD(0, infinity) (Ambrosio-Gigli-Savare 2014). Its lambda_1 equals 1/C_P(mu): both are infima of the same Rayleigh
quotient, over bounded Lipschitz functions with bounded support and over locally Lipschitz functions, and the first
class is dense in energy in the second.

*(b) h(X) <= h_mu.* Let A be Borel with 0 < mu(A) < 1. If mu(closure A) > mu(A), then mu(A_eps) - mu(A) >=
mu(closure A) - mu(A) > 0 for every eps, so mu^+(A) = +infinity. Otherwise mu(closure A) = mu(A); write B = closure A
and phi(r) = mu(B_r), so mu^+(A) = liminf (phi(eps) - phi(0))/eps. Take eps_k -> 0 realising the liminf and
delta_k in (0, eps_k^2) with mu({dist(., B) = delta_k}) = 0 (all but countably many delta qualify). The function
f_k = min(1, max(0, (eps_k - dist(x, B)) / (eps_k - delta_k))) is Lipschitz, equals 1 on B_{delta_k}, vanishes off
B_{eps_k}, and its slope is at most 1/(eps_k - delta_k), and zero except on {delta_k <= dist <= eps_k}. So

    int |grad f_k| dmu <= (phi(eps_k) - phi(delta_k)) / (eps_k - delta_k) <= (phi(eps_k) - phi(0)) / (eps_k (1 - eps_k)),

and f_k -> chi_B in L^1(mu) (truncating to bounded support changes nothing in the limit). Hence Per(B) <= mu^+(A).
Per(B) = Per(R^n \ B) (use 1 - f_k), and one of B, R^n \ B has measure <= 1/2, so
Per(B) >= h(X) min(mu(B), 1 - mu(B)) = h(X) min(mu(A), 1 - mu(A)). Thus h_mu >= h(X).

Combining, psi_mu^2 = 1/h_mu^2 <= 1/h(X)^2 <= (4/pi) g(T) / lambda_1 = (4/pi) g(T) C_P(mu) for every T > 0, which
is (1). With (2) and T = 1.2564 the constant is evaluated in `verify_constant.py` (Arb and mpmath intervals). []

## Remarks

1. The listed upper bound is only "< infinity", from Bizeul-Klartag-Lehec (arXiv:2610.05474) and Song-Zhang
   (arXiv:2610.01447), which the page notes do not make their constant explicit. Balasubramanian-Kasiviswanathan
   give an explicit Poincare constant, and the sharp Buser inequality turns it into an explicit Cheeger constant.
   Nothing else is needed; the whole contribution here is the combination and the check of the definitions.
2. Independent route, not completed: the Bizeul-Klartag-Lehec proof can also be followed with explicit
   constants (its third-moment bound 8, a cumulant constant K of order 10^2, and a Song-Zhang criterion of the
   form C_P < 100 C^2 R^2 with C of order 10^4 as written). Done crudely this gives C_P of order 10^13; a careful
   version would be far smaller but still well above 25. I read the chain but did not write it up, since it does
   not compete with (2); it would matter only if (2) turned out to be wrong.
3. Sanity checks: `sanity_examples.py` computes C_P and psi for eight one-dimensional isotropic log-concave laws
   (Gaussian, uniform, one-sided exponential, Laplace, logistic, triangle, exp(-x^4), Gamma(3)); all satisfy (1),
   (2) and psi <= 8.8408. The largest psi^2 / C_P among them is 2.47 (uniform), below 3.126.
4. The lower bounds on the page are sqrt 3 and sqrt(2 pi) = 2.507 (asterisked); the gap is now [2.507, 8.841].

## What a human reader should check

* (2) is an unrefereed preprint, posted 7 Oct 2026 and revised 9 Oct 2026 (v2 lowered the constant from
  1 + 2 * 10^16 in v1 to 25). Its authors state that parts were developed with AI assistance and that they
  verified all arguments. I have not re-checked its proof; the bound here is only as good as that theorem.
* (3): the K = 0 constant 4/pi. The extracted text of De Ponti-Mondino's eq. (8) is garbled for J_0; J_0(t) =
  2 sqrt(t/pi) (from their eq. (45) with j_0 = 1/(2t)) gives exactly the 4/pi of Corollary 1.2, and any smaller J_0
  would only improve the bound.
* Point (a): that a log-concave measure on R^n with arbitrary convex support is RCD(0, infinity), with
  lambda_1 = 1/C_P. This is standard; it is the only place where the non-smooth case matters.
