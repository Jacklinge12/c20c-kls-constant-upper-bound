#!/usr/bin/env python3
"""
Float sanity checks of the chain in PROOF.md on one-dimensional isotropic log-concave laws, where both sides can
be computed: C_P(mu) from a finite-difference Sturm-Liouville eigenvalue, and the Cheeger constant from half-lines
(for log-concave laws on R the infimum defining h_mu is attained on half-lines, Bobkov 1996), so
h_mu = inf_x rho(x) / min(F(x), 1 - F(x)).
Checks: psi^2 <= (4/pi) g(T0) C_P  (De Ponti-Mondino, K = 0),  C_P <= 25 (Balasubramanian-Kasiviswanathan),
and psi <= 8.8408 (the new bound).  This tests consistency only; it proves nothing.
"""
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
from scipy.integrate import quad

T0 = 1.2564
DM = 4/np.pi * T0/(1-np.exp(-T0))**2

def standardise(logrho, a, b):
    Z = quad(lambda x: np.exp(logrho(x)), a, b, limit=400)[0]
    m = quad(lambda x: x*np.exp(logrho(x))/Z, a, b, limit=400)[0]
    v = quad(lambda x: (x-m)**2*np.exp(logrho(x))/Z, a, b, limit=400)[0]
    s = np.sqrt(v)
    return (lambda y: logrho(m + s*y) + np.log(s/Z)), (a-m)/s, (b-m)/s

def poincare(logrho, a, b, M=6000):
    # Neumann problem -(rho u')' = lam rho u on [a,b]; lam_1 = 1/C_P; cell-centred finite volumes
    x = np.linspace(a, b, M+1); h = x[1]-x[0]; c = 0.5*(x[1:]+x[:-1])
    w = np.exp(logrho(c)); wf = np.exp(logrho(x[1:-1]))
    main = np.zeros(M); main[:-1] += wf; main[1:] += wf
    A = diags([main, -wf, -wf], [0, 1, -1]) / h**2
    Dm = diags(1/np.sqrt(w)); S = Dm @ A @ Dm
    vals = eigsh(S, k=2, sigma=-1e-9, which='LM', return_eigenvectors=False)
    return 1/sorted(vals)[1]

def cheeger(logrho, a, b, M=200001):
    x = np.linspace(a, b, M); r = np.exp(logrho(x))
    F = np.concatenate([[0], np.cumsum(0.5*(r[1:]+r[:-1])*np.diff(x))]); F /= F[-1]
    m = np.minimum(F, 1-F); ok = m > 1e-9
    return np.min(r[ok]/m[ok])

L = 12
cases = {
    "Gaussian":              (lambda x: -x**2/2, -L, L),
    "uniform":               (lambda x: 0*x, -1.0, 1.0),
    "one-sided exponential": (lambda x: -x, 0.0, 40.0),
    "Laplace":               (lambda x: -np.abs(x), -40.0, 40.0),
    "logistic":              (lambda x: -x - 2*np.log1p(np.exp(-x)), -40.0, 40.0),
    "triangle":              (lambda x: np.log(np.maximum(1-np.abs(x), 1e-300)), -1.0, 1.0),
    "exp(-x^4)":             (lambda x: -x**4, -4.0, 4.0),
    "Gamma(3)":              (lambda x: 2*np.log(np.maximum(x, 1e-300)) - x, 0.0, 60.0),
}
allok = True
for name, (lr, a, b) in cases.items():
    lr2, a2, b2 = standardise(lr, a, b)
    CP = poincare(lr2, a2, b2); hh = cheeger(lr2, a2, b2); psi = 1/hh
    ok = psi**2 <= DM*CP*(1+1e-6) and CP <= 25 and psi <= 8.8408
    allok &= ok
    print(f"{name:22s} C_P={CP:8.5f}  psi={psi:8.5f}  psi^2={psi**2:8.5f} <= {DM:.4f}*C_P={DM*CP:8.5f}: {ok}")
print("known exact values: Gaussian C_P=1, psi^2=pi/2=1.5708; uniform C_P=12/pi^2=1.2159, psi^2=3; one-sided exp C_P=4, psi=1")
print("all checks hold:", allok)
