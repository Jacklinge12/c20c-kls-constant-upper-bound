#!/usr/bin/env python3
"""
Certified evaluation of the constant in PROOF.md, twice: Arb balls (python-flint) and mpmath intervals.

  psi_mu^2 <= (4/pi) * g(T) * C_P(mu)   for every T > 0,  g(T) = T / (1 - e^{-T})^2
  (De Ponti-Mondino, Corollary 1.2, case K = 0), and C_P(mu) <= 25 (Balasubramanian-Kasiviswanathan, Thm 1.1).

Any T > 0 gives a valid bound; we evaluate at the rational T0 = 12564/10000 (near the minimiser, the root of
e^T = 1 + 2T) and also enclose the exact infimum (1 + 2T*)^2 / (4 T*) for information.
"""
from flint import arb, fmpq, ctx
from mpmath import iv, mp, mpf, findroot, exp
ctx.prec = 200; iv.dps = 50; mp.dps = 60

CP = 25
T0 = fmpq(12564, 10000)

# Arb
T = arb(T0)
g = T / (1 - (-T).exp())**2
psi2 = 4 / arb.pi() * g * CP
psi = psi2.sqrt()
print(f"Arb: g(T0)                  = {g.str(20)}")
print(f"Arb: (4/pi) g(T0)           = {(4/arb.pi()*g).str(20)}")
print(f"Arb: bound on psi^2         = {psi2.str(20)}")
print(f"Arb: bound on psi           = {psi.str(20)}")
assert psi < arb(fmpq(88408, 10000)), "Arb check failed"
# comparison with the cruder pi h^2 form of the same corollary
print(f"Arb: sqrt(25 pi)            = {(25*arb.pi()).sqrt().str(20)}")

# mpmath intervals
Ti = iv.mpf(12564) / iv.mpf(10000)
gi = Ti / (1 - iv.exp(-Ti))**2
psii = iv.sqrt(4 / iv.pi * gi * CP)
print(f"iv : bound on psi           = [{mpf(psii.a)}, {mpf(psii.b)}]")
assert mpf(psii.b) < mpf('8.8408'), "iv check failed"

# exact infimum, for information: T* solves e^T = 1 + 2T, and g(T*) = (1 + 2T*)^2 / (4 T*)
Ts = findroot(lambda t: exp(t) - 1 - 2*t, 1.25)
print(f"T* = {Ts}, g(T*) = {(1+2*Ts)**2/(4*Ts)}, sqrt((4/pi) g(T*) 25) = {mp.sqrt(4/mp.pi*(1+2*Ts)**2/(4*Ts)*25)}")
print("CERTIFIED: C20c <= sqrt((4/pi) g(1.2564) * 25) < 8.8408")
