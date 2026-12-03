#!/usr/bin/env python3
"""Static Morris–Thorne wormhole GR baseline; geometrized units G=c=1.

This is a classical GR prototype, not a quantum-gravity solver and not an
implementation of modified f(R,T) gravity.
"""
from __future__ import annotations
import argparse, csv, math
from dataclasses import dataclass
from pathlib import Path

PI8 = 8.0 * math.pi

@dataclass(frozen=True)
class Model:
    r0: float = 1.0
    beta: float = 4.0
    alpha: float = 5.0
    phi0: float = -0.1

    def validate(self):
        if self.r0 <= 0 or self.beta <= 0 or self.alpha < 0:
            raise ValueError("Require r0>0, beta>0, alpha>=0")

    def b(self, r): return self.r0 * (self.r0 / r) ** self.beta
    def bp(self, r): return -self.beta * self.b(r) / r
    def phi(self, r): return self.phi0 * (self.r0 / r) ** self.alpha
    def phip(self, r): return 0.0 if self.alpha == 0 else -self.alpha * self.phi(r) / r
    def phipp(self, r): return 0.0 if self.alpha == 0 else self.alpha * (self.alpha + 1) * self.phi(r) / (r*r)

def stress_energy(m: Model, r: float):
    """Return rho, radial pressure and tangential pressure for r>r0."""
    if r <= m.r0: raise ValueError("Use a point strictly outside the throat")
    b, bp = m.b(r), m.bp(r)
    p1, p2 = m.phip(r), m.phipp(r)
    one_minus = 1.0 - b/r
    rho = bp / (PI8 * r*r)
    pr = (-b/r**3 + 2.0*one_minus*p1/r) / PI8
    q = bp*r - b
    bracket = p2 + p1*p1 + p1/r - q*p1/(2*r*(r-b)) - q/(2*r*r*(r-b))
    pt = one_minus * bracket / PI8
    return rho, pr, pt

def scan(m: Model, rmax=100.0, n=20001):
    m.validate()
    if rmax <= 1 or n < 2: raise ValueError("Require rmax>1 and n>=2")
    rows = []
    lo, hi = math.log(1+1e-7), math.log(rmax)
    for i in range(n):
        r = m.r0 * math.exp(lo + (hi-lo)*i/(n-1))
        rho, pr, pt = stress_energy(m, r)
        rows.append({"r":r, "rho":rho, "pr":pr, "pt":pt,
                     "NEC_radial":rho+pr, "NEC_tangential":rho+pt,
                     "WEC_rho":rho, "DEC_radial":rho-abs(pr),
                     "DEC_tangential":rho-abs(pt), "SEC":rho+pr+2*pt})
    return rows

def main():
    ap = argparse.ArgumentParser(description="Static Morris–Thorne GR baseline")
    ap.add_argument("--r0", type=float, default=1.0)
    ap.add_argument("--beta", type=float, default=4.0)
    ap.add_argument("--alpha", type=float, default=5.0)
    ap.add_argument("--phi0", type=float, default=-0.1)
    ap.add_argument("--rmax", type=float, default=100.0)
    ap.add_argument("--points", type=int, default=20001)
    ap.add_argument("--csv", default="wormhole_scan.csv")
    a = ap.parse_args()
    m = Model(a.r0, a.beta, a.alpha, a.phi0)
    m.validate()
    rows = scan(m, a.rmax, a.points)
    with open(a.csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys()); w.writeheader(); w.writerows(rows)
    print("Morris–Thorne static wormhole — General Relativity baseline (G=c=1)")
    print(f"Throat b(r0)/r0 = {m.b(m.r0)/m.r0:.8g}")
    print(f"Flare-out b'(r0) = {m.bp(m.r0):.8g} (< 1 required)")
    print(f"Throat rho limit = {m.bp(m.r0)/(PI8*m.r0*m.r0):.8g}")
    for key in ("rho","NEC_radial","NEC_tangential","WEC_rho","DEC_radial","DEC_tangential","SEC"):
        vals = [x[key] for x in rows]
        print(f"{key:18s} min={min(vals): .8g}; sampled_nonnegative={min(vals)>=-1e-10}")
    print(f"CSV saved to {Path(a.csv).resolve()}")
    print("A finite scan is not an analytic proof. This model does not include quantum effects or dynamics.")

if __name__ == "__main__": main()
