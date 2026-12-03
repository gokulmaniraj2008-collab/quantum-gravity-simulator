# Quantum Gravity Simulator — GR Baseline Prototype

A reproducible starter project for investigating static, spherically symmetric
Morris–Thorne wormhole geometries in **classical General Relativity**, using
geometrized units \(G=c=1\).

## Current scope

- Power-law shape function: \(b(r)=r_0(r_0/r)^\beta\)
- Power-law redshift function: \(\Phi(r)=\Phi_0(r_0/r)^\alpha\)
- Stress-energy components in the orthonormal frame
- Radial scan of NEC, WEC, DEC and SEC combinations
- CSV export and unit tests

## Run locally

Requires Python 3.10+; no third-party packages are required.

```bash
python quantum_gravity_simulator.py
python -m unittest -v
```

## Important first result

For this shape-function family, \(b'(r_0)=-\beta\). In this GR model,
\(\rho(r_0)=b'(r_0)/(8\pi r_0^2)\), which is negative for \(\beta>0\).
Therefore this selected family violates the throat NEC. This is a useful
negative result, not a successful traversable-wormhole design.

## Limitations

This repository is not yet a quantum-gravity solver and does not implement
modified \(f(R,T)\) gravity, quantum stress-energy, tidal-force constraints,
time-dependent stability, or closed timelike curves. Numerical scans are not
proofs over a continuous domain. Equations and limits must be independently
verified before publication.

## Project roadmap

1. Verify the Einstein-equation expressions symbolically.
2. Add alternative shape functions and analytic throat limits.
3. Add tidal-force and traversal-time analysis.
4. Derive a matter model and time-dependent stability equations.
5. Add quantum-field stress-energy only with a clearly stated approximation.
6. Compare numerical results with peer-reviewed literature.
