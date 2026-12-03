# Quantum Gravity Simulator — interactive GR baseline

This project contains a browser-based interactive explorer and a Python reference implementation for a static Morris–Thorne wormhole in **classical General Relativity**.

## Interactive website
Open `index.html` in a modern browser or deploy this repository as a static Vercel site. It has live parameter sliders, radial plots, throat diagnostics, and CSV export. No build command or API key is required.

## Model
- Shape function: \(b(r)=r_0(r_0/r)^\beta\)
- Redshift function: \(\Phi(r)=\Phi_0(r_0/r)^\alpha\)
- Geometrized units: \(G=c=1\)
- Energy density: \(\rho=b'(r)/(8\pi r^2)\)
- Radial pressure: \(p_r=[-b/r^3+2(1-b/r)\Phi'/r]/(8\pi)\)

At the throat, \(b'(r_0)=-\beta\), \(\rho_0=-\beta/(8\pi r_0^2)\), and \((\rho+p_r)_0=-(\beta+1)/(8\pi r_0^2)\). For positive \(\beta\), the flaring-out condition is satisfied but the null energy condition is violated at the throat.

## Python reference engine and tests
Requires Python 3.10+ and no third-party packages:
```bash
python quantum_gravity_simulator.py
python -m unittest discover -s tests -v
```
The analytic tests independently check the throat identities, NEC sign, shape-function behavior outside the throat, and the constant-redshift limit. Lensing regression tests independently integrate the equatorial null-geodesic equation and check reference deflection angles for the default model. GitHub Actions runs the suite on pushes and pull requests to `main`.

## Scientific reference
The displayed density and radial-pressure equations have been cross-checked against the Morris–Thorne 1988 framework. That paper writes radial tension \(\tau\); this project uses radial pressure \(p_r=-\tau\). See [SCIENTIFIC_REFERENCES.md](SCIENTIFIC_REFERENCES.md) for the equation mapping, DOI, and limitations.

## Scientific scope
This is a classical, static, spherically symmetric GR toy model—not a quantum-gravity solver. It does not establish that traversable wormholes exist, and it does not yet model stability, formation, quantum fields, tidal-force constraints, or closed timelike curves. Numerical scans are not proofs over a continuous domain; equations and limits should be independently checked before publication.
