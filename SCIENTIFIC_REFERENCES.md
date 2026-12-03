# Scientific references and equation cross-check

## Primary reference

M. S. Morris and K. S. Thorne, “Wormholes in spacetime and their use for interstellar travel: A tool for teaching general relativity,” *American Journal of Physics* **56**, 395–412 (1988). DOI: [10.1119/1.15620](https://doi.org/10.1119/1.15620).

Open full paper: [PDF copy](https://epizodyspace.ru/bibl/inostr-yazyki/ajph/1988/morris_thorne.pdf).

The paper defines the static, spherically symmetric wormhole metric using a shape function b(r) and redshift function Phi(r), and gives the Einstein-field-equation relations for density, radial tension, and lateral pressure. In its notation, the radial variable is tension tau, not pressure.

## Sign-convention mapping used by this project

Morris–Thorne Eq. (17), in geometrized units, gives:

`rho = b'(r)/(8 pi r^2)`

Their Eq. (18) gives radial tension:

`tau = [b/r - 2(1-b/r) r Phi']/(8 pi r^2)`

This project displays radial pressure `p_r = -tau`. Therefore:

`p_r = [-b/r^3 + 2(1-b/r) Phi'/r]/(8 pi)`

This matches the formula implemented in `index.html`. The sign distinction matters: radial tension is positive where radial pressure is negative.

## Throat checks

At a regular throat, `b(r0)=r0`. For the selected shape function `b(r)=r0 (r0/r)^beta`, differentiation gives `b'(r0)=-beta`. The redshift-derivative term in the radial-pressure equation vanishes at the throat because `1-b/r=0`, so:

- `rho0 = -beta/(8 pi r0^2)`
- `p_r0 = -1/(8 pi r0^2)`
- `rho0 + p_r0 = -(beta+1)/(8 pi r0^2)`

Thus the throat NEC is violated for beta > 0 in this model. This is a model-specific classical-GR result, not experimental evidence for a physical wormhole.

## Scope and remaining validation

This cross-check verifies the displayed density and radial-pressure equations and their throat limits against the Morris–Thorne framework. It does not validate stability, traversability constraints for a human traveler, quantum-field effects, wormhole formation, or time-machine construction. The current numerical tests are independent algebraic checks, not a substitute for a full symbolic tensor derivation.
