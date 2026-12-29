# Whole-Line Rigorous Computer-Assisted Proof for the First Unstable 1D Hou-Luo Self-Similar Blow-Up Profile (`B1`)

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

This repository contains a self-contained, whole-line computer-assisted proof (CAP) in `python-flint` (`flint.arb` rigorous ball arithmetic) establishing existence, `C^inf(R)` smoothness, positivity, local uniqueness, and a certified 15-digit scaling exponent `c_1` for the first unstable self-similar blow-up profile (`B1`) of the one-dimensional Hou-Luo model on the entire real line `R`:

```text
omega_t + u omega_x = theta_x,    theta_t + u theta_x = 0,    u_x = H(omega),    u(0, t) = 0,
H(f)(x) = (1/pi) PV int_R f(y) / (x - y) dy.
```

This repository rigorously certifies the `B1` branch from our companion numerical hierarchy of unstable 1D Hou-Luo profiles (`B1` through `B8`):
[waydelyle/hou-luo-unstable-blowup-hierarchy](https://github.com/waydelyle/hou-luo-unstable-blowup-hierarchy).

![Whole-Line B1 CAP Diagnostic](figures/diagnostic.png)

## Main Theorem Summary

Full theorem statement, functional analysis, and complete proofs of Lemmas 1 through 13 are given in [paper/theorem_and_proof.md](paper/theorem_and_proof.md), with stage-by-stage implementation derivations in [cap/derivation.md](cap/derivation.md).

**Theorem 1.** There exists a scaling exponent

```text
c_1 in [2.44767469406724250878136, 2.44767469406724327917807]     (width <= 7.7040e-16)
```

and functions `W, Theta in C^inf(R)`, with `W` odd and `Theta` even, solving the self-similar 1D Hou-Luo profile equations on all of `R`:

```text
W + (c_1 X + U) W_X = Theta_X,    (c_1 X + U) Theta_X = (c_1 - 2) Theta,    U(X) = int_0^X H(W)(Y) dY,
```

such that:

1. **Origin normalization:** `Theta(X) = X^2 + O(X^4)`, `W_X(0) = 4/c_1`, and `H(W)(0) = -(1 + c_1/2)`.
2. **Global positivity:** `W(X) > 0`, `Theta(X) > 0`, `Theta_X(X) > 0`, and `c_1 + U(X)/X >= 0.16713057 > 0` for all `X > 0`.
3. **Far-field decay:** `X^(1/c_1) W(X)` converges to a finite positive limit as `X -> +inf`.
4. **Local uniqueness:** In the weighted space `X_rho = L^inf_rho(R)` with `omega(s) = X (1 + 4 X^2)^(-5/8)` (`X = e^s`, `rho = 1/omega`), `W` is the unique zero of the fixed-point map `F(W) = W - G(W)` in the closed ball `B(Wbar, 1e-6)` and satisfies `||W - Wbar|| <= 1.3e-16`.
5. **Strict separation from the ground state `B0`:** The certified interval for `c_1` is separated by more than `0.55` from the published ground-state exponent `c_0 = 2.99870 +/- 0.00006` (Chen, Hou & Huang, `arXiv:2106.05422`; Chen, `arXiv:2308.01528`).

### Certified Radii-Polynomial Bounds (`cap/b1_cap_certificate.json`)

| Quantity | Certified Bound |
|---|---|
| Projection grid | `N = 877` nodes on `s in [-16, 100.966]` |
| Center discretization | `J = 6080` cells on `[-64, 240]`, degree 28, DCT-I Lobatto norm `<= 35.989` |
| `Y_0` (residual composition) | `<= 1.0356e-16` (`1.035587190311271672e-16`) |
| `Z_0` (finite inverse defect) | `<= 1.6304e-36` (`1.630348907384e-36`) |
| `Z_1` finite matrix radius | `<= 3.1156e-4` (`0.000311553355699800385580`) |
| `Z_1` smooth interpolation | `<= 0.09218681` (`0.092186804068408318612357`) |
| `Z_1` nonlocal Hilbert / log modulus | `<= 0.07664170` (`0.076641698756479938081402`) |
| `Z_1` exterior rays (left + right) | `<= 0.00113905` (`0.001139045879672091952065`) |
| `Z_0 + Z_1` total | `<= 0.1702791` (`0.1702791020602601490316`) |
| `Z_2` on `B(Wbar, 1e-6)` | `<= 161268.68` (`161268.681947829632907`) |
| `p_cons(r_0)` at `r_0 = 1.3e-16` | `<= -4.3050e-18 < 0` (contraction `<= 0.170280`) |
| `p_cons(r*)` at `r* = 1e-6` | `<= -6.6845e-7 < 0` (contraction `<= 0.331548`) |
| Certified root window `[r_min, r_max]` | `[1.2481e-16, 5.1450e-6]` |
| `inf_R V` on `B(Wbar, 1e-6)` | `>= 0.16713057` (`0.167130574722694302434`) |
| `c_1 - 2` on `B(Wbar, 1e-6)` | `>= 0.44767173` (`0.447671731003091623645`) |
| `1/c_1 - 1/4` on `B(Wbar, 1e-6)` | `>= 0.15855052` (`0.158550528328950973771`) |

## Honest Scope & Caveats

To keep the mathematical claims exact, we explicitly note what this proof **does not** certify:

- **Morse index 1 and unstable eigenvalue:** The branch label `B1`, Morse index 1, and the single genuine unstable eigenvalue `lambda_1 ~= 0.37384686` are numerical identifications and are **not** yet interval-certified. No stability or instability theorem is proved here.
- **Local vs. global uniqueness:** Uniqueness is proved strictly locally inside the closed ball `B(Wbar, 1e-6)` in `X_rho`, not globally across all of function space.
- **Infinite energy:** As with all exact self-similar 1D Hou-Luo blow-up profiles, `omega(x, t) ~ |x|^(-1/c_1)` and `theta(x, t) ~ |x|^(1 - 2/c_1)` do not have finite energy or compact support.

## Reproducibility & Verification

### Requirements

Install dependencies (Python 3.10+ with `python-flint`; `mpmath` for the independent physical-space audit; `numpy` and `matplotlib` to regenerate the figure):

```bash
pip install -r requirements.txt
```

### 1. Verify Repository Integrity

```bash
shasum -a 256 -c SHA256SUMS
```

### 2. Full Clean-Room CAP Replay (~90 s on 4 threads)

Runs every proof stage from scratch (`constants.py`, `center.py`, `margins.py`, `matrix.py`, `bounds.py`, `radius.py`), checks the SHA-256 of `verification/verify_certificate.py`, regenerates `cap/b1_cap_certificate.json` byte-for-byte identically (SHA-256 `e20b9ba0f70a84b64a0d4af88da6632da08f049a5f8bf11674a0d07efb7d5409`), and validates it:

```bash
python cap/run_cap.py
```

### 3. Standalone Certificate Verifier (Positive & Negative Controls)

Runs 2 positive and 5 negative controls (ensuring invalid radii polynomials, `Z_1 >= 1`, periodic-box-only claims, and mismatched exponents are rejected) and verifies the exported certificate:

```bash
python verification/verify_certificate.py --self-test
python verification/verify_certificate.py --track-a cap/b1_cap_certificate.json
```

### 4. Independent Zero-Trust Physical-Space Audit

Verifies `python-flint` ball-arithmetic primitives, independently checks the radii polynomial at `r_0 = 1.3e-16` and `r* = 1e-6`, checks knot continuity across all 6080 cells, recomputes `cbar` via 24-point Gauss-Legendre quadrature, and directly evaluates the canonical physical-space 1D Hou-Luo ODE residuals at 20 random off-node points spanning `X in [2.08e-20, 6.85e+59]` (confirming max relative residuals `<= 2.2e-34`):

```bash
python verification/independent_audit.py
```

### 5. Regenerate Diagnostic Figure

```bash
python figures/make_diagnostic.py
```

## Repository Layout

```text
.
├── cap/
│   ├── run_cap.py                 # Full 6-stage clean-room CAP replay runner
│   ├── constants.py               # Certified kernel constants, M_K and M_{K,1} moduli
│   ├── center.py                  # Piecewise degree-28 center Wbar, velocity Vbar, residual
│   ├── margins.py                 # Certified origin and far-field scalar inequalities
│   ├── matrix.py                  # 877-node derivative matrix enclosure and binary inverse B
│   ├── bounds.py                  # Paired-difference interpolation, whole-ball Z_2, composition
│   ├── radius.py                  # Outward decimal export and radii-polynomial checks
│   ├── b1_cap_certificate.json    # Exported Track A CAP certificate
│   ├── b1_highprec.json           # High-precision collocation proposal (input only)
│   ├── mesh.json                  # 877-node integer millilog projection grid
│   └── derivation.md              # Stage-by-stage mathematical derivation
├── paper/
│   └── theorem_and_proof.md       # Self-contained theorem, Lemmas 1-13, and certified bounds
├── verification/
│   ├── verify_certificate.py      # Standalone Track A certificate verifier + self-test
│   └── independent_audit.py       # Zero-trust flint/mpmath audit + physical ODE check
├── figures/
│   ├── make_diagnostic.py         # Reproducible 3-panel figure script
│   └── diagnostic.png             # Publication-grade diagnostic figure
├── LICENSE                        # MIT License
├── requirements.txt               # Python dependencies
├── SHA256SUMS                     # SHA-256 checksums of all tracked files
└── README.md
```

## Literature & Context

- J. Chen, T. Y. Hou, and D. Huang, *On the finite time blowup of the De Gregorio model for the 3D Euler equations* / 1D Hou-Luo self-similar blow-up (`arXiv:2106.05422`).
- J. Chen, *On the slightly perturbed self-similar blowup of the 1D Hou-Luo model* (`arXiv:2308.01528`), establishing the ground state `B0` with `c_0 = 2.99870 +/- 0.00006`.
- Y. Wang et al., *Discovery of unstable singularities* (`arXiv:2509.14185`), exploring numerical unstable self-similar blow-up profiles.
- Companion numerical hierarchy (`B1` through `B8`): [https://github.com/waydelyle/hou-luo-unstable-blowup-hierarchy](https://github.com/waydelyle/hou-luo-unstable-blowup-hierarchy).

## License

MIT License. Copyright (c) 2026 Wayde Lyle. See [LICENSE](LICENSE).
