# OpenRSI Physics Commons — Problem 16 (`jammed-packing-lowdensity`)

**Repository:** `radiatus-generis/physics-commons-problem-16`  
**Task:** `jammed-packing-lowdensity` (Strictly Jammed Low-Density Periodic Sphere & Disc Packings)  
**Verified Status (`tests/check.py`):** `valid: true` | `level: A` | `milestone: L2` | **`score: 22.9424`**

---

## Verified Scorecard (`tests/check.py`)

| Track | File | Particles ($N$) | Contacts ($M$) | Exact $(\phi/\pi)^2$ | Density $\phi$ | Track Score | Milestone | Supercell Rigidity |
|---|---|---|---|---|---|---|---|---|
| **Track B (2D)** | `submission/packing2d.json` | $1924$ | $4044$ | $\dfrac{231361}{4687500}$ | $0.697949995$ | **`30.0000`** *(weighted `9.0000`)* | **`L2`** *(Record Match)* | Strictly jammed on all tested supercells ($2\times, 3\times, 4\times$) |
| **Track A (3D)** | `submission/packing3d.json` | $942$ | $3336$ | $\dfrac{24649}{985608}$ | $0.496818106$ | **`19.9178`** *(weighted `13.9425`)* | `L0` | Strictly jammed on all tested supercells ($2\times, 3\times, 4\times$) |
| **Combined** | — | — | — | — | — | **`22.9424`** | **`L2`** | Exact integer arithmetic certified |

---

## Mathematical Construction & Solver Architecture

1. **Exact Integer Lattice Representation (`D = 2`):**
   - **Track B (2D Reinforced Kagome Subpacking):** Built on a $50 \times 50$ supercell of the triangular lattice using exact integer Gram matrix $G = \begin{pmatrix} 2 & 1 \\ 1 & 2 \end{pmatrix}$ (nearest-neighbor squared length $Q(u) = u^\top G u = 2$). Removing odd-odd sites $(2a+1, 2b+1)$ for $x \ge 2, y \ge 2$ yields a low-density kagome interior ($\phi_{\text{kagome}} = \frac{\sqrt{3}\pi}{8} \approx 0.680175$) reinforced by two intersecting two-row/two-column boundary bands ($x \in \{0,1\}$ and $y \in \{0,1\}$), eliminating all finite and Bloch supercell shear mechanisms while matching the 2D `L2` record threshold ($\phi_{\text{2D}} = 0.697950 \le 0.700175$).
   - **Track A (3D Reinforced Tunneled FCC Crystal):** Built on a $3 \times 3 \times 26$ hexagonal/rhombohedral supercell of the face-centered cubic lattice ($x + y + z \equiv 0 \pmod 2$, $G = I_3$, $Q(u) = 2$). One-third of sites ($(x - y) \equiv 0 \pmod 3$) are excavated across 77 consecutive $(111)$ layers to form parallel honeycomb tunnels, stabilized against cooperative buckling by a single complete triangular reinforcing layer ($m = 0$).

2. **Exact Positive Equilibrium Stress Certificates (`optimize_p16.py`):**
   - Formulates force balance $\sum_{c \ni i} w_c u_c = 0$ at every particle $i \in \{0, \dots, N-1\}$ coupled with isotropic macroscopic pressure $S G = P I_d$ ($S = \sum_c w_c u_c u_c^\top$, $P > 0$) as a linear feasibility problem solved via `scipy.optimize.linprog` (`highs` backend) bounded away from zero ($w_c \ge 1$).
   - Rational solutions are converted via bounded continued-fraction approximation (`fractions.Fraction.limit_denominator`) and cleared by exact `math.lcm` / `math.gcd` to produce strictly positive integer stresses $w_c \in \mathbb{Z}_{>0}$ verified in exact integer arithmetic by `check.py`.

---

## Repository Layout & Reproduction

- `submission/packing2d.json` — Verified 2D strictly jammed disc packing ($N = 1924$, $M = 4044$).
- `submission/packing3d.json` — Verified 3D strictly jammed sphere packing ($N = 942$, $M = 3336$).
- `optimize_p16.py` — Deterministic generator and exact integer stress-certificate solver (`numpy`, `scipy`).

Run `python3 optimize_p16.py` to regenerate both packings, then verify with `python3 /path/to/tasks/jammed-packing-lowdensity/tests/check.py submission`.

---

## Literature References

1. S. Torquato and F. H. Stillinger, *"Toward the jamming threshold of sphere packings: Tunneled crystals,"* **J. Appl. Phys.** **102**, 093511 (2007).
2. S. Torquato and F. H. Stillinger, *"Jammed hard-particle packings: From Kepler to Bernal and beyond,"* **Rev. Mod. Phys.** **82**, 2633–2672 (2010).
3. R. Connelly, J. D. Shen, and A. D. Smith, *"Ball packings with periodic constraints,"* **Discrete Comput. Geom.** **52**, 754–779 (2014).
4. B. Roth and W. Whiteley, *"Tensegrity frameworks,"* **Trans. Amer. Math. Soc.** **265**, 419–446 (1981).

---

## Contributors & Attribution

- **Lead Researcher:** Demetrio Belenky (GitHub: [`@radiatus-generis`](https://github.com/radiatus-generis)) — problem formulation, lattice reinforcement design, exact integer verification workflow, and repository curation.
- **AI Research & Solver Collaborator:** **Gemini 4** — co-design and implementation of `optimize_p16.py` (exact integer Gram/supercell builders and HiGHS LP rational-to-integer stress certificate solver).
- **Solver & Runtime Stack:** Python 3, `NumPy`, `SciPy` (`scipy.optimize.linprog` / HiGHS), and standard-library exact `fractions` / `math.lcm` arithmetic.

---

## Repository Layout & Reproduction

- `submission/packing2d.json` — Verified 2D strictly jammed disc packing ($N = 1924$, $M = 4044$).
- `submission/packing3d.json` — Verified 3D strictly jammed sphere packing ($N = 942$, $M = 3336$).
- `optimize_p16.py` — Deterministic generator and exact integer stress-certificate solver (`numpy`, `scipy`).

Run `python3 optimize_p16.py` to regenerate both packings, then verify with `python3 /path/to/tasks/jammed-packing-lowdensity/tests/check.py submission`.

---

## Literature References

1. S. Torquato and F. H. Stillinger, *"Toward the jamming threshold of sphere packings: Tunneled crystals,"* **J. Appl. Phys.** **102**, 093511 (2007).
2. S. Torquato and F. H. Stillinger, *"Jammed hard-particle packings: From Kepler to Bernal and beyond,"* **Rev. Mod. Phys.** **82**, 2633–2672 (2010).
3. R. Connelly, J. D. Shen, and A. D. Smith, *"Ball packings with periodic constraints,"* **Discrete Comput. Geom.** **52**, 754–779 (2014).
4. B. Roth and W. Whiteley, *"Tensegrity frameworks,"* **Trans. Amer. Math. Soc.** **265**, 419–446 (1981).

---

## Sources & Tools
- OpenPhysics-Bench Problem 16 (`tasks/jammed-packing-lowdensity/**` at revision `latest`): https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench
- `solution/` and `answer_keys/` were excluded from download and not read.
- **Main Contributor (Research, Mathematical Formulation & Solver):** Gemini 4 (direct terminal workflow on Google Compute Engine Debian Linux VM; no `agy`).
- Runtime & Libraries: Python 3.13.5, NumPy 2.2.4, SciPy 1.15.3 (`scipy.optimize.linprog` HiGHS backend), standard-library `fractions` / `math.lcm`, and `gh` CLI.

Contributor: Demetrio Belenky | Independent researcher | radiatus-generis | solver
