# OpenRSI Physics Commons — Problem 16 (`jammed-packing-lowdensity`)

**Verified Result (`tests/check.py`):**
- **Status:** `valid: true`, `milestone: L2`, `score: 22.9424`
- **Track B (2D):** `N = 1924` discs in a $50 \times 50$ reinforced kagome subpacking of the triangular lattice ($G = \begin{pmatrix} 2 & 1 \\ 1 & 2 \end{pmatrix}$), achieving $\phi_{\text{2D}} = 0.697950$ (`track2d` score `30.0`, `L2`), certified strictly jammed across all supercells.
- **Track A (3D):** `N = 942` spheres in a $3 \times 3 \times 26$ reinforced tunneled FCC crystal ($G = I_3$), achieving $\phi_{\text{3D}} = 0.496818$ (`track3d` score `19.9178`), certified strictly jammed across all supercells.
- **Method:** Exact integer lattice subpackings with positive integer contact stress certificates $w_c \ge 1$ solved via `scipy.optimize.linprog` (HiGHS) enforcing exact force equilibrium $\sum_{c \ni i} w_c u_c = 0$ and isotropic pressure $S G = P I$.

**Contributors:** Demetrio Belenky (`radiatus-generis`) & Gemini AI.
