# 2D Frame Solver: Direct Stiffness Method

![Python](https://img.shields.io/badge/python-3.9%2B-blue)
![License: MIT](https://img.shields.io/badge/license-MIT-green)

A linear elastic analysis program for **2D rigid-jointed frames**, written from first principles in Python with NumPy and Matplotlib. It uses the **direct stiffness method**: it builds each member's stiffness matrix, assembles the structure, solves for joint displacements, and recovers reactions, member end forces and bending moment and shear force diagrams.

The code is deliberately written as small, readable steps that follow the hand method. Each step comes with a test, and every run is checked by built-in equilibrium and stability checks. The aim is a solver you can follow line by line and trust because it checks itself.

**Author:** Abdullah Bin Atif, Structural Engineer
**See also:** [2D-Truss-Solver](https://github.com/abdullahbinatif/2D-Truss-Solver), the pin-jointed predecessor of this project.

---

## Contents

1. [What it does](#what-it-does)
2. [Key features](#key-features)
3. [Getting started](#getting-started)
4. [Theory](#theory)
5. [Notation compared with Hibbeler](#notation-compared-with-hibbeler)
6. [How the code works, step by step](#how-the-code-works-step-by-step)
7. [Flowchart](#flowchart)
8. [Built-in sanity checks](#built-in-sanity-checks)
9. [Worked example and validation](#worked-example-and-validation)
10. [Assumptions and limitations](#assumptions-and-limitations)
11. [Future improvements](#future-improvements)
12. [Licence](#licence)

---

## What it does

| | |
| --- | --- |
| **Structures** | 2D (plane) frames with rigid joints: portal frames, multi-bay frames, L-frames, continuous beams, sloping members (rafters) |
| **Supports** | Fixed, pinned, roller and guided supports, set per degree of freedom |
| **Loads** | Nodal forces and moments (Fx, Fy, M) and uniformly distributed loads (UDL) along members |
| **Method** | Direct stiffness method, with 3 degrees of freedom per node (u, v, θ) |
| **Outputs** | Joint displacements and rotations, support reactions, member end forces [N, V, M], BMD and SFD for every member, and figures of the frame geometry, loads and reactions |

## Key features

- **Readable, step-by-step code:** eleven small functions, each matching one step of the hand method.
- **Self-checking:** six automatic checks covering stiffness matrix symmetry, rigid-body behaviour, mechanism detection, global equilibrium, member equilibrium and diagram closure. A check that fails says what went wrong.
- **Mechanism detection:** an unstable structure is caught before solving, and the program reports which node and direction is loose.
- **Exact maximum span moment:** the point of zero shear is solved exactly, not read off a grid.
- **Plots for any number of members:** BMDs and SFDs wrap into rows of three, and every figure is saved as a PNG.
- **Validated** against a full hand calculation and closed-form textbook results (see [validation](#worked-example-and-validation)).

## Getting started

### Requirements

- Python 3.9 or newer
- NumPy, Matplotlib and Jupyter (listed in `requirements.txt`)

### Install and run

```bash
git clone https://github.com/abdullahbinatif/2D-Frame-Solver.git
cd 2D-Frame-Solver
pip install -r requirements.txt
jupyter notebook FrameSolverDirectStiffness.ipynb
```

If you use Anaconda, NumPy, Matplotlib and Jupyter are already installed: open the notebook from Jupyter or VS Code. The notebook also runs in GitHub Codespaces or Google Colab with no local setup.

### Using it

1. Run all cells once, from top to bottom (**Run All**).
2. To analyse your own frame, edit only the **Step 1: Input data** cell (nodes, elements, supports, loads), then run the solver cell and the plotting cell again.
3. The results print as labelled tables, and the four figures are saved next to the notebook.

### Repository contents

```
2D-Frame-Solver/
├── FrameSolverDirectStiffness.ipynb   # the solver, steps 1 to 11 + checks
├── figures/                           # example output for the worked example
│   ├── 1_geometry.png
│   ├── 2_reactions.png
│   ├── 3_BMD.png
│   └── 4_SFD.png
├── requirements.txt
├── LICENSE
└── README.md
```

---

## Theory

### Degrees of freedom and sign conventions

Each node has three degrees of freedom: horizontal displacement $u$, vertical displacement $v$ and rotation $\theta$. With nodes numbered from 0, node $n$ owns these global DOF numbers:

```math
u_n \rightarrow 3n, \qquad v_n \rightarrow 3n+1, \qquad \theta_n \rightarrow 3n+2
```

- **Global axes:** X to the right, Y up. Moments and rotations are positive anticlockwise.
- **Local axes of a member** running from node $i$ to node $j$: local $x$ points from $i$ to $j$, and local $y$ is local $x$ rotated 90° anticlockwise.
- **Member end forces** are the forces the nodes exert on the member, all positive in the positive local directions:

```math
\mathbf{f} = \begin{bmatrix} N_i & V_i & M_i & N_j & V_j & M_j \end{bmatrix}^T
\qquad
\mathbf{d} = \begin{bmatrix} u_i & v_i & \theta_i & u_j & v_j & \theta_j \end{bmatrix}^T
```

Under this convention a member in tension has $N_j > 0$ and $N_i < 0$.

### Local member stiffness matrix

For a prismatic Euler–Bernoulli member, $\mathbf{f} = \mathbf{k}\,\mathbf{d}$ with

```math
\mathbf{k} = \begin{bmatrix}
\frac{EA}{L} & 0 & 0 & -\frac{EA}{L} & 0 & 0 \\
0 & \frac{12EI}{L^3} & \frac{6EI}{L^2} & 0 & -\frac{12EI}{L^3} & \frac{6EI}{L^2} \\
0 & \frac{6EI}{L^2} & \frac{4EI}{L} & 0 & -\frac{6EI}{L^2} & \frac{2EI}{L} \\
-\frac{EA}{L} & 0 & 0 & \frac{EA}{L} & 0 & 0 \\
0 & -\frac{12EI}{L^3} & -\frac{6EI}{L^2} & 0 & \frac{12EI}{L^3} & -\frac{6EI}{L^2} \\
0 & \frac{6EI}{L^2} & \frac{2EI}{L} & 0 & -\frac{6EI}{L^2} & \frac{4EI}{L}
\end{bmatrix}
```

Each column is the set of end forces needed to hold the member when one end DOF moves by 1 and the other five are held at zero. $\mathbf{k}$ is symmetric and singular, with exactly three zero eigenvalues: the three rigid-body motions.

### Transformation to global axes

```math
L = \sqrt{(x_j - x_i)^2 + (y_j - y_i)^2}, \qquad c = \frac{x_j - x_i}{L}, \qquad s = \frac{y_j - y_i}{L}
```

```math
\mathbf{R} = \begin{bmatrix} c & s & 0 \\ -s & c & 0 \\ 0 & 0 & 1 \end{bmatrix},
\qquad
\mathbf{T} = \begin{bmatrix} \mathbf{R} & \mathbf{0} \\ \mathbf{0} & \mathbf{R} \end{bmatrix},
\qquad
\mathbf{k}_g = \mathbf{T}^T \mathbf{k} \, \mathbf{T}
```

$\mathbf{T}$ is orthogonal, so $\mathbf{T}^{-1} = \mathbf{T}^T$, and local displacements are $\mathbf{d}_{local} = \mathbf{T}\,\mathbf{d}_{global}$.

### Assembly, partitioning and solution

Each $\mathbf{k}_g$ is added into the structure stiffness matrix $\mathbf{K}$ at its six global DOF numbers:

```math
\text{dof} = \begin{bmatrix} 3i & 3i+1 & 3i+2 & 3j & 3j+1 & 3j+2 \end{bmatrix}
```

The DOFs are then split into free ($f$) and restrained ($r$) sets:

```math
\begin{bmatrix} \mathbf{K}_{ff} & \mathbf{K}_{fr} \\ \mathbf{K}_{rf} & \mathbf{K}_{rr} \end{bmatrix}
\begin{bmatrix} \mathbf{D}_f \\ \mathbf{D}_r \end{bmatrix} =
\begin{bmatrix} \mathbf{F}_f \\ \mathbf{F}_r \end{bmatrix}
```

With rigid supports ($\mathbf{D}_r = \mathbf{0}$):

```math
\mathbf{K}_{ff}\,\mathbf{D}_f = \mathbf{F}_f, \qquad \mathbf{R} = \mathbf{K}\,\mathbf{D} - \mathbf{F} \quad \text{(read at the restrained DOFs)}
```

### Member loads: fixed-end forces

A UDL $w$ (positive in local $+y$) is replaced by equivalent nodal loads. The clamped-end forces are

```math
\mathbf{f}_F = \begin{bmatrix} 0 & -\dfrac{wL}{2} & -\dfrac{wL^2}{12} & 0 & -\dfrac{wL}{2} & +\dfrac{wL^2}{12} \end{bmatrix}^T
```

These are applied to the structure reversed, and added back when member forces are recovered:

```math
\mathbf{F}_{eq} = -\mathbf{T}^T \mathbf{f}_F, \qquad \mathbf{f} = \mathbf{k}\,\mathbf{T}\,\mathbf{d} + \mathbf{f}_F
```

### Shear and moment along a member

With sagging moments positive, for a member with a UDL $w$ in local $y$:

```math
V(x) = V_i + w\,x, \qquad M(x) = -M_i + V_i\,x + \frac{w\,x^2}{2}, \qquad x_{max} = -\frac{V_i}{w}
```

The curves must close on the far-end values, $V(L) = -V_j$ and $M(L) = M_j$, and the code checks this (check 6).

---

## Notation compared with Hibbeler

The theory follows the stiffness method as taught in R. C. Hibbeler, *Structural Analysis*, but the notation is adapted to suit code. If you learned the method from Hibbeler, this table maps one onto the other.

| Item | Hibbeler | This solver | Why it differs |
| --- | --- | --- | --- |
| Member ends | Near end $N$, far end $F$ | Start node $i$, end node $j$ | Matches the `(i, j, section)` input tuples |
| Local axes | $x'$, $y'$ | local $x$, local $y$ | Plain names in code |
| Direction cosines | $\lambda_x = \cos\theta_x$, $\lambda_y = \cos\theta_y$ | $c$, $s$ (cosine and sine of the member angle) | Same values: $c = \lambda_x$, $s = \lambda_y$ |
| Member stiffness (local / global) | $\mathbf{k}'$ / $\mathbf{k} = \mathbf{T}^T\mathbf{k}'\mathbf{T}$ | $\mathbf{k}$ / $\mathbf{k}_g = \mathbf{T}^T\mathbf{k}\,\mathbf{T}$ | Local matrix is the one written most, so it gets the plain name |
| Member end forces | $\mathbf{q}$ | $\mathbf{f} = [N_i, V_i, M_i, N_j, V_j, M_j]$ | Names say which force is which |
| Fixed-end forces | $\mathbf{q}_0$ | $\mathbf{f}_F$ (`fF` in code) | |
| Member force recovery | $\mathbf{q} = \mathbf{k}'\mathbf{T}\mathbf{D} + \mathbf{q}_0$ | $\mathbf{f} = \mathbf{k}\,\mathbf{T}\,\mathbf{d} + \mathbf{f}_F$ | Same equation |
| Structure equation | $\mathbf{Q} = \mathbf{K}\mathbf{D}$ | $\mathbf{F} = \mathbf{K}\mathbf{D}$ | $\mathbf{F}$ is the usual name for a load vector in code |
| Partitioning | Known loads / unknown displacements $\mathbf{Q}_k, \mathbf{D}_u$; unknown reactions / known displacements $\mathbf{Q}_u, \mathbf{D}_k$; $\mathbf{K}_{11}, \mathbf{K}_{12}, \ldots$ | Free / restrained: $\mathbf{F}_f, \mathbf{D}_f, \mathbf{D}_r$, $\mathbf{K}_{ff}, \mathbf{K}_{fr}, \ldots$ and reactions $\mathbf{R}$ | Named by what the DOF is, not by what is known |
| DOF numbering | "Code numbers" from 1; unconstrained DOFs get the lowest numbers so $\mathbf{K}_{11}$ is the top-left block | DOFs numbered by node, $3n$ to $3n+2$, from 0; free and restrained sets picked out by index lists | No renumbering by hand: adding a support never changes any numbers |
| Sign convention | Positive anticlockwise moments, local forces positive along local axes | Same | No change |
| Reactions | From the $\mathbf{Q}_u$ partition | $\mathbf{R} = \mathbf{K}\mathbf{D} - \mathbf{F}$ at restrained DOFs | Equivalent; one line of code |

The biggest practical difference is DOF numbering. Hibbeler numbers the unknown displacements first so that the free block sits in the top-left corner of $\mathbf{K}$. The solver instead numbers DOFs by node and selects the free rows and columns with index lists (`K[np.ix_(free, free)]`). The equations are the same; only the bookkeeping differs.

---

## How the code works, step by step

The notebook has one cell per step. Each function does one job and passes its result to the next.

| Step | Function | Input → output | Theory |
| --- | --- | --- | --- |
| 1 | Input data | Sections, `nodes`, `elements`, `supports`, `node_loads`, `member_udl` | |
| 2 | `geometry(nodes, i, j)` | Node coordinates → $L, c, s$ | Transformation |
| 3 | `k_local(E, A, I, L)` | Section and length → 6×6 local $\mathbf{k}$ | Local stiffness |
| 4 | `T_matrix(c, s)` | Direction cosines → 6×6 $\mathbf{T}$ | Transformation |
| 5 | `fef_udl(w, L)`, `element_dofs(i, j)` | UDL → $\mathbf{f}_F$; node numbers → 6 global DOFs | Member loads, assembly |
| 6 | `assemble(...)` | All of the above, in a loop over elements → $\mathbf{K}$, $\mathbf{F}$, saved element data | Assembly |
| 7 | `partition(...)`, `solve(...)` | Supports → free/restrained lists; $\mathbf{K}, \mathbf{F}$ → $\mathbf{D}$, $\mathbf{R}$ | Partitioning |
| 8 | `member_forces(D, data)` | $\mathbf{D}$ → $\mathbf{f}$ for every member | Force recovery |
| 9 | `print_results(...)` | Labelled tables of displacements, reactions and $[N, V, M]$ | |
| 10 | `check_model(...)`, `check_results(...)` | Sanity checks 1–5 | [Checks](#built-in-sanity-checks) |
| 11 | `member_diagrams(...)` and plot functions | $V(x)$, $M(x)$ per member; four figures saved as PNG | Shear and moment |

### Step 1: input data

The model is plain Python data, kept separate from the calculations, so a new frame only changes this cell.

```python
E = 30e6                                  # kN/m2 (30 GPa concrete)
col = dict(E=E, A=0.16, I=0.4**4/12)      # 400x400 column
bm  = dict(E=E, A=0.18, I=0.3*0.6**3/12)  # 300x600 beam

nodes = np.array([[0.0, 0.0],             # node 0
                  [0.0, 4.0],             # node 1
                  [6.0, 4.0]])            # node 2

elements = [(0, 1, col),                  # (node i, node j, section)
            (1, 2, bm)]

supports = {0: (True, True, True),        # (u fixed?, v fixed?, theta fixed?)
            2: (True, True, True)}

node_loads = {1: (20.0, 0.0, 0.0)}        # node: (Fx, Fy, M), global axes
member_udl = {1: -15.0}                   # element: w along local y (kN/m)
```

A support is defined by which DOFs it fixes: a pin is `(True, True, False)` and a roller on level ground is `(False, True, False)`.

### Steps 2 to 5: element-level building blocks

- `geometry` returns the member length and direction cosines.
- `k_local` builds the 6×6 matrix from the five distinct terms $EA/L$, $12EI/L^3$, $6EI/L^2$, $4EI/L$ and $2EI/L$.
- `T_matrix` places the 3×3 rotation $\mathbf{R}$ twice on the diagonal of a 6×6 matrix.
- `fef_udl` returns $\mathbf{f}_F$, and `element_dofs` returns the six global DOF numbers.

Each of these has its own test in the notebook. For example, the column's $\mathbf{k}$ must be symmetric with three zero eigenvalues, and $\mathbf{T}^T\mathbf{T}$ must equal the identity for any angle.

### Step 6: assembly

```python
for e, (i, j, sec) in enumerate(elements):
    L, c, s = geometry(nodes, i, j)
    k = k_local(sec["E"], sec["A"], sec["I"], L)
    T = T_matrix(c, s)
    k_g = T.T @ k @ T                      # rotate to global axes
    dofs = element_dofs(i, j)
    K[np.ix_(dofs, dofs)] += k_g           # add 6x6 block into K
    fF = fef_udl(member_udl.get(e, 0.0), L)
    F[dofs] += -T.T @ fF                   # equivalent nodal loads
    data.append(dict(dofs=dofs, k=k, T=T, k_g=k_g, fF=fF, L=L, w=...))
# after the loop: add nodal loads to F, return K, F, data
```

`np.ix_(dofs, dofs)` selects the 36 cells of $\mathbf{K}$ that belong to the element, so the whole 6×6 block is added in one line. The element's $\mathbf{k}$, $\mathbf{T}$ and $\mathbf{f}_F$ are saved for force recovery later.

### Steps 7 and 8: solve and recover

```python
D[free] = np.linalg.solve(K[np.ix_(free, free)], F[free])   # K_ff D_f = F_f
R[restrained] = (K @ D - F)[restrained]                      # reactions
f = k @ T @ D[dofs] + fF                                     # per member
```

`np.linalg.solve` is used instead of inverting $\mathbf{K}_{ff}$: it is faster and more accurate.

### Steps 9 to 11: results, checks and plots

Results print as aligned tables with plain f-strings. The checks run before and after solving (next section). The plotting step computes $V(x)$ and $M(x)$ at 51 points per member, plus the exact zero-shear point, and saves four figures: the geometry with loads, the reactions, the BMDs and the SFDs.

---

## Flowchart

```mermaid
flowchart TD
    A["<b>Step 1 · Input data</b><br/>nodes, elements, supports,<br/>node_loads, member_udl"] --> B

    subgraph ASM ["Step 6 · assemble(): loop over every element (i, j, section)"]
        direction TB
        B["Step 2 · geometry()<br/>L, c, s"] --> C["Step 3 · k_local()<br/>6×6 local k"]
        C --> D1["Step 4 · T_matrix()<br/>6×6 rotation T"]
        D1 --> E1["k_g = Tᵀ k T<br/>global member stiffness"]
        E1 --> F1["Step 5 · element_dofs()<br/>6 global DOF numbers"]
        F1 --> G1["K[dofs] += k_g"]
        G1 --> H1["Step 5 · fef_udl()<br/>fixed-end forces f_F"]
        H1 --> I1["F[dofs] += −Tᵀ f_F<br/>save k, T, f_F to data"]
        I1 -->|next element| B
    end

    I1 -->|all elements done| J["After the loop:<br/>add node_loads to F<br/>return K, F, data"]
    J --> P["Step 7 · partition()<br/>free and restrained DOF lists"]
    P --> CM{"check_model()<br/>1 symmetry · 2 rigid body · 3 stability"}
    CM -->|fail| X1["Stop: matrix error<br/>or mechanism (reports loose DOF)"]
    CM -->|pass| S["Step 7 · solve()<br/>K_ff D_f = F_f → D<br/>R = K D − F"]
    S --> MF["Step 8 · member_forces()<br/>f = k T d + f_F"]
    MF --> PR["Step 9 · print_results()<br/>displacements, reactions, N V M"]
    PR --> CR{"check_results()<br/>4 global equilibrium · 5 member equilibrium"}
    CR -->|fail| X2["FAIL message<br/>lost load or missing f_F"]
    CR -->|pass| MD["Step 11 · member_diagrams()<br/>V(x), M(x) per member<br/>check 6: curves close on j-end forces"]
    MD --> PL["Step 11 · plots<br/>geometry · reactions · BMD · SFD<br/>saved as PNG"]

    style ASM fill:#f5f5f5,stroke:#999
    style J fill:#fff4d6,stroke:#e0a800
    style X1 fill:#fde2e2,stroke:#d33
    style X2 fill:#fde2e2,stroke:#d33
    style PL fill:#e3f0fb,stroke:#2a7ab8
```

The only loop is inside `assemble()`. Everything after it runs once. Nodal loads and the `return` must sit outside the loop: indented inside it, the function returns after the first element, and checks 4 and 5 catch the missing load.

---

## Built-in sanity checks

| # | Check | Runs | Catches |
| --- | --- | --- | --- |
| 1 | $\mathbf{K}$ is symmetric | Before solving | Typos in $\mathbf{k}$, wrong transformation order |
| 2 | Every $\mathbf{k}_g$ gives zero force for rigid-body motion (slide X, slide Y, rotate) | Before solving | Wrong sign or term in $\mathbf{k}$ or $\mathbf{T}$ |
| 3 | $\mathbf{K}_{ff}$ has no zero eigenvalue | Before solving | Mechanisms: missing supports or too many releases. Reports the loose node and DOF |
| 4 | $\Sigma F_x = \Sigma F_y = \Sigma M = 0$ over reactions and all loads | After solving | Lost loads, wrong equivalent nodal loads, reaction sign errors |
| 5 | Each member is in equilibrium under its own end forces and load | After solving | Forgetting $+\mathbf{f}_F$ in force recovery |
| 6 | $V(L) = -V_j$ and $M(L) = M_j$ for every member | Before plotting | Sign errors in the diagram equations |

Tolerances are relative to the largest stiffness or reaction, so the checks work in any consistent units. Each check was tested by planting the bug it targets and confirming it was caught.

---

## Worked example and validation

### Input: L-frame

![Geometry and applied loads](figures/1_geometry.png)

| Item | Value |
| --- | --- |
| Column E0, N0 (0, 0) → N1 (0, 4) | 400 × 400 mm, L = 4 m |
| Beam E1, N1 (0, 4) → N2 (6, 4) | 300 × 600 mm, L = 6 m |
| Material | E = 30 GPa (concrete) |
| Supports | Fixed at N0 and N2 |
| Loads | 20 kN horizontal at N1; 15 kN/m downward UDL on the beam |

With one free node, $\mathbf{K}_{ff}$ is 3×3, so the full solution can also be done by hand:

```math
\begin{bmatrix} 912000 & 0 & 24000 \\ 0 & 1209000 & 27000 \\ 24000 & 27000 & 172000 \end{bmatrix}
\begin{bmatrix} u_1 \\ v_1 \\ \theta_1 \end{bmatrix} =
\begin{bmatrix} 20 \\ -45 \\ -45 \end{bmatrix}
```

### Output

```
DISPLACEMENTS (free DOFs; m, rad)
  Node 1  u     =  2.8791e-05
  Node 1  v     = -3.1398e-05
  Node 1  theta = -2.6072e-04

REACTIONS (global axes; kN, kNm)
                 Rx        Ry         M
  Node 0       5.91     37.68     -7.65
  Node 2     -25.91     52.32    -59.93

MEMBER END FORCES (local axes; kN, kNm)
                 N_i      V_i      M_i      N_j      V_j      M_j
  Element 0    37.68    -5.91    -7.65   -37.68     5.91   -15.99
  Element 1    25.91    37.68    15.99   -25.91    52.32   -59.93
All checks passed
```

![Support reactions](figures/2_reactions.png)

![Bending moment diagrams](figures/3_BMD.png)

![Shear force diagrams](figures/4_SFD.png)

The beam carries 16.0 kNm hogging at N1, **31.3 kNm sagging at 2.51 m** from N1, and 59.9 kNm hogging at the wall.

### Validation

| Test | Reference | Result |
| --- | --- | --- |
| L-frame above | Full hand calculation (3×3 solve by substitution) | Displacements, reactions and member forces match to 0.01 |
| Cantilever, point load at tip | $\delta = PL^3/3EI$, $\theta = PL^2/2EI$ | Exact |
| Fixed–fixed beam, UDL | $\delta = wL^4/384EI$, $M_{end} = wL^2/12$, $M_{mid} = wL^2/24$ | Exact |
| Simply supported beam, UDL | $\delta = 5wL^4/384EI$ | Exact |
| Cantilever rotated 30° | Same deflection normal to the member as the horizontal case | Exact (tests $\mathbf{T}$) |
| Cantilever split into 2 elements | Same tip deflection as 1 element | Exact (tests assembly) |
| Symmetric portal, gravity | Symmetric reactions and equal and opposite joint rotations | Exact |
| Portal, sway load | $\Sigma R_x = -H$; base moments close to the $Hh/4$ estimate | Passes |
| Unstable model (pin instead of fixed base) | Must be rejected | Check 3 reports the loose DOF |
| Planted bugs (sign error in $\mathbf{k}$, missing $\mathbf{f}_F$) | Must be caught | Checks 2 and 5 fail as intended |

---

## Assumptions and limitations

**Assumptions**

- Linear elastic material; small displacements (first-order analysis, no P-delta or buckling).
- Euler–Bernoulli beam theory: shear deformation ignored. This is accurate for slender members; for deep members (span/depth below about 5) shear deformation becomes significant.
- Prismatic members: $E$, $A$ and $I$ are constant along each member.
- All joints are rigid (moment-transferring).
- **Units:** the solver has no built-in units, so any consistent set works. The examples use **kN and m**, so $E$ is in kN/m², moments are in kNm and displacements are in m.

**Limitations**

- 2D (plane) frames only, with bending about one axis.
- Member loads are limited to full-length UDLs acting along local $y$. Gravity on a sloping member must first be resolved into local components, and point loads within a span need an extra node at the load point.
- No member-end releases (hinges), support settlements, spring supports, inclined rollers or thermal loads yet.
- Single load case per run; no load combinations.
- Dense matrices: fine for frames with hundreds of nodes, but not optimised for very large models.

---

## Future improvements

- Point loads and partial UDLs within a member, using fixed-end-force tables.
- Member-end moment releases (hinges) through static condensation.
- Support settlements, spring supports and inclined rollers.
- Thermal loading and prestress, through the same fixed-end-force route.
- Load cases and ULS/SLS combinations.
- Deflected-shape plot and axial force diagram.
- Input from CSV or Excel files instead of editing the notebook.
- Cross-check against commercial software (for example SAP2000 or ETABS) for larger frames.
- A 3D frame version (6 DOF per node).

---

## Licence

This project is released under the [MIT Licence](LICENSE).

Copyright © 2026 **Abdullah Bin Atif**
