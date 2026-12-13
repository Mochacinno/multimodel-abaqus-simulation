# Hand-Calculation Case Study 0: Fourier Heat Transfer & FEA Analogies (`DC2D4`)

This refresher case study bridges **structural Finite Element Analysis (FEA)** and **Fourier heat transfer** before diving into the Phase 1 viscoplasticity ([2_element_cpe4_viscoplasticity_hand_calculation_case_study.md](file:///Users/halecard/Desktop/PRI/multimodel%20abaqus%20simulation/2_element_cpe4_viscoplasticity_hand_calculation_case_study.md)) and Phase 2A Kapitza interface ([2_element_dc2d4_kapitza_thermal_case_study.md](file:///Users/halecard/Desktop/PRI/multimodel%20abaqus%20simulation/2_element_dc2d4_kapitza_thermal_case_study.md)) benchmarks.

Every concept is derived **by hand** on a 2-element `DC2D4` strip using clean SI units ($\text{m}, \text{s}, \text{K}, \text{W}, \text{J}$):
1. **Steady-State Conduction** (thermal resistance in series & $\mathbf{K}_{\text{th}}\mathbf{T} = \mathbf{Q}$),
2. **Transient Diffusion** (thermal capacitance $\mathbf{C}\dot{\mathbf{T}} + \mathbf{K}_{\text{th}}\mathbf{T} = \mathbf{Q}$ & Backward Euler), and
3. **Convection Boundary Conditions** (Robin BC as a boundary "spring").

---

## 0. The Structural ↔ Thermal FEA Rosetta Stone

If you already know structural FEA, you already know thermal FEA—the math is **identical** (in fact, thermal FEA is simpler because temperature is a **scalar** with **1 DOF per node**, `NT11`, instead of a 2D/3D displacement vector):

| Concept | Structural FEA (`CPE4`) | Fourier Heat Transfer (`DC2D4`) |
| :--- | :--- | :--- |
| **Primary Unknown (DOF)** | Displacement $\mathbf{u} = [u_x, u_y]^T$ [m] | Temperature $T$ [K] (`NT11`) |
| **Gradient** | Strain $\boldsymbol{\varepsilon} = \nabla_s \mathbf{u} = \mathbf{B}\mathbf{u}$ | Temperature gradient $\nabla T = \mathbf{B}\mathbf{T}$ [K/m] |
| **Constitutive Law** | Hooke's Law: $\boldsymbol{\sigma} = \mathbf{D}\boldsymbol{\varepsilon}$ [Pa] | Fourier's Law: $\mathbf{q} = -k \nabla T$ [W/m²] (`HFL`) |
| **Element Matrix** | Stiffness $\mathbf{K}_e = \int_\Omega \mathbf{B}^T \mathbf{D} \mathbf{B}\, dV$ | Conductivity $\mathbf{K}_{\text{th}, e} = \int_\Omega \mathbf{B}^T k \mathbf{B}\, dV$ |
| **1D Element Analog** | Axial bar stiffness $K = \dfrac{EA}{L}$ [N/m] | Thermal conductance $G = \dfrac{kA}{L} = \dfrac{1}{R_{\text{th}}}$ [W/K] |
| **Nodal Reaction** | Reaction force `RF` [N] | Reaction heat flux `RFL` [W] |
| **Inertia / Storage** | Mass $\mathbf{M}_e = \int_\Omega \rho \mathbf{N}^T \mathbf{N}\, dV$ | Capacitance $\mathbf{C}_e = \int_\Omega \rho c_p \mathbf{N}^T \mathbf{N}\, dV$ |
| **Dirichlet BC** | Fixed displacement $u = \bar{u}$ | Fixed temperature $T = \bar{T}$ |
| **Neumann BC** | Surface traction $t = \bar{t}$ | Surface heat flux $q'' = \bar{q}''$ |
| **Robin BC** | Elastic spring $f = -k_s (u - u_0)$ | Convection $q'' = h (T - T_\infty)$ |

---

## 1. Problem Setup & Geometry (Steady-State)

Consider a $2\text{ m} \times 1\text{ m}$ strip (thickness $t = 1\text{ m}$, cross-sectional area $A = 1\text{ m}^2$) discretized into **two $1\text{ m} \times 1\text{ m}$ `DC2D4` elements** sharing Nodes 2 and 5 along $x = 1\text{ m}$ (6 nodes total $\implies$ 6 scalar temperature DOFs):

```text
  Node 4 (0,1)          Node 5 (1,1)          Node 6 (2,1)
       o---------------------o---------------------o
       |                     |                     |
       |     Element 1       |     Element 2       |
       |    k_1 = 4 W/(m*K)  |    k_2 = 2 W/(m*K)  |
       |                     |                     |
       o---------------------o---------------------o
  Node 1 (0,0)          Node 2 (1,0)          Node 3 (2,0)
```

* **Element 1 connectivity (CCW):** $(1, 2, 5, 4)$, $k_1 = 4.0\text{ W/(m}\cdot\text{K)}$
* **Element 2 connectivity (CCW):** $(2, 3, 6, 5)$, $k_2 = 2.0\text{ W/(m}\cdot\text{K)}$
* **Boundary Conditions:**
  * Left edge ($x = 0$): $T_1 = T_4 = T_L = 400\text{ K}$
  * Right edge ($x = 2\text{ m}$): $T_3 = T_6 = T_R = 300\text{ K}$
  * Top & bottom edges ($y = 0, 1\text{ m}$): insulated ($q_y = 0$, natural homogeneous Neumann BC)

This leaves only **2 free unknown DOFs**: $T_2$ and $T_5$.

---

## 2. Analytical Solution (Thermal Resistance Network)

Just like two axial bars in series ($1/K_{\text{eq}} = 1/K_1 + 1/K_2$), two conducting slabs in series add their **thermal resistances** $R_{\text{th}} = L / (kA)$:

1. **Individual & total resistances:**
   $$R_1 = \frac{L_1}{k_1 A} = \frac{1.0}{4.0 \times 1.0} = 0.25\text{ K/W}, \qquad R_2 = \frac{L_2}{k_2 A} = \frac{1.0}{2.0 \times 1.0} = 0.50\text{ K/W}$$
   $$R_{\text{tot}} = R_1 + R_2 = 0.25 + 0.50 = 0.75\text{ K/W}$$

2. **Steady-state heat flow $Q$ (analogous to axial force $F$):**
   $$Q = \frac{T_L - T_R}{R_{\text{tot}}} = \frac{400 - 300}{0.75} = \frac{400}{3} \approx \mathbf{133.33\text{ W}}$$
   Since $A = 1\text{ m}^2$, the heat flux is $q''_x = Q / A = \mathbf{133.33\text{ W/m}^2}$ in both elements.

3. **Interface temperature $T_{\text{int}}$ at $x = 1\text{ m}$:**
   $$T_{\text{int}} = T_L - Q R_1 = 400 - \frac{400}{3}(0.25) = 400 - \frac{100}{3} = \mathbf{366.67\text{ K}}$$
   *(Check on Element 2: $T_R = 366.67 - \frac{400}{3}(0.50) = 300.0\text{ K}$.)*

---

## 3. Hand FEA Derivation (`DC2D4` Conductivity Matrix & Assembly)

### 3.1 Element Kinematics & $\mathbf{K}_{\text{th}, e}$

Each $1\text{ m} \times 1\text{ m}$ square maps from isoparametric coordinates $(\xi, \eta) \in [-1, 1]^2$ with bilinear shape functions:
$$N_1 = \frac{1}{4}(1-\xi)(1-\eta), \quad N_2 = \frac{1}{4}(1+\xi)(1-\eta), \quad N_3 = \frac{1}{4}(1+\xi)(1+\eta), \quad N_4 = \frac{1}{4}(1-\xi)(1+\eta)$$
The Jacobian is $\mathbf{J} = \begin{bmatrix} 0.5 & 0 \\ 0 & 0.5 \end{bmatrix}$ ($\det\mathbf{J} = 0.25$), so $\frac{\partial N_i}{\partial x} = 2\frac{\partial N_i}{\partial \xi}$ and $\frac{\partial N_i}{\partial y} = 2\frac{\partial N_i}{\partial \eta}$:
$$\mathbf{B}(\xi,\eta) = \begin{bmatrix} \frac{\partial N_1}{\partial x} & \frac{\partial N_2}{\partial x} & \frac{\partial N_3}{\partial x} & \frac{\partial N_4}{\partial x} \\ \frac{\partial N_1}{\partial y} & \frac{\partial N_2}{\partial y} & \frac{\partial N_3}{\partial y} & \frac{\partial N_4}{\partial y} \end{bmatrix} = \frac{1}{2} \begin{bmatrix} -(1-\eta) & (1-\eta) & (1+\eta) & -(1+\eta) \\ -(1-\xi) & -(1+\xi) & (1+\xi) & (1-\xi) \end{bmatrix}$$

Integrating $\mathbf{K}_{\text{th}, e} = \int_{-1}^{1}\int_{-1}^{1} \mathbf{B}^T k \mathbf{B} \det\mathbf{J}\, d\xi d\eta$ (with $t = 1\text{ m}$) yields the standard $4 \times 4$ square-element conductivity matrix:
$$\mathbf{K}_{\text{th}, e} = \frac{k}{6} \begin{bmatrix} 4 & -1 & -2 & -1 \\ -1 & 4 & -1 & -2 \\ -2 & -1 & 4 & -1 \\ -1 & -2 & -1 & 4 \end{bmatrix}$$

> **Sanity check:** Every row sums to zero (a uniform temperature $T = \text{const}$ produces zero heat flux, just like rigid-body motion produces zero strain/force).

### 3.2 Global Assembly & Solution

* **Element 1** ($k_1 = 4$, DOFs $[T_1, T_2, T_5, T_4]^T$) has prefactor $\frac{4}{6} = \frac{2}{3}$.
* **Element 2** ($k_2 = 2$, DOFs $[T_2, T_3, T_6, T_5]^T$) has prefactor $\frac{2}{6} = \frac{1}{3}$.

Writing the equilibrium equation $\sum \mathbf{K}_{\text{th}, e} \mathbf{T}_e = \mathbf{0}$ at the two free nodes ($T_2$ and $T_5$):

* **Row for Node 2** (local node 2 of Elem 1 + local node 1 of Elem 2):
  $$\frac{4}{6}(-T_1 + 4T_2 - T_5 - 2T_4) + \frac{2}{6}(4T_2 - T_3 - 2T_6 - T_5) = 0$$
  Substituting $T_1 = T_4 = 400$ and $T_3 = T_6 = 300$:
  $$\left(\frac{16}{6} + \frac{8}{6}\right)T_2 - \left(\frac{4}{6} + \frac{2}{6}\right)T_5 = \frac{4}{6}(400 + 800) + \frac{2}{6}(300 + 600)$$
  $$4T_2 - T_5 = 800 + 300 = 1100$$

* **Row for Node 5** (by symmetry in $y$):
  $$-T_2 + 4T_5 = 1100$$

Solving the $2 \times 2$ system:
$$T_2 = T_5 = \frac{1100}{3} = \mathbf{366.67\text{ K}}$$
This matches the analytical solution **exactly**.

### 3.3 Post-Processing: Heat Flux (`HFL`) & Reaction Flux (`RFL`)

* **Element heat flux (`HFL`):** Evaluating $\mathbf{q} = -k \mathbf{B}\mathbf{T}_e$ at the element center $(\xi=0, \eta=0)$:
  $$\mathbf{q}_1 = -4 \begin{bmatrix} \frac{366.67 - 400}{1.0} \\ 0 \end{bmatrix} = \begin{bmatrix} +133.33 \\ 0 \end{bmatrix}\text{ W/m}^2, \qquad \mathbf{q}_2 = -2 \begin{bmatrix} \frac{300 - 366.67}{1.0} \\ 0 \end{bmatrix} = \begin{bmatrix} +133.33 \\ 0 \end{bmatrix}\text{ W/m}^2$$
  Notice how the temperature slope is twice as steep in Element 2 ($-66.67\text{ K/m}$) as in Element 1 ($-33.33\text{ K/m}$), so the product $-k\,\partial T/\partial x$ stays continuous!

* **Nodal reaction flux (`RFL`):** At Node 1 ($x=0$, local node 1 of Elem 1):
  $$R_1 = \frac{4}{6}(4T_1 - T_2 - 2T_5 - T_4) = \frac{4}{6}\left(1600 - \frac{1100}{3} - \frac{2200}{3} - 400\right) = \frac{4}{6}(100) = +66.67\text{ W}$$
  By symmetry, $R_4 = +66.67\text{ W}$, so total heat entering at $x=0$ is $R_1 + R_4 = \mathbf{+133.33\text{ W}}$ (and leaving at $x=2$ is $R_3 + R_6 = \mathbf{-133.33\text{ W}}$).

---

## 4. Transient Diffusion: Capacitance Matrix $\mathbf{C}$ & Implicit Time Stepping

Now suppose the strip starts at a uniform initial temperature $T(x, y, 0) = 300\text{ K}$, and at $t = 0^+$ we impose $T_1 = T_4 = 400\text{ K}$ (keeping $T_3 = T_6 = 300\text{ K}$).

The governing PDE $\rho c_p \frac{\partial T}{\partial t} = k \nabla^2 T$ discretizes to:
$$\mathbf{C} \dot{\mathbf{T}} + \mathbf{K}_{\text{th}} \mathbf{T} = \mathbf{Q}$$
This is the direct analog of structural dynamics $\mathbf{M}\ddot{\mathbf{u}} + \mathbf{K}\mathbf{u} = \mathbf{F}$ (with first-order time derivative instead of second-order).

Using **lumped capacitance** (which Abaqus uses in `DC2D4` to prevent spurious spatial oscillations at small $\Delta t$), each node receives $\frac{1}{4}$ of its adjacent elements' thermal mass $\rho c_p V_e$:
* Take $\rho c_p = 4.0\text{ J/(m}^3\cdot\text{K)}$ for both elements ($V_e = 1\text{ m}^3$).
* Nodes 2 and 5 each border **two** elements, so $C_{22} = C_{55} = 2 \times \frac{1}{4}(4.0 \times 1.0) = 2.0\text{ J/K}$.

Abaqus `*HEAT TRANSFER` uses **Backward Euler** for a step $\Delta t$:
$$\left(\frac{1}{\Delta t}\mathbf{C} + \mathbf{K}_{\text{th}}\right)\mathbf{T}^{(n+1)} = \frac{1}{\Delta t}\mathbf{C}\mathbf{T}^{(n)} + \mathbf{Q}^{(n+1)}$$

For $\Delta t = 1.0\text{ s}$ starting from $\mathbf{T}^{(0)} = 300\text{ K}$, the $2 \times 2$ system for $(T_2^{(1)}, T_5^{(1)})$ simply adds $\frac{C_{ii}}{\Delta t} = 2.0$ to the diagonal of $\mathbf{K}_{\text{th}}$:
$$(4 + 2)T_2^{(1)} - T_5^{(1)} = 1100 + 2(300) \implies 6T_2^{(1)} - T_5^{(1)} = 1700$$
By symmetry ($T_2^{(1)} = T_5^{(1)}$):
$$5T_2^{(1)} = 1700 \implies T_2^{(1)} = T_5^{(1)} = \mathbf{340.0\text{ K}}$$
Notice the physical behavior: thermal inertia ($\mathbf{C}$) holds the interface at $340\text{ K}$ after $1\text{ s}$, below its eventual steady-state value of $366.67\text{ K}$!

---

## 5. Convection Boundary Condition (Robin BC as a Boundary Spring)

Finally, return to steady state, but instead of fixing $T_3 = T_6 = 300\text{ K}$, let the right edge ($x = 2\text{ m}$) cool by **convection** into air at $T_\infty = 300\text{ K}$ with $h = 2.0\text{ W/(m}^2\cdot\text{K)}$ (`*FILM` / `FilmCondition`).

### 5.1 Analytical Resistance Network
Convection adds a surface resistance $R_{\text{conv}} = \frac{1}{hA} = \frac{1}{2.0 \times 1.0} = 0.50\text{ K/W}$ in series:
$$R_{\text{tot}} = R_1 + R_2 + R_{\text{conv}} = 0.25 + 0.50 + 0.50 = 1.25\text{ K/W}$$
$$Q = \frac{400 - 300}{1.25} = \mathbf{80.0\text{ W}}, \qquad T_{\text{int}} = 400 - 80(0.25) = \mathbf{380.0\text{ K}}, \qquad T_R = 380 - 80(0.50) = \mathbf{340.0\text{ K}}$$

### 5.2 FEA Boundary Matrix
Along the right edge ($x=2$, $y \in [0, 1]$, Nodes 3 and 6), the 1D linear shape functions are $N_3 = 1 - y$ and $N_6 = y$. Integrating the convection term $q'' = h(T - T_\infty)$ gives:
$$\mathbf{K}_{\text{conv}} = h \int_0^1 \begin{bmatrix} 1-y \\ y \end{bmatrix} \begin{bmatrix} 1-y & y \end{bmatrix} dy = \frac{h}{6}\begin{bmatrix} 2 & 1 \\ 1 & 2 \end{bmatrix} = \frac{1}{3}\begin{bmatrix} 2 & 1 \\ 1 & 2 \end{bmatrix}$$
$$\mathbf{Q}_{\text{conv}} = h T_\infty \int_0^1 \begin{bmatrix} 1-y \\ y \end{bmatrix} dy = \frac{h T_\infty}{2}\begin{bmatrix} 1 \\ 1 \end{bmatrix} = \begin{bmatrix} 300 \\ 300 \end{bmatrix}\text{ W}$$

Adding $\mathbf{K}_{\text{conv}}$ to the global conductivity matrix (just like attaching an elastic foundation/spring to the right edge) and $\mathbf{Q}_{\text{conv}}$ to the right-hand side makes $T_3 = T_6 = \mathbf{340.0\text{ K}}$ and $T_2 = T_5 = \mathbf{380.0\text{ K}}$, with total heat loss $\mathbf{K}_{\text{conv}}\mathbf{T}_R - \mathbf{Q}_{\text{conv}} = [40, 40]^T\text{ W} \implies \mathbf{80.0\text{ W}}$ total.
