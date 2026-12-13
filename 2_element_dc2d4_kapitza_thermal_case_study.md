# Hand-Calculation Case Study 2A: 2-Element `DC2D4` Thermal Conduction with Kapitza Interface (`GAPCON`)

This benchmark is the **Phase 2A** verification gate outlined in [project_motivation.md](file:///Users/halecard/Desktop/PRI/multimodel%20abaqus%20simulation/project_motivation.md) and serves as the thermal-interface counterpart to the Phase 1 mechanical benchmark in [2_element_cpe4_viscoplasticity_hand_calculation_case_study.md](file:///Users/halecard/Desktop/PRI/multimodel%20abaqus%20simulation/2_element_cpe4_viscoplasticity_hand_calculation_case_study.md).

Whereas Phase 1 verified nonlinear constitutive integration (`UMAT`) and Newton-Raphson equilibrium across a **continuous** mechanical interface, Phase 2A verifies:
1. Steady-state 2D finite element heat conduction (`DC2D4`),
2. **Discontinuous interfacial temperature jumps** (Kapitza thermal boundary resistance $R_K = 1/G_K$) using **split interface nodes** and the Abaqus **`GAPCON`** user subroutine, and
3. Thermal homogenization ($k_{\text{eff}}$) across an interface before introducing transient Two-Temperature Model (TTM) kinetics (`UMATHT` / `HETVAL`, Case Study 2B) and thermo-mechanical coupling (`CPE4T` + CZM damage $G_K(d)$, Phase 3).

---

## 1. Problem Setup, Geometry & Consistent Units

### Geometry & Split-Node Interface

Consider the exact same $2\text{ mm} \times 1\text{ mm}$ domain from Case Study 1 (two $1\text{ mm} \times 1\text{ mm}$ square elements, thickness $t = 1\text{ mm}$):
* **Element 1** ($0 \le x \le 1\text{ mm}$, $0 \le y \le 1\text{ mm}$): Metallic nanoparticle inclusion phase ($\Omega_p$).
* **Element 2** ($1 \le x \le 2\text{ mm}$, $0 \le y \le 1\text{ mm}$): Dielectric/polymer matrix phase ($\Omega_m$).

**Crucial Topological Difference from Case Study 1:**  
In Case Study 1 (`CPE4R`), Element 1 and Element 2 shared Nodes 2 and 5 along $x = 1\text{ mm}$ because displacements were continuous. Here, Kapitza resistance causes a temperature jump $\Delta T_K = T_l - T_m \neq 0$ across $x = 1\text{ mm}$. Therefore, the interface nodes **must be split (duplicated)**, giving **8 nodes** (each with 1 thermal DOF, `NT11`):

```text
  Node 4 (0,1)       Node 3 (1,1) | Node 8 (1,1)       Node 7 (2,1)
       o------------------o       |       o------------------o
       |                  |       |       |                  |
       |    Element 1     |  G_K  |       |    Element 2     |
       |   (Inclusion)    | <===> |       |     (Matrix)     |
       |       k_1        |       |       |       k_2        |
       o------------------o       |       o------------------o
  Node 1 (0,0)       Node 2 (1,0) | Node 5 (1,0)       Node 6 (2,0)
```

* **Element 1 connectivity (CCW):** $(1, 2, 3, 4)$ — matches the bilinear shape function ordering; right face at $x = 1\text{ mm}$ is **Face 2 (`S2`)**.
* **Element 2 connectivity (CCW):** $(5, 6, 7, 8)$ — matches the bilinear shape function ordering; left face at $x = 1\text{ mm}$ is **Face 4 (`S4`)**.
* Coincident interface pairs at $x = 1\text{ mm}$: Node 2 $\leftrightarrow$ Node 5 ($y = 0$) and Node 3 $\leftrightarrow$ Node 8 ($y = 1$).

### Consistent Unit System (`mm-tonne-s-mW-K`)

To remain 100% compatible with Case Study 1 (`mm`, `N`, `s`, `MPa`) when coupling thermal and mechanical fields in Phase 3 (`CPE4T`), use consistent Abaqus `mm-tonne-s` thermal units:
* Length: $\text{mm}$, Time: $\text{s}$, Temperature: $\text{K}$
* Energy: $\text{N}\cdot\text{mm} = 10^{-3}\text{ J} = \text{mJ}$, Power (heat rate $Q$): $\text{mJ/s} = \text{mW}$
* Heat flux ($q''$): $\text{mW/mm}^2$
* Thermal conductivity ($k$): $\text{mW/(mm}\cdot\text{K)}$ *(numerically identical to $\text{W/(m}\cdot\text{K)}$)*
* Kapitza conductance ($G_K$): $\text{mW/(mm}^2\cdot\text{K)}$

### Material, Interface & Boundary Parameters

Choose clean constants so bulk and interface thermal resistances are directly comparable (mirroring nanoscale $50\text{–}200\text{ nm}$ RVEs where $R_K \sim L/k_m$) and sum to $R_{\text{tot}} = 1.00$:

* **Element 1 (Inclusion):** $k_1 = 4.0\text{ mW/(mm}\cdot\text{K)}$
* **Element 2 (Matrix):** $k_2 = 2.0\text{ mW/(mm}\cdot\text{K)}$
* **Kapitza interface conductance:** $G_K = 4.0\text{ mW/(mm}^2\cdot\text{K)}$ $\implies R_K = 1/G_K = 0.25\text{ K}\cdot\text{mm}^2/\text{mW}$
* **Dirichlet boundary conditions (DOF 11):**
  * Left edge ($x = 0\text{ mm}$): $T_1 = T_4 = T_L = 400\text{ K}$
  * Right edge ($x = 2\text{ mm}$): $T_6 = T_7 = T_R = 300\text{ K}$
  * Top and bottom edges ($y = 0, 1\text{ mm}$): insulated (natural homogeneous Neumann BC, $q_y = 0$)

This leaves **4 free unknown nodal temperatures**:

$$
\mathbf{T}_{\text{free}} = \begin{bmatrix} T_2 \\ T_3 \\ T_5 \\ T_8 \end{bmatrix}
$$

---

## 2. Analytical Benchmark (1D Series Thermal Network)

Because top and bottom boundaries are insulated and properties are uniform in $y$, heat flows strictly in $+x$ ($q_y = 0$). Treating each subdomain and the Kapitza interface as thermal resistors in series (area $A = t \cdot L_y = 1 \times 1 = 1\text{ mm}^2$):

1. **Individual thermal resistances:**
   $$R_1 = \frac{L_1}{k_1} = \frac{1.0}{4.0} = 0.25\text{ K}\cdot\text{mm}^2/\text{mW}$$
   $$R_K = \frac{1}{G_K} = \frac{1.0}{4.0} = 0.25\text{ K}\cdot\text{mm}^2/\text{mW}$$
   $$R_2 = \frac{L_2}{k_2} = \frac{1.0}{2.0} = 0.50\text{ K}\cdot\text{mm}^2/\text{mW}$$
   $$R_{\text{tot}} = R_1 + R_K + R_2 = 0.25 + 0.25 + 0.50 = 1.00\text{ K}\cdot\text{mm}^2/\text{mW}$$

2. **Steady-state heat flux $q''_x$:**
   $$q''_x = \frac{T_L - T_R}{R_{\text{tot}}} = \frac{400 - 300}{1.00} = 100.0\text{ mW/mm}^2$$

3. **Exact nodal temperatures and Kapitza jump:**
   * **Inclusion side at $x = 1^-\text{ mm}$ (Nodes 2 & 3):**
     $$T_{\text{int},1} = T_L - q''_x R_1 = 400 - 100(0.25) = \mathbf{375.0\text{ K}}$$
   * **Kapitza temperature jump:**
     $$\Delta T_K = T_{\text{int},1} - T_{\text{int},2} = q''_x R_K = 100(0.25) = \mathbf{25.0\text{ K}}$$
   * **Matrix side at $x = 1^+\text{ mm}$ (Nodes 5 & 8):**
     $$T_{\text{int},2} = T_{\text{int},1} - \Delta T_K = 375 - 25 = \mathbf{350.0\text{ K}}$$
   * **Right boundary check at $x = 2\text{ mm}$:** $T_R = 350 - 100(0.50) = 300.0\text{ K}$ (exact).

4. **Effective homogenized conductivity $k_{\text{eff}}$:**
   $$k_{\text{eff}} = \frac{L_1 + L_2}{R_{\text{tot}}} = \frac{2.0}{1.00} = \mathbf{2.00\text{ mW/(mm}\cdot\text{K)}}$$
   *(Comparison without Kapitza resistance, $G_K \to \infty$: $R_{\text{no-}K} = 0.25 + 0.50 = 0.75 \implies k_{\text{eff, no-}K} = 2.0/0.75 = 2.667\text{ mW/(mm}\cdot\text{K)}$. Thus Kapitza resistance degrades the effective transverse conductivity by $25\%$.)*

---

## 3. Element Kinematics & Conductivity Matrix (`DC2D4`)

Both elements are $1\text{ mm} \times 1\text{ mm}$ squares mapped from isoparametric coordinates $(\xi, \eta) \in [-1, 1]^2$:

$$
\mathbf{J} = \begin{bmatrix} 0.5 & 0 \\ 0 & 0.5 \end{bmatrix}, \qquad \det\mathbf{J} = 0.25, \qquad \mathbf{J}^{-1} = \begin{bmatrix} 2 & 0 \\ 0 & 2 \end{bmatrix}
$$

Using standard bilinear shape functions $N_i(\xi,\eta) = \frac{1}{4}(1+\xi_i\xi)(1+\eta_i\eta)$ ordered CCW with $(\xi_i,\eta_i) \in \{(-1,-1),(1,-1),(1,1),(-1,1)\}$, the thermal gradient matrix $\mathbf{B}_T = \begin{bmatrix} \frac{\partial N_i}{\partial x} \\ \frac{\partial N_i}{\partial y} \end{bmatrix}$ is:

$$
\mathbf{B}_T(\xi, \eta) = \frac{1}{2} \begin{bmatrix} -(1-\eta) & (1-\eta) & (1+\eta) & -(1+\eta) \\ -(1-\xi) & -(1+\xi) & (1+\xi) & (1-\xi) \end{bmatrix}
$$

Integrating with full **$2 \times 2$ Gauss quadrature** ($\xi, \eta = \pm\frac{1}{\sqrt{3}}$, weights $w_g = 1$) and thickness $t = 1\text{ mm}$:

$$
\mathbf{K}^{(e)} = \int_{-1}^{1}\int_{-1}^{1} k^{(e)} \, \mathbf{B}_T^T \mathbf{B}_T \, t \det\mathbf{J} \, d\xi\,d\eta = \frac{k^{(e)}}{6} \begin{bmatrix} 4 & -1 & -2 & -1 \\ -1 & 4 & -1 & -2 \\ -2 & -1 & 4 & -1 \\ -1 & -2 & -1 & 4 \end{bmatrix}
$$

Substituting $k_1 = 4.0$ and $k_2 = 2.0$:

$$
\mathbf{K}^{(1)} = \frac{2}{3} \begin{bmatrix} 4 & -1 & -2 & -1 \\ -1 & 4 & -1 & -2 \\ -2 & -1 & 4 & -1 \\ -1 & -2 & -1 & 4 \end{bmatrix}, \qquad \mathbf{K}^{(2)} = \frac{1}{3} \begin{bmatrix} 4 & -1 & -2 & -1 \\ -1 & 4 & -1 & -2 \\ -2 & -1 & 4 & -1 \\ -1 & -2 & -1 & 4 \end{bmatrix}
$$

---

## 4. Kapitza Interface Matrix & Global Assembly

Along the interface edge $x = 1\text{ mm}$ ($y \in [0, 1]\text{ mm}$), the interfacial heat transfer variational term is:

$$
\Pi_{\text{int}} = \frac{1}{2} \int_0^1 G_K \, \big(T_{\text{inc}}(y) - T_{\text{mat}}(y)\big)^2 \, t \, dy
$$

Interpolating along the edge with linear 1D shape functions $N_1(\eta) = \frac{1-\eta}{2}$ and $N_2(\eta) = \frac{1+\eta}{2}$ on the interface DOF vector $\mathbf{T}_{\text{int}} = [T_2, T_3, T_5, T_8]^T$ gives the **consistent (surface-to-surface)** interface matrix:

$$
\mathbf{K}_{\text{int}}^{\text{cons}} = \frac{G_K L_y t}{6} \begin{bmatrix} 2 & 1 & -2 & -1 \\ 1 & 2 & -1 & -2 \\ -2 & -1 & 2 & 1 \\ -1 & -2 & 1 & 2 \end{bmatrix} = \frac{2}{3} \begin{bmatrix} 2 & 1 & -2 & -1 \\ 1 & 2 & -1 & -2 \\ -2 & -1 & 2 & 1 \\ -1 & -2 & 1 & 2 \end{bmatrix}
$$

*(Note: Under **node-to-surface** lumped integration, the diagonal blocks become $\frac{G_K L_y t}{2}\mathbf{I}$ instead of $\frac{G_K L_y t}{6}\begin{bmatrix}2 & 1 \\ 1 & 2\end{bmatrix}$; because $T$ is uniform in $y$, both discretizations yield the exact same nodal temperatures and fluxes!)*

### Assemble Free-DOF System ($\mathbf{K}_{\text{free}} \mathbf{T}_{\text{free}} = \mathbf{Q}_{\text{free}}$)

Assembling Element 1 (`[1, 2, 3, 4]`), Element 2 (`[5, 6, 7, 8]`), and $\mathbf{K}_{\text{int}}^{\text{cons}}$ (`[2, 3, 5, 8]`) and extracting the 4 free rows/columns $[2, 3, 5, 8]$:

* For Nodes 2 & 3, the $(2,3)$ coupling in Element 1 ($-2/3$) cancels the $(2,3)$ coupling in $\mathbf{K}_{\text{int}}^{\text{cons}}$ ($+2/3$) cleanly to $0$:

$$
\mathbf{K}_{\text{free}} = \frac{1}{3} \begin{bmatrix}
12 &  0 & -4 & -2 \\
 0 & 12 & -2 & -4 \\
-4 & -2 &  8 &  1 \\
-2 & -4 &  1 &  8
\end{bmatrix}\text{ mW/K}
$$

Computing the prescribed-temperature load vector $\mathbf{Q}_{\text{free}} = -\mathbf{K}_{\text{free,pres}}\mathbf{T}_{\text{pres}}$ from $T_1 = T_4 = 400\text{ K}$ and $T_6 = T_7 = 300\text{ K}$:

* Row $T_2$: $-\frac{4}{6}\big((-1)(400) + (-2)(400)\big) = \frac{2}{3}(1200) = 800\text{ mW}$
* Row $T_3$: $-\frac{4}{6}\big((-2)(400) + (-1)(400)\big) = \frac{2}{3}(1200) = 800\text{ mW}$
* Row $T_5$: $-\frac{2}{6}\big((-1)(300) + (-2)(300)\big) = \frac{1}{3}(900) = 300\text{ mW}$
* Row $T_8$: $-\frac{2}{6}\big((-2)(300) + (-1)(300)\big) = \frac{1}{3}(900) = 300\text{ mW}$

$$
\frac{1}{3} \begin{bmatrix}
12 &  0 & -4 & -2 \\
 0 & 12 & -2 & -4 \\
-4 & -2 &  8 &  1 \\
-2 & -4 &  1 &  8
\end{bmatrix}
\begin{bmatrix} T_2 \\ T_3 \\ T_5 \\ T_8 \end{bmatrix}
=
\begin{bmatrix} 800 \\ 800 \\ 300 \\ 300 \end{bmatrix}
$$

By symmetry ($T_2 = T_3 = T_{\text{int},1}$ and $T_5 = T_8 = T_{\text{int},2}$):
1. Rows 1 & 2: $\frac{1}{3}(12 T_{\text{int},1} - 6 T_{\text{int},2}) = 800 \implies 2 T_{\text{int},1} - T_{\text{int},2} = 400$
2. Rows 3 & 4: $\frac{1}{3}(-6 T_{\text{int},1} + 9 T_{\text{int},2}) = 300 \implies -2 T_{\text{int},1} + 3 T_{\text{int},2} = 300$

Adding (1) and (2):
$$2 T_{\text{int},2} = 700 \implies \mathbf{T_5 = T_8 = 350.0\text{ K}}, \qquad \mathbf{T_2 = T_3 = 375.0\text{ K}}$$

---

## 5. Post-Processing (`HFL`, `RFL11`) & Thermal $\text{FE}^2$ Upscaling

### Element Heat Fluxes (`HFL`)
Using Fourier's law $\mathbf{q}^{(e)} = -k^{(e)} \mathbf{B}_T \mathbf{T}^{(e)}$ at all 4 Gauss points:
* **Element 1:** $\frac{\partial T}{\partial x} = \frac{375 - 400}{1.0} = -25.0\text{ K/mm}, \; \frac{\partial T}{\partial y} = 0$
  $$\text{HFL1}^{(1)} = -k_1 \frac{\partial T}{\partial x} = -4.0(-25.0) = \mathbf{+100.0\text{ mW/mm}^2}, \qquad \text{HFL2}^{(1)} = \mathbf{0.0}$$
* **Element 2:** $\frac{\partial T}{\partial x} = \frac{300 - 350}{1.0} = -50.0\text{ K/mm}, \; \frac{\partial T}{\partial y} = 0$
  $$\text{HFL1}^{(2)} = -k_2 \frac{\partial T}{\partial x} = -2.0(-50.0) = \mathbf{+100.0\text{ mW/mm}^2}, \qquad \text{HFL2}^{(2)} = \mathbf{0.0}$$

### Nodal Reaction Heat Fluxes (`RFL11`)
Evaluating $\mathbf{Q}_{\text{glob}} = \mathbf{K}_{\text{glob}}\mathbf{T}$ across all 8 nodes gives the external nodal heat supply required to maintain the prescribed temperatures:
* **Left boundary ($x = 0$):** $\text{RFL11}_1 = \text{RFL11}_4 = \mathbf{+50.0\text{ mW}}$ *(total $+100.0\text{ mW}$ entering the domain)*
* **Right boundary ($x = 2$):** $\text{RFL11}_6 = \text{RFL11}_7 = \mathbf{-50.0\text{ mW}}$ *(total $-100.0\text{ mW}$ leaving the domain)*
* **Interface nodes ($x = 1$):** $\text{RFL11}_2 = \text{RFL11}_3 = \text{RFL11}_5 = \text{RFL11}_8 = \mathbf{0.0\text{ mW}}$

### Thermal $\text{FE}^2$ Homogenization Note
In thermal $\text{FE}^2$ upscaling with interfacial temperature jumps $[\![T]\!] = T_{\text{inc}} - T_{\text{mat}}$, the macroscopic heat flux is volume-averaged:
$$\bar{q}_x = \frac{1}{|V_{\text{RVE}}|} \int_{V_{\text{RVE}}} q_x \, dV = \frac{1}{2}(100.0 + 100.0) = 100.0\text{ mW/mm}^2$$
while the macroscopic temperature gradient includes the **interface jump contribution**:
$$\bar{G}_x = \frac{T_R - T_L}{L_{\text{RVE}}} = \frac{1}{|V_{\text{RVE}}|} \left( \int_{\Omega_p \cup \Omega_m} \frac{\partial T}{\partial x}\,dV - \int_{\Gamma_{\text{int}}} [\![T]\!] n_x \, d\Gamma \right) = \frac{1}{2}\big((-25.0) + (-50.0) - 25.0\big) = -50.0\text{ K/mm}$$
Hence $k_{\text{eff}} = -\bar{q}_x / \bar{G}_x = -100.0 / (-50.0) = \mathbf{2.00\text{ mW/(mm}\cdot\text{K)}}$.

---

## 6. Abaqus Simulation Guide (CAE + `GAPCON` Subroutine)

You can run this either directly from the provided input deck [kapitza_2elem.inp](file:///Users/halecard/Desktop/PRI/multimodel%20abaqus%20simulation/kapitza_2elem.inp) or build it from scratch in **Abaqus/CAE** using the exact steps below. Both link to [gapcon.for](file:///Users/halecard/Desktop/PRI/multimodel%20abaqus%20simulation/gapcon.for).

### What You Need
* **Element type:** `DC2D4` (4-node linear 2D heat transfer quadrilateral; DOF `11` only).
* **Step type:** `*HEAT TRANSFER, STEADY STATE` (linear steady-state thermal step).
* **Interface mechanics:** **Two separate parts/instances** (or unmerged mesh regions) so nodes at $x = 1$ are duplicated, paired via `*CONTACT PAIR, TYPE=SURFACE TO SURFACE` and `*GAP CONDUCTANCE, USER`.
* **User subroutine:** `gapcon.for` (compiled by Abaqus/Standard at runtime).

### Step-by-Step Abaqus/CAE Build Guide

1. **Part Module — Create Two Separate 2D Planar Parts**  
   *(Do NOT create one partitioned part and mesh it continuously, or Abaqus will share nodes at $x=1$ and prevent the Kapitza jump!)*
   * `Part-Inclusion`: 2D Planar, Deformable, Shell. Sketch rectangle from $(0,0)$ to $(1,1)$.
   * `Part-Matrix`: 2D Planar, Deformable, Shell. Sketch rectangle from $(1,0)$ to $(2,1)$ *(or $(0,0)$ to $(1,1)$ and translate in Assembly)*.

2. **Property Module — Materials & Sections**
   * Create `MAT_INCLUSION`: **Thermal $\rightarrow$ Conductivity**, Isotropic = `4.0`.
   * Create `MAT_MATRIX`: **Thermal $\rightarrow$ Conductivity**, Isotropic = `2.0`.
   * *(Steady-state conduction does not require Density or Specific Heat; you will add those in Case Study 2B for transient TTM.)*
   * Create `SEC_INCLUSION` and `SEC_MATRIX` (**Solid, Homogeneous**, Plane stress/strain thickness = `1.0`) and assign them to their respective parts.

3. **Assembly Module — Instance Both Parts**
   * Instance `Part-Inclusion` and `Part-Matrix` cleanly so their edges meet at $x = 1.0$ without merging (`Merge/Cut` must **not** be used).
   * Create Node/Geometry Sets: `LEFT_EDGE` ($x=0$), `RIGHT_EDGE` ($x=2$), `ALL_NODES` (both parts).
   * Create Surfaces: `SURF_INC` (right edge of Inclusion at $x=1$, **Slave**) and `SURF_MAT` (left edge of Matrix at $x=1$, **Master**).

4. **Step Module — Heat Transfer (Steady-State)**
   * **Step $\rightarrow$ Create:** Procedure = **Heat transfer**, Name = `HeatStep`.
   * Response: **Steady-state**. Time period = `1.0`. Incrementation: Initial = `1.0`, Minimum = `1e-5`, Maximum = `1.0`.

5. **Interaction Module — `GAPCON` Thermal Contact**
   * **Interaction Property $\rightarrow$ Create:** Type = **Contact**, Name = `KAPITZA_INT`.
   * Inside the Contact Property editor: **Thermal $\rightarrow$ Thermal Conductance**.
   * Set **Definition** to **User-defined** *(writes `*Gap Conductance, USER`)* and click **OK**.
   * **Interaction $\rightarrow$ Create:** Step = `HeatStep`, Type = **Surface-to-surface contact (Standard)**.
     * Master surface = `SURF_MAT`, Slave surface = `SURF_INC`, Contact interaction property = `KAPITZA_INT`.

6. **Load Module — Initial Temperature & Boundary Conditions**
   * **Predefined Field $\rightarrow$ Create** in `Initial`: **Other $\rightarrow$ Temperature**, select `ALL_NODES`, Magnitude = `300.0`.
   * **BC $\rightarrow$ Create** in `HeatStep`: **Other $\rightarrow$ Temperature**:
     * `BC_LEFT` on `LEFT_EDGE`: Magnitude = `400.0`.
     * `BC_RIGHT` on `RIGHT_EDGE`: Magnitude = `300.0`.

7. **Mesh Module — `DC2D4` Elements**
   * Seed each part globally with **Approximate global size = `1.0`**.
   * **Mesh $\rightarrow$ Element Type:** Family = **Heat Transfer**, Geometric Order = **Linear** (`DC2D4`).
   * Mesh both instances (verify 1 element per part, 8 total nodes).

8. **Output Requests & `.dat` Print Tables (Keyword Edit)**
   * In **Field Output Request** (`F-Output-1`), ensure **`NT`** (Nodal temperature), **`HFL`** (Heat flux vector), and **`RFL`** (Reaction fluxes) are checked.
   * To print exact tables to `.dat` for automated verification (like Case Study 1), open **Model $\rightarrow$ Edit Keywords** and add right before `*End Step`:
     ```abq
     *NODE PRINT, NSET=ALL_NODES, FREQUENCY=1
     NT11, RFL11
     *EL PRINT, ELSET=ALL_ELEMS, FREQUENCY=1
     HFL
     ```

9. **Job Module — Submit with User Subroutine**
   * **Job $\rightarrow$ Create:** Under the **General** tab, set **User subroutine file** to `gapcon.for` (or run from CLI):
     ```bash
     abaqus job=Kapitza-2Elem input=kapitza_2elem.inp user=gapcon.for interactive
     ```

---

## 7. Verification Against Hand Calculations

Once the job finishes (`Kapitza-2Elem.dat` and `Kapitza-2Elem.msg`), compare the Abaqus output against your hand calculations across all four checks:

| Quantity | Abaqus Variable | Location | Hand Calculation | Expected Abaqus Value |
| :--- | :--- | :--- | :--- | :--- |
| Inclusion interface temp ($x=1^-$) | `NT11` (Nodes 2, 3) | `.dat` (`*NODE PRINT`) / `.odb` | $375.00\text{ K}$ | `375.00` |
| Matrix interface temp ($x=1^+$) | `NT11` (Nodes 5, 8) | `.dat` (`*NODE PRINT`) / `.odb` | $350.00\text{ K}$ | `350.00` |
| Kapitza temperature jump | `TEMP(1) - TEMP(2)` | `.dat` (`KAPITZA GAPCON:`) | $25.00\text{ K}$ | `25.000` |
| Element 1 & 2 heat flux | `HFL1`, `HFL2` | `.dat` (`*EL PRINT`) / `.odb` | $(+100.00, 0.00)\text{ mW/mm}^2$ | `100.00, 0.0000` |
| Left boundary reaction flux | `RFL11` (Nodes 1, 4) | `.dat` (`*NODE PRINT`) | $+50.00\text{ mW}$ each ($+100\text{ mW}$ total) | `50.000` |
| Right boundary reaction flux | `RFL11` (Nodes 6, 7) | `.dat` (`*NODE PRINT`) | $-50.00\text{ mW}$ each ($-100\text{ mW}$ total) | `-50.000` |
| Homogenized conductivity | $k_{\text{eff}}$ | Post-processed | $2.000\text{ mW/(mm}\cdot\text{K)}$ | `2.0000` |

### Automated Python Check
Place your `.dat` file in `data/assets/` (for example `data/assets/Kapitza-2Elem.dat`) and run [verify_kapitza.py](file:///Users/halecard/Desktop/PRI/data/verify_kapitza.py):

```bash
cd data
uv run python verify_kapitza.py --dat assets/Kapitza-2Elem.dat
```

*(Note: `verify_kapitza.py` expects the flat node numbering `1..8` from [kapitza_2elem.inp](file:///Users/halecard/Desktop/PRI/multimodel%20abaqus%20simulation/kapitza_2elem.inp). If you prefer working in Abaqus/CAE, you can either import `kapitza_2elem.inp` directly via **File $\rightarrow$ Import $\rightarrow$ Model** to keep flat IDs `1..8`, or build the two parts from scratch in CAE and check `NT11`, `RFL11`, `HFL`, and the `KAPITZA GAPCON:` lines directly in `.dat`/`.odb`. Running `uv run python verify_kapitza.py` without `--dat` also computes and plots the exact hand-calculation reference solution.)*
