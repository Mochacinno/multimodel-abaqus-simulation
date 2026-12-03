# Hand-Calculation Case Study 2B: 1-Element `DC2D4` Gold Two-Temperature Model (`UMATHT`)

This benchmark is the **Phase 2B** verification gate outlined in [project_motivation.md](file:///Users/halecard/Desktop/PRI/multimodel%20abaqus%20simulation/project_motivation.md) and complements Phase 1 ([2_element_cpe4_viscoplasticity_hand_calculation_case_study.md](file:///Users/halecard/Desktop/PRI/multimodel%20abaqus%20simulation/2_element_cpe4_viscoplasticity_hand_calculation_case_study.md)) and Phase 2A ([2_element_dc2d4_kapitza_thermal_case_study.md](file:///Users/halecard/Desktop/PRI/multimodel%20abaqus%20simulation/2_element_dc2d4_kapitza_thermal_case_study.md)).

Phase 2B isolates and proves the ultrafast **Two-Temperature Model (TTM)** inside the metallic gold phase ($\Omega_p$):

$$
C_e(T_e)\frac{\partial T_e}{\partial t} = \nabla \cdot \big(k_e(T_e, T_l)\nabla T_e\big) - G_{e\text{-}p}(T_e - T_l) + S(\mathbf{x}, t)
$$

$$
C_l \frac{\partial T_l}{\partial t} = \nabla \cdot \big(k_l \nabla T_l\big) + G_{e\text{-}p}(T_e - T_l)
$$

where $C_e(T_e) = \gamma T_e$ is the temperature-dependent volumetric electron heat capacity, $C_l = \rho c_l$ is the lattice volumetric heat capacity, and $G_{e\text{-}p}$ is the electron–phonon coupling factor.

---

## 1. Problem Setup, Geometry & Consistent Units

### Geometry & Boundary Conditions
Consider a single $1\text{ mm} \times 1\text{ mm}$ square `DC2D4` element (Nodes $1\text{--}4$, thickness $t = 1\text{ mm}$) with **all four boundaries thermally insulated** (adiabatic, $q_n = 0$):

```text
  Node 4 (0,1)          Node 3 (1,1)
       o---------------------o
       |                     |
       |     Element 1       |    Adiabatic on all 4 edges (q_n = 0)
       |     (Gold TTM)      |    NT11 = T_l(t),  STATEV(1) = T_e(t)
       |   UMATHT + DEPVAR   |
       o---------------------o
  Node 1 (0,0)          Node 2 (1,0)
```

Because all boundaries are insulated and the initial state is spatially uniform, $\nabla T_l = \mathbf{0}$ everywhere at all times, turning the 2D continuum element into an exact 0D electron–phonon energy-exchange benchmark (mirroring a single-Gauss-point constitutive test).

### Consistent Picosecond Unit System (`mm-tonne-ps-mJ-K`)
Using **picoseconds ($\text{ps} = 10^{-12}\text{ s}$)** as the time unit avoids Abaqus time-increment underflow warnings on femtosecond–picosecond steps while preserving `mm` and `mJ` compatibility:

* Length: $\text{mm}$, Time: $\text{ps}$, Temperature: $\text{K}$
* Energy: $\text{mJ}$ ($10^{-3}\text{ J}$), Mass: $\text{tonne}$
* Volumetric heat capacity: $\text{mJ/(mm}^3\cdot\text{K)} = 10^6\text{ J/(m}^3\cdot\text{K)}$
* Volumetric $e$-ph coupling: $\text{mJ/(ps}\cdot\text{mm}^3\cdot\text{K)} = 10^{18}\text{ W/(m}^3\cdot\text{K)}$

### Gold Physical Parameters & Initial State
Using standard physical parameters for gold (Au):

* Electron Sommerfeld coefficient: $\gamma = 7.0 \times 10^{-5}\text{ mJ/(mm}^3\cdot\text{K}^2)$ *(i.e., $70\text{ J/(m}^3\cdot\text{K}^2)$)*
* Lattice volumetric heat capacity: $C_l = 2.50\text{ mJ/(mm}^3\cdot\text{K)}$ *(i.e., $2.50 \times 10^6\text{ J/(m}^3\cdot\text{K)}$)*
* Electron–phonon coupling factor: $G_{e\text{-}p} = 0.025\text{ mJ/(ps}\cdot\text{mm}^3\cdot\text{K)}$ *(i.e., $2.50 \times 10^{16}\text{ W/(m}^3\cdot\text{K)}$)*
* Lattice thermal conductivity: $k_l = 3.0 \times 10^{-12}\text{ mJ/(ps}\cdot\text{mm}\cdot\text{K)}$ *(i.e., $3.0\text{ W/(m}\cdot\text{K)}$)*
* Mass density: $\rho = 1.93 \times 10^{-8}\text{ tonne/mm}^3$ *(i.e., $19,300\text{ kg/m}^3$)*
* **Post-femtosecond-pulse initial condition ($t = 0\text{ ps}$, $S(t) = 0$):**
  $$T_e(0) = T_{e,0} = 3000.0\text{ K}, \qquad T_l(0) = T_{l,0} = 300.0\text{ K}$$
* **Time stepping:** Fixed $\Delta t = 1.0\text{ ps}$ over $t \in [0, 20.0]\text{ ps}$ ($20$ increments).

*(Note: [umatht.for](file:///Users/halecard/Desktop/PRI/multimodel%20abaqus%20simulation/umatht.for) also includes optional Gaussian laser-pulse parameters `S0`, `T0_PULSE`, `TAU_P` in `PROPS(7:9)`; setting `S0 = 0.0` isolates pure post-pulse relaxation for exact closed-form hand verification.)*

---

## 2. Abaqus Architecture Note: Why `UMATHT` Alone (Not `UMATHT` + `HETVAL`)

In Abaqus/Standard, **`UMATHT` and `HETVAL` are mutually exclusive on the same material** (`HETVAL` requires built-in `*Conductivity` / `*Specific Heat` and has no `PROPS` argument, whereas `*User Material, type=thermal` delegates all thermal constitutive equations to `UMATHT`). Therefore, the clean Phase 2B–3 architecture puts the entire coupled TTM update inside **`UMATHT`**:

1. **Primary nodal DOF (`NT11`):** Tracks the **lattice temperature $T_l$**, so `NT11` couples directly across the particle–matrix boundary via **`GAPCON`** (Phase 2A) and drives lattice thermal strain $\boldsymbol{\varepsilon}^{\text{th}}$ in **`UMAT`** (Phase 3).
2. **Integration-point state (`STATEV(1)`):** Tracks the **electron temperature $T_e$**, solved implicitly at every material point inside `UMATHT`.
3. **Lumped heat capacity:** First-order `DC2D4` elements in Abaqus automatically use a lumped (diagonal) capacitance matrix, preventing non-physical spatial oscillations at picosecond time steps.

---

## 3. Exact Analytical Benchmark (Closed-Form ODE)

With $S = 0$ and adiabatic boundaries ($\nabla T_l = \mathbf{0}$), summing the electron and lattice energy equations gives exact total energy conservation:

$$
\frac{d}{dt}\left(\frac{1}{2}\gamma T_e^2 + C_l T_l\right) = 0 \implies E_{\text{tot}} = \frac{1}{2}\gamma T_{e,0}^2 + C_l T_{l,0}
$$

Evaluating $E_{\text{tot}}$:

$$
E_{\text{tot}} = \frac{1}{2}(7.0\times 10^{-5})(3000)^2 + 2.50(300) = 315.0 + 750.0 = \mathbf{1065.0\text{ mJ/mm}^3}
$$

### Exact Equilibrium Temperature ($T_{\text{eq}}$ as $t \to \infty$)
At thermal equilibrium ($T_e = T_l = T_{\text{eq}}$):

$$
\frac{1}{2}\gamma T_{\text{eq}}^2 + C_l T_{\text{eq}} - E_{\text{tot}} = 0 \implies T_{\text{eq}} = \frac{-C_l + \sqrt{C_l^2 + 2\gamma E_{\text{tot}}}}{\gamma} = \mathbf{423.4892\text{ K}}
$$

*(The lattice warms by $\Delta T_l = +123.4892\text{ K}$ solely from hot-electron relaxation.)*

### Exact Closed-Form Time Evolution $t(T_e)$
Substituting $T_l(t) = \frac{E_{\text{tot}} - \frac{1}{2}\gamma T_e^2(t)}{C_l}$ into the electron ODE yields a separable rational integral:

$$
\frac{dT_e}{dt} = -\frac{G_{e\text{-}p}}{2 C_l T_e}(T_e - r_1)(T_e - r_2), \qquad r_1 = T_{\text{eq}} = 423.4892\text{ K}, \quad r_2 = -\left(T_{\text{eq}} + \frac{2 C_l}{\gamma}\right) = -71852.0606\text{ K}
$$

Integrating analytically from $T_{e,0}$ to $T_e(t)$:

$$
t(T_e) = -\frac{2 C_l}{G_{e\text{-}p}} \left[ \frac{r_1}{r_1 - r_2}\ln\!\left(\frac{T_e - r_1}{T_{e,0} - r_1}\right) + \frac{r_2}{r_2 - r_1}\ln\!\left(\frac{T_e - r_2}{T_{e,0} - r_2}\right) \right]
$$

Exact analytical reference points:
* $t = 0.5\text{ ps}$: $T_e = 2840.1876\text{ K}, \; T_l = 313.0667\text{ K}$
* $t = 1.0\text{ ps}$: $T_e = 2682.2725\text{ K}, \; T_l = 325.2758\text{ K}$
* $t = 5.0\text{ ps}$: $T_e = 1512.5489\text{ K}, \; T_l = 393.9707\text{ K}$
* $t = 10.0\text{ ps}$: $T_e = 562.8496\text{ K}, \; T_l = 421.5648\text{ K}$
* $t = 20.0\text{ ps}$: $T_e = 423.5272\text{ K}, \; T_l = 423.4887\text{ K}$

---

## 4. Energy-Conserving Implicit `UMATHT` Formulation

At time step $[t_n, t_{n+1}]$ with $\Delta t = t_{n+1} - t_n$, Abaqus passes $T_l^{(n)}$ (`TEMP`), trial increment $\Delta T_l$ (`DTEMP`), and start-of-step internal energy $U^{(n)}$ (`U`), and expects updated $U^{(n+1)}$ and Jacobian $\text{DUDT} = \frac{\partial U^{(n+1)}}{\partial T_l^{(n+1)}}$.

### Step 4.1: Exact-Energy Electron Update (Quadratic Closed Form)
Rather than evaluating $C_e$ only at $T_e^{(n+1)}$ (which introduces an $O(\Delta t)$ artificial energy dissipation $\frac{1}{2}\gamma(\Delta T_e)^2$ totaling $\sim 8.6\text{ K}$ drift at $\Delta t = 1.0\text{ ps}$), integrate the electron internal energy $u_e(T_e) = \frac{1}{2}\gamma T_e^2$ **exactly**:

$$
\frac{\gamma}{2\Delta t}\Big(\big(T_e^{(n+1)}\big)^2 - \big(T_e^{(n)}\big)^2\Big) = -G_{e\text{-}p}\big(T_e^{(n+1)} - T_l^{(n+1)}\big) + S(t_{n+1})
$$

Rearranging into $A\big(T_e^{(n+1)}\big)^2 + B\,T_e^{(n+1)} - C = 0$:

$$
A = \frac{\gamma}{2\Delta t}, \qquad B = G_{e\text{-}p}, \qquad C = \frac{\gamma}{2\Delta t}\big(T_e^{(n)}\big)^2 + G_{e\text{-}p}\,T_l^{(n+1)} + S(t_{n+1})
$$

The exact positive root and its analytical sensitivity to $T_l^{(n+1)}$ are:

$$
T_e^{(n+1)} = \frac{-B + \sqrt{B^2 + 4 A C}}{2 A}, \qquad \frac{\partial T_e^{(n+1)}}{\partial T_l^{(n+1)}} = \frac{G_{e\text{-}p}}{\sqrt{B^2 + 4 A C}}
$$

### Step 4.2: Lattice Internal Energy Increment (`DU`) & Tangent (`DUDT`)
In Abaqus transient heat transfer, the volumetric storage residual is $\rho \frac{U^{(n+1)} - U^{(n)}}{\Delta t}$. Matching $\rho \frac{\Delta U}{\Delta t} = C_l \frac{\Delta T_l}{\Delta t} - G_{e\text{-}p}(T_e^{(n+1)} - T_l^{(n+1)})$ gives:

$$
\Delta U = \frac{C_l\,\Delta T_l - \Delta t\,G_{e\text{-}p}\big(T_e^{(n+1)} - T_l^{(n+1)}\big)}{\rho}, \qquad U^{(n+1)} = U^{(n)} + \Delta U
$$

Differentiating with respect to $T_l^{(n+1)}$ gives the **exact consistent thermal tangent (`DUDT`)**:

$$
\text{DUDT} = \frac{\partial \Delta U}{\partial T_l^{(n+1)}} = \frac{1}{\rho}\left[C_l + \Delta t\,G_{e\text{-}p}\left(1 - \frac{\partial T_e^{(n+1)}}{\partial T_l^{(n+1)}}\right)\right]
$$

*(Because $u_e + u_l$ is conserved identically across each step, total energy $E_{\text{tot}} = 1065.0\text{ mJ/mm}^3$ is preserved to machine precision for **any** $\Delta t$.)*

---

## 5. Hand Calculation: Increment 1 ($\Delta t = 1.0\text{ ps}$)

Let $\Delta t = 1.0\text{ ps}$, $T_e^{(0)} = 3000.0\text{ K}$, $T_l^{(0)} = 300.0\text{ K}$, and $S = 0$. The fixed quadratic coefficients are:

$$
A = \frac{7.0 \times 10^{-5}}{2(1.0)} = 3.5 \times 10^{-5}\text{ mJ/(ps}\cdot\text{mm}^3\cdot\text{K}^2), \qquad B = 0.025\text{ mJ/(ps}\cdot\text{mm}^3\cdot\text{K)}
$$

For an adiabatic single element ($\nabla T_l = \mathbf{0}$), the volumetric residual and Jacobian solved by Abaqus at each Newton iteration are:

$$
R(T_l) = \rho\frac{\Delta U}{\Delta t} = \frac{C_l(T_l - T_l^{(0)})}{\Delta t} - G_{e\text{-}p}(T_e - T_l) = 0, \qquad K(T_l) = \rho\frac{\text{DUDT}}{\Delta t} = \frac{C_l}{\Delta t} + G_{e\text{-}p}\left(1 - \frac{\partial T_e}{\partial T_l}\right)
$$

### Newton Iteration 1 (Predictor at $T_l^{(0)} = 300.0\text{ K}$, $\Delta T_l = 0$)

1. **Compute $C$ and discriminant $\sqrt{B^2 + 4 A C}$:**
   $$C = 3.5\times 10^{-5}(3000)^2 + 0.025(300.0) = 315.0 + 7.5 = 322.5$$
   $$\sqrt{B^2 + 4 A C} = \sqrt{(0.025)^2 + 4(3.5\times 10^{-5})(322.5)} = \sqrt{0.045775} = 0.2139509$$
2. **Electron temperature and sensitivity:**
   $$T_e = \frac{-0.025 + 0.2139509}{7.0 \times 10^{-5}} = \mathbf{2699.2990\text{ K}}$$
   $$\frac{\partial T_e}{\partial T_l} = \frac{0.025}{0.2139509} = 0.1168492$$
3. **Volumetric residual $R$ and tangent $K$:**
   $$R = 2.50(0) - 0.025(2699.2990 - 300.0) = \mathbf{-59.98247\text{ mJ/(ps}\cdot\text{mm}^3)}$$
   $$K = 2.50 + 0.025(1 - 0.1168492) = \mathbf{2.522079\text{ mJ/(ps}\cdot\text{mm}^3\cdot\text{K)}}$$
4. **Newton update:**
   $$\delta T_l^{(1)} = -\frac{R}{K} = \frac{59.98247}{2.522079} = +23.78295\text{ K} \implies \mathbf{T_l^{(1)} = 323.78295\text{ K}}$$

### Newton Iteration 2 (At $T_l^{(1)} = 323.78295\text{ K}$, $\Delta T_l = 23.78295\text{ K}$)

1. **Re-evaluate $C$ and $\sqrt{B^2 + 4 A C}$:**
   $$C = 315.0 + 0.025(323.78295) = 323.09457, \qquad \sqrt{B^2 + 4 A C} = 0.2141454$$
2. **Updated electron temperature and sensitivity:**
   $$T_e = \frac{-0.025 + 0.2141454}{7.0 \times 10^{-5}} = \mathbf{2702.0767\text{ K}}, \qquad \frac{\partial T_e}{\partial T_l} = 0.1167431$$
3. **Residual check & correction:**
   $$R = 2.50(23.78295) - 0.025(2702.0767 - 323.78295) = \mathbf{+3.156 \times 10^{-5}\text{ mJ/(ps}\cdot\text{mm}^3)}$$
   $$\delta T_l^{(2)} = -\frac{3.156 \times 10^{-5}}{2.522081} = -1.251 \times 10^{-5}\text{ K} \implies \mathbf{T_l^{(2)} = 323.78294\text{ K}}$$

In 2 iterations the residual drops by $6$ orders of magnitude (and hits $6.4 \times 10^{-14}$ on Iteration 3).

### Multi-Step Discrete Reference Trajectory ($\Delta t = 1.0\text{ ps}$)

| Increment | Time $t$ (ps) | $T_e$ (`SDV1`, K) | $T_l$ (`NT11`, K) | Exact ODE $T_e$ (K) | Exact ODE $T_l$ (K) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 1 | 1.0 | 2702.0767 | 323.7829 | 2682.2725 | 325.2758 |
| 2 | 2.0 | 2413.2037 | 344.4703 | 2372.7832 | 347.1786 |
| 5 | 5.0 | 1617.1107 | 389.3893 | 1512.5489 | 393.9707 |
| 10 | 10.0 | 691.8259 | 419.2993 | 562.8496 | 421.5648 |
| 15 | 15.0 | 442.6003 | 423.2575 | 426.1829 | 423.4572 |
| 20 | 20.0 | 424.3924 | 423.4785 | 423.5272 | 423.4887 |

*(Refining to $\Delta t = 0.1\text{ ps}$ reduces the maximum Backward-Euler vs. exact ODE error over $[0, 20]\text{ ps}$ to $0.49\text{ K}$ in $T_l$ and $16.49\text{ K}$ in $T_e$, while preserving exact $T_{\text{eq}} = 423.4892\text{ K}$ at all $\Delta t$.)*

---

## 6. Abaqus/CAE Step-by-Step Build Guide (`UMATHT`)

Below is the exact click-by-click procedure to build Case Study 2B from scratch in **Abaqus/CAE** (matching [ttm_1elem.inp](file:///Users/halecard/Desktop/PRI/multimodel%20abaqus%20simulation/ttm_1elem.inp)) and link it to [umatht.for](file:///Users/halecard/Desktop/PRI/multimodel%20abaqus%20simulation/umatht.for).

### What You Need & `PROPS(1:9)` Reference Table

* **Element type:** `DC2D4` (4-node linear 2D heat transfer element; DOF `11`).
* **Material:** `*Density` (**required** for transient `UMATHT`), `*Depvar` (`2` SDVs), and `*User Material, type=thermal, constants=9` (under **General $\rightarrow$ User Material** in CAE).
* **Step:** `*Heat Transfer` with **Transient** response and **Fixed** incrementation (`Increment size = 1.0`, no `DELTMX`).
* **Initial & Boundary Conditions:** `Initial Temperature = 300.0 K` everywhere; **no** boundary conditions (natural adiabatic edges).

| Constant | Fortran Variable | Symbol | Value (`mm-tonne-ps-mJ-K`) | Meaning |
| :---: | :--- | :---: | :---: | :--- |
| `1` | `GAMMA` | $\gamma$ | `7.0E-5` | Electron heat capacity coeff. ($\text{mJ/(mm}^3\cdot\text{K}^2)$) |
| `2` | `CL` | $C_l$ | `2.50` | Lattice volumetric heat capacity ($\text{mJ/(mm}^3\cdot\text{K)}$) |
| `3` | `GEP` | $G_{e\text{-}p}$ | `0.025` | Electron–phonon coupling factor ($\text{mJ/(ps}\cdot\text{mm}^3\cdot\text{K)}$) |
| `4` | `COND_L` | $k_l$ | `3.0E-12` | Lattice thermal conductivity ($\text{mJ/(ps}\cdot\text{mm}\cdot\text{K)}$) |
| `5` | `RHO` | $\rho$ | `1.93E-8` | Gold mass density ($\text{tonne/mm}^3$) |
| `6` | `TE0` | $T_e(0)$ | `3000.0` | Initial electron temperature ($\text{K}$) |
| `7` | `S0` | $S_0$ | `0.0` | Optional Gaussian laser peak (`0.0` for Case Study 2B) |
| `8` | `T0_P` | $t_0$ | `0.5` | Optional laser pulse center time ($\text{ps}$) |
| `9` | `TAU_P` | $\tau_p$ | `0.1` | Optional laser pulse FWHM duration ($\text{ps}$) |

### Click-by-Click Abaqus/CAE Setup

1. **Part Module — Create the 2D Square**
   * **Part $\rightarrow$ Create:** Name = `Part-Gold`, Modeling Space = **2D Planar**, Type = **Deformable**, Base Feature = **Shell**, Approximate size = `5.0`.
   * Sketch a rectangle from `(0, 0)` to `(1, 1)` and click **Done**.

2. **Property Module — Material (`MAT_GOLD_TTM`) & Section**
   * **Material $\rightarrow$ Create:** Name = `MAT_GOLD_TTM`.
   * **General $\rightarrow$ Density:** Enter Mass Density = `1.93e-8`.
   * **General $\rightarrow$ Depvar:** Set **Number of solution-dependent state variables** = `2` *(stores `SDV1 = T_e`, `SDV2 = S`)*.
   * **General $\rightarrow$ User Material:**
     * Change **User material type** from *Mechanical* to **Thermal** *(do **not** look under the Thermal tab — in Abaqus/CAE, `User Material` lives under **General**!)*.
     * Keep **Use unsymmetric material stiffness matrix** unchecked (`DUDT` and `DFDG` are symmetric).
     * Enter the 9 rows in the table in exact order:
       `7.0e-5`, `2.50`, `0.025`, `3.0e-12`, `1.93e-8`, `3000.0`, `0.0`, `0.5`, `0.1`.
     * *(Do **not** add built-in Thermal Conductivity or Specific Heat — `UMATHT` replaces both.)*
   * **Section $\rightarrow$ Create:** Name = `SEC_GOLD`, Category = **Solid**, Type = **Homogeneous**. Select `MAT_GOLD_TTM`, check **Plane stress/strain thickness** = `1.0`, and assign (`Assign $\rightarrow$ Section`) to `Part-Gold`.

3. **Assembly Module — Instance & Sets**
   * **Instance $\rightarrow$ Create:** Instance `Part-Gold` (Dependent or Independent).
   * **Tools $\rightarrow$ Set $\rightarrow$ Create:**
     * `ALL_ELEMS` (Geometry: select the square face).
     * `ALL_NODES` (Geometry: select the face / all 4 vertices + edges so all nodes are included).

4. **Step Module — Fixed-Increment Transient Heat Transfer**
   * **Step $\rightarrow$ Create:** Name = `TTMStep`, Procedure type = **General $\rightarrow$ Heat transfer**.
   * **Basic tab:** Response = **Transient**, Time period = `20.0`.
   * **Incrementation tab:**
     * Type = **Fixed** *(this omits `DELTMX` so Abaqus runs exact `1.0 ps` increments matching the hand calculation instead of cutting back automatically)*.
     * **Max. number of increments:** `100`.
     * **Increment size:** `1.0`.
   * *(If you later want smooth automatic stepping, switch Type to **Automatic** and set **Max. allowable nodal temperature change per increment (`DELTMX`)** = `25.0`.)*

5. **Load Module — Initial Temperature Only (Adiabatic)**
   * **Predefined Field $\rightarrow$ Create** (Step = **Initial**):
     * Name = `InitTemp`, Category = **Other**, Type = **Temperature**.
     * Select the entire face / all nodes (`ALL_NODES`), Magnitude = `300.0`.
   * **Boundary Conditions:** Create **none**! Leaving all 4 edges free enforces adiabatic ($q_n = 0$) boundaries automatically.

6. **Mesh Module — `DC2D4` Element**
   * **Seed $\rightarrow$ Part (or Instance):** Approximate global size = `1.0`.
   * **Mesh $\rightarrow$ Element Type:** Select the square, set **Family = Heat Transfer**, **Geometric Order = Linear**, verify **Quad** displays **`DC2D4`** (*4-node linear heat transfer quadrilateral*).
   * **Mesh $\rightarrow$ Part (or Instance):** Mesh (verify **1 element, 4 nodes**).

7. **Output Requests & Keyword Editor (`.dat` Tables)**
   * **Field Output Manager $\rightarrow$ Edit `F-Output-1`:** Ensure **`NT`** (Nodal temperature), **`TEMP`** (Element temp), **`HFL`** (Heat flux), and **`SDV`** (State variables `SDV1 = T_e`) are checked.
   * To write ASCII tables into `.dat`, open **Model $\rightarrow$ Edit Keywords $\rightarrow$ Model-1**, scroll down inside `*Step, name=TTMStep`, and insert right before `*End Step`:
     ```abq
     *NODE PRINT, NSET=ALL_NODES, FREQUENCY=1
     NT11,
     *EL PRINT, ELSET=ALL_ELEMS, FREQUENCY=1
     TEMP, SDV
     ```
     *(Tip: If Abaqus/CAE prefixed your assembly sets with `PART-GOLD-1.` or `Set-...`, use the exact set names visible in the keyword editor, or leave out `*NODE PRINT`/`*EL PRINT` because [umatht.for](file:///Users/halecard/Desktop/PRI/multimodel%20abaqus%20simulation/umatht.for) already prints `TTM UMATHT:` diagnostics directly to `.dat`!)*

8. **Job Module — Link `umatht.for` & Submit**
   * **Job $\rightarrow$ Create:** Name = `TTM-1Elem`.
   * Under the **General** tab, click **Select...** next to **User subroutine file** and choose [umatht.for](file:///Users/halecard/Desktop/PRI/multimodel%20abaqus%20simulation/umatht.for).
   * Click **OK**, then **Submit** (or run from CLI with the flat deck):
     ```bash
     abaqus job=TTM-1Elem input=ttm_1elem.inp user=umatht.for interactive
     ```

---

## 7. Verification Against Hand Calculations & Next Integration Step

After running Abaqus, copy the `.dat` file to `data/assets/TTM-1Elem.dat` and run [verify_ttm.py](file:///Users/halecard/Desktop/PRI/data/verify_ttm.py):

```bash
cd data
uv run python verify_ttm.py --dat assets/TTM-1Elem.dat
```

This checks:
1. **Increment 1 Newton iterations** printed by `umatht.for` (`TTM UMATHT:`) against your hand calculation ($T_l^{(1)} = 323.78295\text{ K}$, $T_e = 2702.0767\text{ K}$, residual dropping from $-59.9825 \to 3.16\times 10^{-5} \to 0$).
2. **All 20 increments** (`NT11` = $T_l$, `SDV1` = $T_e$) against the exact Backward-Euler reference and total energy conservation ($E_{\text{tot}} = 1065.0\text{ mJ/mm}^3$).

### Preview: Combining 2A + 2B (2-Element TTM + Kapitza Cooling)
Once both **2A** (`gapcon.for`) and **2B** (`umatht.for`) pass individually, combining them into a 2-element nanoscale strip (`nm-ps-aJ-K` units, e.g., $20\text{ nm}$ Gold TTM + $G_K = 100\text{ MW/(m}^2\cdot\text{K)}$ + $20\text{ nm}$ Polymer matrix) captures the complete two-stage relaxation physics:
* **0–20 ps:** Ultrafast electron–phonon equilibration inside gold ($T_e: 3000 \to 415.7\text{ K}$, $T_l: 300 \to 415.3\text{ K}$), while the polymer stays cool ($\sim 306\text{ K}$).
* **20–500 ps:** Slower Kapitza-limited thermal cooling across $\Gamma_{\text{int}}$ into the polymer matrix ($T_l \to 376\text{ K}$, $T_m \to 364\text{ K}$).
