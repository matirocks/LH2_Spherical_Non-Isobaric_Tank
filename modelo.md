# One-Dimensional Non-Isobaric Model of a Closed Spherical Liquid-Hydrogen Tank

Documentation of `LH2_1D_pressurization.jl`: a 1D liquid + 1D vapor model written as a differential–algebraic system (DAE), with Peng–Robinson thermodynamics.

> **Conventions.** SI units, mass basis, and $z$ measured from the **bottom pole** of the tank. Numbers in parentheses, such as (21), refer to equations in Section 3. Code identifiers appear in `monospace`. Bracketed numbers, such as [1], refer to the references at the end.

## Contents

1. Physical model description
2. Physical schematic (and declaration of AI use)
3. Mathematical model
4. Function-by-function reference of `LH2_1D_pressurization.jl`
5. Limitations and known issues
6. References

---

## 1. Physical model description

### 1.1 System

The system is a **closed** spherical tank (no inflow, outflow or venting) with changeable characteristics. It holds saturated liquid hydrogen at the bottom and hydrogen vapor above it.

| Item | Value in the default run (changeable for other tanks, just a default as test)
|---|---|
| Initial pressure $P_0$ | 8.82 bar |
| Initial temperature $T_{sat}(P_0)$ | ≈ 30.5 K (Antoine, eq. 17) |
| Initial liquid fraction $LF_0$ | 0.95, i.e. $z_i \approx 2.36$ m and $L_{dry} \approx 0.37$ m |
| Ambient temperature $T_{air}$ | 293.15 K |
| Overall wall coefficient $U$ | 0.00373 W/(m²·K), i.e. ≈ 23 W through the whole shell at $t = 0$ (≈ 1 W/m²) |

Heat leaks in from the ambient air through the insulated wall. The model predicts how **pressure**, the **temperature profile of each phase**, the **interface position** and the **evaporation (boil-off) rate** evolve in time when the tank is not vented. As it is spherical, it can be assumed as 1D, considering no angular changes (radiation is equal on all angles theta). The only changes in temperature comes from different radius, simplifying the non-stationary Navier-Stokes equation. 

### 1.2 Phenomena considered

| # | Phenomenon | How it is represented | Eq. |
|---|---|---|---|
| 1 | Heat leak through the wall, into the liquid and into the vapor | Volumetric source proportional to $T_{air} - T$ | (25), (27) |
| 2 | Transient heat conduction along the vertical coordinate in each phase, with variable cross-section $A(z)$ | 1D conduction PDE in each phase | (24)–(27) |
| 3 | Evaporation / condensation at the interface, with latent heat | Interface energy balance gives $\dot B_L = dB_L/dt$ | (28)–(30) |
| 4 | Thermal expansion of the liquid and motion of the interface | Liquid density from temperature profile; moving-grid transport term | (21), (6), (8) |
| 5 | Pressure build-up in a rigid closed volume | $P$ is an **algebraic** unknown fixed by the mass, volume, EOS and saturation constraints | (18)–(22) |
| 6 | Thermodynamic equilibrium at the interface | $T_i = T_{sat}(P)$ | (17), (32) |
| 7 | Boiling of superheated liquid and condensation on subcooled vapor | First-order relaxation sources with rates $\alpha_{neq}$ and $\alpha_{cond}$ | (25), (27), (30) |
| 8 | Real-fluid behavior of H₂ | Peng–Robinson EOS [1] with a constant Péneloux volume translation [2] | (9)–(16) |

### 1.3 Assumptions and their justification

| # | Assumption | Justification and consequence |
|---|---|---|
| A1 | Temperature varies only with height $z$ (1D) in each phase | Reduces the problem to one spatial coordinate so a full pressurization transient runs in seconds. It neglects natural convection and wall boundary layers, so mixing in the real liquid is underestimated; the effect on $dP/dt$ must be assessed against data. |
| A2 | Pressure is uniform; no momentum equation is solved | Velocities in a well-insulated, closed tank are small, so pressure differences are negligible compared with $P$ (several bar). Hydrostatic head ($\rho_L g z_i \approx 0.1$ bar at most) is neglected. |
| A3 | Rigid, closed tank: $V_L + V_V = V_{tank}$ and total mass is constant | Defines the problem; no venting or filling. |
| A4 | The interface is in thermodynamic equilibrium: $T_i = T_{sat}(P)$ | No kinetic resistance at the interface. Standard for tank models at these low heat fluxes. |
| A5 | Densities come from Peng–Robinson with a constant volume translation; $c_{p,L}$, $k_L$, $k_V$ and $c_{p,V}$ are constants | Keeps the PDEs linear in $T$ with constant diffusivity numerators. The constants are in the code and should be checked against reference data [3]. |
| A6 | Wall thermal inertia is neglected and $U$ is constant | The wall is thin compared with the insulation resistance; a quasi-steady overall coefficient is used. |
| A7 | A fraction $\eta$ of the heat entering the vapor-wetted wall is delivered directly to the interface; $1-\eta$ heats the vapor | Empirical split inherited from the reference model structure (see [8]); it lumps wall conduction and radiation toward the liquid. |
| A8 | Superheated liquid and subcooled vapor relax to $T_i$ with first-order rates | A superheated liquid cannot persist in equilibrium; the sources enforce this without resolving bubble dynamics. Rates are tuning parameters (1 s⁻¹ and 100 s⁻¹). |
| A9 | Ideal-gas heat capacity $c_p^0 = \tfrac52 R_s$ (rotation frozen) | Used only inside the real-gas $c_p$ at $P_0$; assumed valid for $T \lesssim 60$ K [9].|
| A10 | Pure H₂; ortho–para conversion is ignored | A single EOS parameter set is used; conversion heat is not modeled. |

### 1.4 How pressure emerges

No pressure ODE is written. When heat enters, the following happen at the same time:

1. The liquid warms and expands (its mean density drops, eq. 21). Since the volume is fixed, the interface rises and the vapor space shrinks.
2. Mass moves from liquid to vapor by evaporation (eqs. 20, 28), so the vapor density rises.
3. The vapor EOS constraint (22) ties $P$ to the vapor density and temperature, so $P$ must rise.
4. The saturation condition $T_i = T_{sat}(P)$ then raises the interface temperature, which changes the conduction fluxes $Q_{IL}$ and $Q_{VI}$ in the interface balance.

The DAE solver resolves all these constraints simultaneously at every time step.


## 2. Physical schematic

![Physical schematic of the tank](physical_schematic.svg)

*Figure 1. Cross-section of the spherical tank. Colored arrows are the heat and mass flows used in the equations; dots are the grid nodes along $z$ (uniform in $\xi_L$ and $\xi_V$). The drawing is not to scale (the simulation uses $LF_0 = 0.95$).* (AI)

### 2.1 Flows shown in the schematic (AI)

| Type | Flow | Symbol | Equation |
|---|---|---|---|
| **Mass** | Evaporation (negative = condensation) across the interface | $\dot B_L = dB_L/dt$ | (20), (28) |
| **Mass** | Inflow / outflow through the tank boundary | none (closed tank) | (18) |
| **Energy** | Wall heat leak into liquid and vapor | $U_L\pi d_o(T_{air}-T_L)$, $U_V\pi d_o(T_{air}-T_V)$ per unit height | (24), (26) |
| **Energy** | Conduction vapor → interface | $Q_{VI}$ | (29) |
| **Energy** | Conduction interface → liquid | $Q_{IL}$ | (29) |
| **Energy** | Vapor-wall heat routed to the interface | $\eta Q_{V,in}$ | (29) |
| **Energy** | Relaxation of superheated liquid / subcooled vapor | $S_{be}$, $S_{bc}$ | (30) |
| **Energy** | Latent heat of vaporization | $\Delta h_{vap}$ | (15) |
| **Momentum** | No bulk velocity and no pressure gradient; the interface moves with $\dot z_i = \dot V_L/A_i$ | none solved | (6) |

### 2.2 Nomenclature (shared by schematic and equations)

| Symbol | Code name | Meaning | Unit |
|---|---|---|---|
| $z$ | `z` | Height above the bottom pole | m |
| $H$ | `zmax(tank)` | Tank height ($=d_i$ for the sphere) | m |
| $z_i$ | `z_i` | Liquid height (interface position) | m |
| $L_{dry}$ | `L_dry` | Vapor-space height, $H - z_i$ | m |
| $A(z)$ | `area(tank,z)` | Cross-section area at height $z$ | m² |
| $\xi_L,\ \xi_V$ | `ξL`, `ξV` | Normalized coordinates in liquid and vapor | – |
| $V_L,\ V_V$ | `V_L`, `V_V` | Liquid and vapor volumes | m³ |
| $\rho_L,\ \rho_V$ | `ρL`, `ρV` | Mean liquid and vapor densities (state variables) | kg/m³ |
| $B_L,\ \dot B_L$ | `B_L`, `dB_L` | Cumulative evaporated mass and evaporation rate | kg, kg/s |
| $P$ | `P` | Pressure (algebraic variable) | Pa |
| $T_L(z),\ T_V(z)$ | `T_L`, `T_V` | Temperature profiles | K |
| $T_i$ | `T_i` | Interface temperature, $T_{sat}(P)$ | K |
| $T_{air}$ | `tank.T_air` | Ambient temperature | K |
| $U_L,\ U_V$ | `tank.U_L`, `tank.U_V` | Overall wall coefficients (outer-area basis) | W/(m²·K) |
| $\eta$ | `tank.eta` (`ηw`) | Share of vapor-wall heat sent to the interface | – |
| $\Delta h_{vap}$ | `ΔH` | Enthalpy of vaporization | J/kg |
| $Q_{IL},\ Q_{VI},\ Q_{V,in}$ | `Q_IL`, `Q_VI`, `Q_Vin` | Interface and wall heat flows | W |
| $S_{be},\ S_{bc}$ | `S_be`, `S_bc` | Boiling and condensation energy sources | W |
| $\alpha_L,\ \alpha_V$ | `αL`, `αV` | Thermal diffusivities | m²/s |
| $\alpha_{neq},\ \alpha_{cond}$ | `alpha_neq`, `alpha_cond` | Relaxation rates | 1/s |

### 2.3 Declaration of AI use

AI was used both in the creation of this md, as the creation of the code. As for this md, Claude Sonnet 5.5 was used, the prompt given was to organize all the information that was dispersed within all the assumptions and equations made by the student. As it was easier to organize and create an understandable reading of the process that the student followed to create the model. As for the code, the basis of it was made by the student using python (mainly for geometry analysis), it was then created as a julia code using both ChatGPT GPT-6 and Claude Sonnet 5.5. The coding for the different equations which restrict the pressure was done with AI by adapting the raw math done by the student on paper. Finally the image physical_schematic.svg was done by Claude Sonnet 5.5 by adapting a hand drawing of the student so as to better understand the problem that the model solves.


Note: Some parts of this particular document was added by AI without the intervention of the student, this were all marked by the student so as to not take credit of them. 


---

## 3. Mathematical model

### 3.1 Geometry and coordinates

For the sphere, with $R = d_i/2$:

$$H = d_i,\qquad V_{tank} = \frac{\pi d_i^3}{6} \tag{1}$$

The cross-section at height $z$ is a circle of radius $r$ with $r^2 = R^2 - (z-R)^2 = z(d_i - z)$, so

$$A(z) = \pi z\,(d_i - z),\qquad \frac{dA}{dz} = \pi\,(d_i - 2z) \tag{2}$$

By Archimedes' hat-box theorem the area of a spherical zone is $2\pi R_o\,\Delta z$, so the **wall area per unit height is exactly constant**:

$$\frac{dS_w}{dz} = 2\pi R_o = \pi d_o \tag{3}$$

This gives the wetted wall area $\pi d_o z_i$ for the liquid and $\pi d_o L_{dry}$ for the vapor.

The volume of the liquid cap of height $z_i$ is

$$V_L = \frac{\pi}{3} z_i^2\,(3R - z_i) \tag{4}$$

To invert (4), let $\phi = V_L/V_{tank}$ and $x = z_i/R - 1$. Then $\phi = (2 + 3x - x^3)/4$, i.e. $x^3 - 3x + 4\phi - 2 = 0$. With $x = 2\cos\theta$ this becomes $\cos 3\theta = 1 - 2\phi$, whose physical branch is

$$z_i = R\,(1 + 2\cos\theta),\qquad \theta = \frac{2\pi - \arccos(1 - 2\phi)}{3} \tag{5}$$

(check: $\phi = 0 \Rightarrow z_i = 0$; $\phi = 1 \Rightarrow z_i = d_i$). Because $dV_L = A\,dz_i$, the interface velocity is

$$\dot z_i = \frac{\dot V_L}{A(z_i)} \tag{6}$$

Each phase uses a **normalized coordinate** so that the grid follows the moving interface:

$$\xi_L = \frac{z}{z_i},\qquad \xi_V = \frac{z - z_i}{L_{dry}},\qquad L_{dry} = H - z_i,\qquad \xi_L,\xi_V \in [0,1] \tag{7}$$

By the chain rule, with $\partial_t|_{\xi}$ the time derivative following a grid node:

$$\left.\frac{\partial T}{\partial t}\right|_{\xi_L} = \left.\frac{\partial T}{\partial t}\right|_{z} + \xi_L\,\dot z_i\,\frac{\partial T}{\partial z},\qquad
\left.\frac{\partial T}{\partial t}\right|_{\xi_V} = \left.\frac{\partial T}{\partial t}\right|_{z} + (1-\xi_V)\,\dot z_i\,\frac{\partial T}{\partial z} \tag{8}$$

The vapor expression uses $\partial\xi_V/\partial t|_z = -(1-\xi_V)\dot z_i/L_{dry}$, since $\dot L_{dry} = -\dot z_i$.

*(For the cylinder option: $A = \pi d_i^2/4$, $A' = 0$, $z_i = V_L/A$, $H$ = `height`.)*

### 3.2 Thermodynamic model

**Peng–Robinson EOS** [1] in mass basis, with $R_s = R_u/M$:

$$P = \frac{R_s T}{v - b} - \frac{a(T)}{v^2 + 2bv - b^2} \tag{9a}$$

$$a(T) = a_c\left[1 + \kappa\left(1 - \sqrt{T/T_c}\right)\right]^2,\quad a_c = 0.45724\,\frac{R_s^2T_c^2}{P_c},\quad b = 0.07780\,\frac{R_s T_c}{P_c} \tag{9b}$$

$$\kappa = 0.37464 + 1.54226\,\omega - 0.26992\,\omega^2 \tag{9c}$$

The code uses $T_c = 33.145$ K, $P_c = 12.964$ bar and $\omega = -0.219$, giving $\kappa \approx 0.024$.

**Cubic in the compressibility factor.** With $Z = Pv/(R_sT)$, $A = aP/(R_sT)^2$ and $B = bP/(R_sT)$, equation (9) becomes

$$Z^3 - (1-B)Z^2 + (A - 3B^2 - 2B)Z - (AB - B^2 - B^3) = 0 \tag{10}$$

It is solved in closed form (trigonometric solution for three real roots, Cardano for one), roots with $Z \le B$ are discarded, and $v = Z R_s T/P$. The smallest remaining root is the liquid, the largest is the vapor.

**Volume translation** [2]. Uncorrected PR over-predicts liquid density of H₂ (≈ 25 % at 20 K, ≈ 4 % at 30 K). A constant shift $c$ is calibrated at the initial state:

$$c = v_L^{PR}\big(T_{sat}(P_0), P_0\big) - \frac{1}{\rho_{L,ref}},\qquad \rho_L(T,P) = \frac{1}{v_L^{PR}(T,P) - c} \tag{11}$$

A constant $c$ cancels in $\Delta h_{vap}$ (both phases shift by $-cP$ in enthalpy) and does not change $\partial P/\partial v$, so only the liquid density is affected.

**Derivatives.** With $\mathcal{D}(v) = v^2 + 2bv - b^2$, $s(T) = 1 + \kappa(1-\sqrt{T/T_c})$ and $g = 1/\sqrt{T T_c}$:

$$a' = \frac{da}{dT} = -a_c\,\kappa\,s\,g,\qquad
a'' = \frac{d^2a}{dT^2} = \tfrac12\,a_c\,\kappa\,g\left(\kappa g + \frac{s}{T}\right) \tag{12}$$

$$\left(\frac{\partial P}{\partial T}\right)_v = \frac{R_s}{v-b} - \frac{a'}{\mathcal{D}},\qquad
\left(\frac{\partial P}{\partial v}\right)_T = -\frac{R_sT}{(v-b)^2} + \frac{2a\,(v+b)}{\mathcal{D}^2} \tag{13}$$

**Departure functions.** From $(\partial u/\partial v)_T = T(\partial P/\partial T)_v - P$ and $(\partial c_v/\partial v)_T = T(\partial^2P/\partial T^2)_v$, integrating from $v \to \infty$ (ideal gas) to $v$, with $\mathcal{L}(v) = \ln\dfrac{v + (1+\sqrt2)b}{v + (1-\sqrt2)b}$:

$$u^{res} = \frac{T a' - a}{2\sqrt2\,b}\,\mathcal{L},\qquad
c_v^{res} = \frac{T a''}{2\sqrt2\,b}\,\mathcal{L},\qquad
h^{res} = u^{res} + Pv - R_sT \tag{14}$$

**Latent heat.** The ideal-gas part of $h$ cancels at the same $T$:

$$\Delta h_{vap}(T,P) = h^{res}(T, v_V) - h^{res}(T, v_L) \tag{15}$$

**Real-gas heat capacity** (thermodynamic identity $c_p - c_v = -T(\partial P/\partial T)_v^2/(\partial P/\partial v)_T$), with $c_v^0 = c_p^0 - R_s = \tfrac32 R_s$:

$$c_p = c_v^0 + c_v^{res} + \frac{T\,(\partial P/\partial T)_v^2}{-(\partial P/\partial v)_T} \tag{16}$$

**Saturation line** (Antoine form, $T$ in K and $P$ in bar), with $A = 3.54314$, $B = 99.395$, $C = 7.726$:

$$\log_{10}\!\frac{P_{sat}}{\text{bar}} = A - \frac{B}{T + C}\quad\Longleftrightarrow\quad T_{sat}(P) = \frac{B}{A - \log_{10}(P/\text{bar})} - C \tag{17}$$

### 3.3 Mass and volume balances

Total mass in the closed tank is constant, and the volume is rigid:

$$\frac{d}{dt}\big(\rho_L V_L + \rho_V V_V\big) = 0 \tag{18}$$

$$V_L + V_V = V_{tank}\ \Rightarrow\ \dot V_L + \dot V_V = 0 \tag{19}$$

The liquid loses mass only by evaporation. Defining $B_L$ as the cumulative evaporated mass, $\dot B_L = dB_L/dt$:

$$\frac{d}{dt}\big(\rho_L V_L\big) = -\dot B_L \tag{20}$$

The vapor balance $d(\rho_V V_V)/dt = +\dot B_L$ follows from (18) and (20), so it is not a separate residual.

**Average densities.** The state variables $\rho_L$ and $\rho_V$ are tied to the temperature profiles and pressure through volume-weighted averages (constitutive closure):

$$\rho_L = \frac{\int_0^{z_i}\rho_L(T_L,P)\,A\,dz}{\int_0^{z_i}A\,dz},\qquad
\rho_V = \frac{\int_{z_i}^{H}\rho_V(T_V,P)\,A\,dz}{\int_{z_i}^{H}A\,dz} \tag{21, 22}$$

$$\bar T_V = \frac{\int_{z_i}^{H}T_V\,A\,dz}{\int_{z_i}^{H}A\,dz} \tag{23}$$

Equation (21) is the thermal-expansion mechanism of the liquid; equation (22) is the EOS link between $P$, $\rho_V$ and $T_V$.

### 3.4 Liquid energy equation

Energy balance on a thin slice of liquid (stagnant, constant properties, conduction only):

$$\rho_L c_{p,L} A\,\frac{\partial T_L}{\partial t}\Big|_z = \frac{\partial}{\partial z}\!\left(k_L A\,\frac{\partial T_L}{\partial z}\right) + U_L\pi d_o\,(T_{air} - T_L) + A\,S_{bot} - \rho_L c_{p,L}A\,\alpha_{neq}\max(T_L - T_i, 0) \tag{24}$$

The term $\pi d_o$ comes from (3). Dividing by $\rho_L c_{p,L}A$, using (8) for the moving grid, with $\alpha_L = k_L/(\rho_L c_{p,L})$ and $\partial_z = \tfrac{1}{z_i}\partial_{\xi_L}$:

$$\frac{dT_{L,k}}{dt} = \xi_L\dot z_i\frac{\partial T_L}{\partial z} + \alpha_L\!\left(\frac{\partial^2T_L}{\partial z^2} + \frac{A'}{A}\frac{\partial T_L}{\partial z}\right) + \frac{U_L\pi d_o(T_{air}-T_L)}{A\,\rho_L c_{p,L}} + \frac{S_{bot}}{\rho_L c_{p,L}} - \alpha_{neq}\max(T_L - T_i, 0) \tag{25}$$

with $S_{bot} = U_{bot}A(0)(T_{air}-T_{L,1})/V_L$ **only for the cylinder with a Robin bottom**; it is zero for the sphere. The last term cools superheated liquid toward $T_i$ at rate $\alpha_{neq}$ (A8). (AI: it was zero for sphere, AI added it in case of a cylinder)

### 3.5 Vapor energy equation

Analogously, with $\alpha_V = k_V/(\rho_V c_{p,V})$ and $\partial_z = \tfrac{1}{L_{dry}}\partial_{\xi_V}$:

$$\rho_V c_{p,V} A\,\frac{\partial T_V}{\partial t}\Big|_z = \frac{\partial}{\partial z}\!\left(k_V A\,\frac{\partial T_V}{\partial z}\right) + (1-\eta)\,U_V\pi d_o\,(T_{air} - T_V) + \rho_V c_{p,V}A\,\alpha_{cond}\max(T_i - T_V, 0) \tag{26}$$

$$\frac{dT_{V,k}}{dt} = (1-\xi_V)\dot z_i\frac{\partial T_V}{\partial z} + \alpha_V\!\left(\frac{\partial^2T_V}{\partial z^2} + \frac{A'}{A}\frac{\partial T_V}{\partial z}\right) + \frac{(1-\eta)\,U_V\pi d_o(T_{air}-T_V)}{A\,\rho_V c_{p,V}} + \alpha_{cond}\max(T_i - T_V, 0) \tag{27}$$

Only the fraction $1-\eta$ of the vapor-wall heat enters the vapor bulk; the fraction $\eta$ goes to the interface balance (28). Here $c_{p,V}$ is the real-gas value (16) evaluated once at $T_{sat}(P_0)$, $P_0$.

### 3.6 Interface energy balance

Consider a zero-thickness control volume at $z = z_i$. The latent heat needed to evaporate at rate $\dot B_L$ must be supplied by:

- conduction arriving from the vapor, $Q_{VI}$;
- minus conduction leaving into the liquid, $Q_{IL}$;
- plus the energy released by superheated liquid relaxing to $T_i$, $S_{be}$;
- minus the energy absorbed by subcooled vapor heating to $T_i$ (supplied by condensation), $S_{bc}$;
- plus the share of vapor-wall heat routed to the interface, $\eta Q_{V,in}$.

$$\dot B_L\,\Delta h_{vap}(T_i, P) = Q_{VI} - Q_{IL} + S_{be} - S_{bc} + \eta\,Q_{V,in} \tag{28}$$

$$Q_{IL} = k_L A_i \left.\frac{\partial T_L}{\partial z}\right|_{z_i^-},\qquad
Q_{VI} = k_V A_i \left.\frac{\partial T_V}{\partial z}\right|_{z_i^+},\qquad
Q_{V,in} = U_V\,\pi d_o\,L_{dry}\,(T_{air} - \bar T_V) \tag{29}$$

$$S_{be} = \int_0^{z_i}\rho_L c_{p,L}\,\alpha_{neq}\max(T_L - T_i,0)\,A\,dz,\qquad
S_{bc} = \int_{z_i}^{H}\rho_V c_{p,V}\,\alpha_{cond}\max(T_i - T_V,0)\,A\,dz \tag{30}$$

Signs: $Q_{IL}>0$ means heat flows from the interface down into the liquid (temperature rising toward the interface); $Q_{VI}>0$ means heat flows down from the vapor to the interface. $Q_{V,in}$ is exact for the sphere because of (3). All terms are in W, and $\dot B_L < 0$ would mean net condensation.

### 3.7 Boundary and interface conditions

**Sphere** (poles at $z=0$ and $z=H$, where $A \to 0$):

$$\left.\frac{\partial T_L}{\partial \xi_L}\right|_{\xi_L=0} = 0,\qquad \left.\frac{\partial T_V}{\partial \xi_V}\right|_{\xi_V=1} = 0 \tag{31}$$

**Interface** (both geometries):

$$T_L(\xi_L = 1) = T_{sat}(P),\qquad T_V(\xi_V = 0) = T_L(\xi_L = 1) \tag{32}$$

**Cylinder** (code options, not used in the spherical run) (AI):

$$k_L\frac{1}{z_i}\left.\frac{\partial T_L}{\partial \xi_L}\right|_{0} + \frac{Q_{slab}}{A(0)} = 0,\qquad
\frac{k_V}{L_{dry}}\left.\frac{\partial T_V}{\partial \xi_V}\right|_{1} = U_{roof}(1-\eta)(T_{air} - T_{V,n_V})\ \ \text{(Robin) or } 0\ \ \text{(Neumann)} \tag{33}$$

### 3.8 Numerical discretization

Each phase uses $n$ uniform nodes in $\xi$, with $h = 1/(n-1)$. The code applies second-order finite differences:

$$\partial_\xi T_k \approx \frac{T_{k+1}-T_{k-1}}{2h},\qquad
\partial^2_\xi T_k \approx \frac{T_{k+1}-2T_k+T_{k-1}}{h^2} \tag{34a}$$

$$\partial_\xi T_1 \approx \frac{-3T_1 + 4T_2 - T_3}{2h},\qquad
\partial_\xi T_n \approx \frac{3T_n - 4T_{n-1} + T_{n-2}}{2h} \tag{34b}$$

Integrals over $z$ use the trapezoid rule in $\xi$ (weights $w_1 = w_n = h/2$, $w_k = h$). Since $\int_0^{z_i} f A\,dz = z_i\int_0^1 f A\,d\xi$, the factor $z_i$ cancels in the ratios (21)–(23) and remains in the sources (30):

$$\int_0^1 f\,d\xi \approx \sum_k w_k f_k \tag{35}$$

### 3.9 DAE system

The state vector is $\mathbf u = [V_L, V_V, \rho_L, \rho_V, B_L, P, T_{L,1..n_L}, T_{V,1..n_V}]$, of length $6 + n_L + n_V$ (88 with 41 nodes per phase). The solver finds $\mathbf u(t)$ such that $\mathbf F(t, \mathbf u, \dot{\mathbf u}) = 0$. Residuals, in code order:

| `res` index | Residual | Balance | Eq. |
|---|---|---|---|
| 1 | $\rho_L\dot V_L + V_L\dot\rho_L + \rho_V\dot V_V + V_V\dot\rho_V$ | Total mass | (18) |
| 2 | $\dot V_L + \dot V_V$ | Rigid volume | (19) |
| 3 | $\rho_L - \bar\rho_L$ | Mean liquid density | (21) |
| 4 | $-\dot B_L\Delta h_{vap} + Q_{VI} - Q_{IL} + S_{be} - S_{bc} + \eta Q_{V,in}$ | Interface energy | (28) |
| 5 | $\dot B_L + \rho_L\dot V_L + V_L\dot\rho_L$ | Liquid mass | (20) |
| 6 | $\rho_V - \bar\rho_V$ | Mean vapor density | (22) |
| 7 | pole condition on $T_{L,1}$ | Symmetry / bottom BC | (31), (33) |
| $6+k$, $k=2..n_L-1$ | $\dot T_{L,k} - F_{L,k}$ | Liquid energy | (25) |
| $6+n_L$ | $T_{L,n_L} - T_{sat}(P)$ | Interface equilibrium | (32) |
| $6+n_L+1$ | $T_{L,n_L} - T_{V,1}$ | Temperature continuity | (32) |
| $6+n_L+k$, $k=2..n_V-1$ | $\dot T_{V,k} - F_{V,k}$ | Vapor energy | (27) |
| $6+n_L+n_V$ | top condition on $T_{V,n_V}$ | Pole / roof BC | (31), (33) |

Unknowns: $6 + n_L + n_V$. Equations: $6 + (1 + (n_L-2) + 1) + (1 + (n_V-2) + 1) = 6 + n_L + n_V$.

### 3.10 Initial conditions and solver

At $t = 0$ the tank is at saturation: $T_{L,k} = T_{V,k} = T_{sat}(P_0)$, $P = P_0$, $V_L = LF_0\,V_{tank}$, $V_V = V_{tank} - V_L$, $\rho_L = \rho_L(T_{sat}, P_0)$ from (11), $\rho_V = \rho_V(T_{sat}, P_0)$ from (9), and $B_L = 0$.

The system is integrated with `DFBDF()` (a variable-order, variable-step fixed-leading-coefficient BDF method for fully implicit DAEs, in the family of DASSL/IDA [6], [7]) (AI). `differential_vars` marks $P$ and the four boundary-condition nodes (bottom, interface in liquid, interface in vapor, top) as algebraic.

---

## 4. Function-by-function reference of `LH2_1D_pressurization.jl`

### 4.1 Constants

| Code | Meaning | Value / formula |
|---|---|---|
| `Ru`, `M_H2`, `Rs` | Universal gas constant, molar mass, specific gas constant | $R_s = R_u/M \approx 4124.5$ J/(kg·K) |
| `Tc`, `Pc`, `ω` | Critical temperature and pressure, acentric factor | 33.145 K, 12.964 bar, −0.219 |
| `κ`, `S2`, `ac`, `b` | PR parameters, $\sqrt2$ | (9b), (9c) |
| `cp0`, `cv0` | Ideal-gas heat capacities | $c_p^0 = \tfrac52R_s$, $c_v^0 = c_p^0 - R_s$ (A9) |

### 4.2 Thermodynamic functions

| Function | Computes | Math and origin |
|---|---|---|
| `antoine_P(T)` | Saturation pressure, Pa | (17), empirical correlation |
| `antoine_T(P)` | Saturation temperature, K | (17) inverted |
| `sq(T)` | $s(T) = 1 + \kappa(1-\sqrt{T/T_c})$ | PR alpha function (9b) |
| `a_pr(T)` | $a(T) = a_c s^2$ | (9b) |
| `da_pr(T)` | $da/dT$ | (12), chain rule |
| `d2a_pr(T)` | $d^2a/dT^2$ | (12), second derivative |
| `P_pr(T, v)` | Pressure from EOS | (9a) |
| `dPdT_v(T, v)` | $(\partial P/\partial T)_v$ | (13) |
| `dPdv_T(T, v)` | $(\partial P/\partial v)_T$ | (13) |
| `Lg(v)` | $\mathcal{L}(v)$ | Integral of $1/\mathcal{D}$ in (14) |
| `u_res(T, v)` | Residual internal energy | (14), from $(\partial u/\partial v)_T = T(\partial P/\partial T)_v - P$ |
| `cv_res(T, v)` | Residual $c_v$ | (14), from $(\partial c_v/\partial v)_T = T(\partial^2P/\partial T^2)_v$ |
| `h_res(T, v)` | Residual enthalpy | (14), $h = u + Pv$ |
| `volume_roots(T, P)` | Liquid and vapor specific volumes | Solves cubic (10); roots with $Z>B$ kept, sorted ascending |
| `v_liq(T, P)`, `v_vap(T, P)` | Smallest / largest root | (10) |
| `c_shift(P0, ρ_ref)` | Péneloux shift | (11) |
| `ρ_L(T, P, c)` | Liquid density | (11) |
| `ρ_V(T, P)` | Vapor density | $1/v_V$ from (10) |
| `β_V(T, P)` | Vapor thermal expansion coefficient | $-(\partial P/\partial T)_v/[v(\partial P/\partial v)_T]$; **not used** in the residuals (AI)|
| `β_L(T, P, c)` | Liquid thermal expansion coefficient | Centered difference of $\rho_L$, $\Delta T = 10^{-3}$ K; **not used** in the residuals (AI)|
| `Δh_vap(T, P)` | Latent heat | (15); errors if PR gives fewer than two roots |
| `cp_real_V(T, v)` | Real-gas vapor $c_p$ | (16) |

### 4.3 Tank type and geometry

`Tank1D` groups all parameters; `Base.@kwdef` allows `Tank1D(P0 = 9e5)`.

| Field | Symbol | Default | Meaning |
|---|---|---|---|
| `geometry` | – | `:sphere` | `:sphere` or `:cylinder` |
| `d_i`, `d_o` | $d_i$, $d_o$ | 2.73, 2.735 m | Inner and outer diameter |
| `height` | $H$ | 12.3 m | Height (cylinder only) |
| `LF_0` | $LF_0$ | 0.95 | Initial liquid volume fraction |
| `P0` | $P_0$ | 8.82×10⁵ Pa | Initial pressure |
| `T_air` | $T_{air}$ | 293.15 K | Ambient temperature |
| `U_L`, `U_V` | $U_L$, $U_V$ | 0.00373 W/(m²·K) | Wall coefficients (liquid / vapor side) |
| `U_bot`, `U_roof`, `Q_slab` | – | 0.00373, 0.00373, 0 | Cylinder only (AI)|
| `eta` | $\eta$ | 0.97 | Share of vapor-wall heat to interface |
| `n_L`, `n_V` | $n_L$, $n_V$ | 41, 41 | Nodes per phase |
| `boundary_roof`, `boundary_bot` | – | `:Robin` | Cylinder only (AI)|
| `cp_L`, `k_L` | $c_{p,L}$, $k_L$ | 29.403 kJ/(kg·K), 0.09 W/(m·K) | Constant liquid properties|
| `cp_V`, `k_V` | $c_{p,V}$, $k_V$ | `NaN` → (16) at $P_0$, 0.04 W/(m·K) | Vapor properties |
| `alpha_neq`, `alpha_cond` | $\alpha_{neq}$, $\alpha_{cond}$ | 1, 100 s⁻¹ | Relaxation rates (AI) |
| `rho_L_ref` | $\rho_{L,ref}$ | 52.8 kg/m³ | Reference saturated-liquid density at $P_0$ |

| Function | Computes | Math and origin |
|---|---|---|
| `zmax(t)` | $H$ | (1) |
| `tank_volume(t)` | $V_{tank}$ | (1) |
| `area(t, z)` | $A(z)$ | (2) |
| `darea(t, z)` | $dA/dz$ | (2); used in the $A'/A$ term of (25), (27) |
| `height_from_volume(t, V_L)` | $z_i$ from $V_L$ | (5), with $\phi$ clamped to $[10^{-9}, 1-10^{-9}]$ to avoid singular poles |
| `c_shift(t)` | Péneloux shift for this tank | (11) with `t.P0`, `t.rho_L_ref` |
| `cp_vapour(t)` | Vapor $c_p$ | `t.cp_V`, or (16) at $T_{sat}(P_0)$ evaluated once (constant property) |
| `trap_w(n)` | Trapezoid weights | (35) |

### 4.4 `dae_nonisobaric!(res, du, u, tank, t)`

Computes the residual vector of Section 3.9. Steps in order:

1. **Unpack** states and derivatives. `TT = promote_type(...)` keeps the arrays type-stable under automatic differentiation. `dP` is read but never used.
2. **Geometry**: $z_i$ from (5), $L_{dry}$, $A_i$, $\dot z_i = \dot V_L/A_i$ from (6), node coordinates $z_k$ from (7), areas $A_k$.
3. **Averages**: $\rho_L$, $\rho_V$ and $\bar T_V$ with trapezoid weights, giving the right-hand sides of (21)–(23).
4. **Interface properties**: $T_i = T_{L,n_L}$ and $\Delta h_{vap}(T_i, P)$ from (15).
5. **Phase properties**: $c_{p,V}$, $\alpha_L = k_L/(\rho_Lc_{p,L})$, $\alpha_V = k_V/(\rho_Vc_{p,V})$.
6. **Interface fluxes**: one-sided derivatives (34b) give $Q_{IL}$ and $Q_{VI}$; $Q_{V,in}$ from (29).
7. **Bottom source** $S_{bot}$ (cylinder with Robin bottom only).
8. **Liquid loop** ($k = 2..n_L-1$): right-hand side $F_{L,k}$ of (25) with (34a); accumulates $S_{be}$ (30).
9. **Vapor loop** ($k = 2..n_V-1$): right-hand side $F_{V,k}$ of (27); accumulates $S_{bc}$ (30).
10. **Assemble residuals** per the table in Section 3.9, using $T_{sat}(P)$ from (17) for the interface node.

### 4.5 Initial conditions and solve

| Function | Computes | Notes |
| `initial_conditions(tank)` | $\mathbf u_0$ and `differential_vars` | Section 3.10. `dvars` is `false` for $P$ (index 6), $T_{L,1}$ (7), $T_{L,n_L}$ ($6+n_L$), $T_{V,1}$ ($7+n_L$) and $T_{V,n_V}$ ($6+n_L+n_V$) |
| `solve_tank(tank; t_end, saveat, reltol, abstol)` | Builds `DAEProblem` and integrates with `DFBDF()` | Default 24 h, output every 600 s, `reltol = 1e-6`, `abstol = 1e-8`, `initializealg = NoInit()` (no consistent initialization), initial step `dt = 1e-3` s |

---

## 5. Limitations and known issues

1. **No pressure-work term in the energy equations.** The vapor equation (27) has no $dP/dt$ (compression heating) term, and the liquid equation (25) neglects liquid compressibility. In a closed tank where $P$ rises by bar, compression of the vapor is physically relevant; `dP` is available in the residual but unused.
2. **Inconsistent initial derivatives.** `solve_tank` passes `du0 = 0` together with `NoInit()`. At $t=0$ the true derivatives are nonzero (wall heating), so the first steps rely on the tiny initial step `dt = 1e-3`. A consistent initialization (for example `BrownFullBasicInit()`) is an alternative to test. (AI)
3. **Constant properties.** $c_{p,L}$, $k_L$ and $k_V$ are constants; $c_{p,V}$ is evaluated once at $P_0$ although $P$ and $T_V$ change.
4. **Validity of the correlations.** Antoine (17) is a fit over a limited range (typically about 21–32 K for H₂, i.e. up to roughly 11 bar), and PR becomes less accurate near the critical point ($T_c = 33.145$ K). $\Delta h_{vap}$ uses PR roots at $(T_i, P)$ with $T_i$ from Antoine, so the two phases are not exactly at PR equilibrium. (AI)
5. **Pole conditions.** The zero-gradient condition (31) assumes the poles are adiabatic; heat enters laterally through (3). $A \to 0$ at both poles, so $A'/A$ is large for nodes adjacent to a pole, and the model is stiff as $LF \to 1$ ($L_{dry} \to 0$). (AI)
6. **Empirical parameters.** $\eta$, $\alpha_{neq}$ and $\alpha_{cond}$ have no first-principles value and should be calibrated against data.
7. **No convection, wall inertia or ortho–para conversion** (A1, A6, A10).

---

## 6. Comparizon with cylindrical model
If we compare the CryoEvap.jl model by F. Huerta, the results are similar in the sense that both pressures rize at an approximately constant rate. However, the difference in pressure vary. The difference in the cylindrical model of CryoEvap.jl is approximately 0.4 bar, as for the spherical model its 1.1 bar. This may be a small difference, however it is important to note that the importance of keeping a balance on pressure is critical when it comes to analyzing the most efficient means of transport for LH2. The graph for the CryoEvap model is in the file Tank_Pressure_CryoEvap.jpeg in the repository.

## 7. Conclusions
The model describes the pressurization of LH2 tanks with a 1 dimensional model, assuming no difference in the angular direction. The main limitations are the assumption of 1D, no ortho-para conversion and no convection, which greatly influences how much heat transfer there could be and, in consequence, underestimate the pressurization of the tank. 

The values coincide in behaviour to the CryoEvap model, this being a constant rise in pressure (approximately), although it shows a bigger change in pressure after 24 hrs. This could mean that the efficiency of the spherical vs. cylindrical is in favor of the cylindrical tanks, given that CryoEvap was done using cylindrical as a base calculation.

The model adapted CryoEvap, using the same methodology as previous works, by calculating pressure indirectly through constraints built as the equations of mass and energy balance. The use of Peng-Robinson for the estimates of volume also allows for limitations, as the model falls appart when reaching critical points.



## 8. References

1. Peng, D.-Y., & Robinson, D. B. (1976). A new two-constant equation of state. *Industrial & Engineering Chemistry Fundamentals*, 15(1), 59–64. https://doi.org/10.1021/i160057a011
2. Péneloux, A., Rauzy, E., & Fréze, R. (1982). A consistent correction for Redlich–Kwong–Soave volumes. *Fluid Phase Equilibria*, 8(1), 7–23. https://doi.org/10.1016/0378-3812(82)80002-2
3. Leachman, J. W., Jacobsen, R. T., Penoncello, S. G., & Lemmon, E. W. (2009). Fundamental equations of state for parahydrogen, normal hydrogen, and orthohydrogen. *Journal of Physical and Chemical Reference Data*, 38(3), 721–748. https://doi.org/10.1063/1.3160306
4. Poling, B. E., Prausnitz, J. M., & O'Connell, J. P. (2001). *The Properties of Gases and Liquids* (5th ed.). McGraw-Hill. (Departure functions and cubic equations of state.)
5. Bird, R. B., Stewart, W. E., & Lightfoot, E. N. (2002). *Transport Phenomena* (2nd ed.). Wiley. (Energy balances and conduction equations.)
6. Brenan, K. E., Campbell, S. L., & Petzold, L. R. (1996). *Numerical Solution of Initial-Value Problems in Differential-Algebraic Equations*. SIAM.
7. Rackauckas, C., & Nie, Q. (2017). DifferentialEquations.jl – a performant and feature-rich ecosystem for solving differential equations in Julia. *Journal of Open Research Software*, 5(1), 15. https://doi.org/10.5334/jors.151
8. CryoEvap.jl: the residual structure of `dae_nonisobaric` follows this package, as stated in the code header. (Repository given by the course)
9. Linstrom, P. J., & Mallard, W. G. (Eds.). NIST Chemistry WebBook, NIST Standard Reference Database 69 (hydrogen phase-change data; Antoine form). (from the repository given by the course)


## 9. Signed AI use declaration
## Declaración de uso de IA (obligatoria; sección final de README.md, equivalente a la «última página» que exige el programa)

* **Nombre:** ________________________
* **Proyecto:** P___
* **Fecha:** ________________________

Marque lo que corresponda y complete la tabla:

* [ ] No usé IA en este proyecto.
* [x] Usé IA para escribir, depurar o modificar el código.
* [x] Usé IA para documentar el código (comentarios, docstrings, instrucciones de ejecución).
* [x] Usé IA para elaborar o mejorar figuras o el esquema físico.
* [x] Usé IA para mejorar la estructura o la redacción del texto (uso desaconsejado; detalle abajo).
* [ ] Otro uso (detalle abajo).

| Herramienta (nombre y versión) | Para qué se usó | Archivos o secciones afectadas | Cómo verifiqué el resultado |
| :--- | :--- | :--- | :--- |
|Claude Sonnet 5.5, Chat GPT6 |Para la redacción ordenada del código principal mediante la matemática hecha por mi |LH2_1D_pressurization |Verifiqué consistencia física de los resultados y que se haya implementado todo lo que le pedí (todas las ecuaciones) |
|Claude Sonnet 5.5 |Redacción modelo.md. Se uso exclusivamente despues de mandar un orden lógico de lo que se necesitaba, se usó meramente como una herramienta para ahorrar tiempo y ser mas eficiente, NO redacto partes que no fueron entregadas por mí a excepcion de las que estan marcadas (como ya se declaró en la sección 2.3) |modelo.md |Verifique punto por punto todo lo escrito, marcando todas las partes que agregó y eliminando las que no tenían sentido o que yo personalmente no entendía. |
|Claude Sonnet 5.5|Creación del schematic físico. Esto fue a partir de un dibujo (pobremente hecho pero con todos los datos y detalles de subido) hecho a mano por mí. Se uso meramente para una mejor legibilidad dado que no considero que mi dibujo sea enteramente legible y entendible por cualquier persona. |physical_schematic.svg |Verifiqué que no haya cambiado nada de lo que le mandé y que fuese fiel al original creado por mí. |

Además, según el programa, la declaración debe incluir:

* **a)** Los prompts o conversaciones usados para todo uso de IA distinto del código (texto, figuras, esquema; si son extensos, expórtelos a la carpeta `ia/` del repositorio y enlácelos). Para el código basta indicar la herramienta y para qué se usó; no es necesario adjuntar sus prompts.
* **b)** Cómo usó la información entregada por la IA para mejorar la entrega.
* **c)** Una reflexión de un párrafo, escrita por usted, sobre la calidad, precisión, exactitud y especificidad de lo que entregó la IA, con al menos un ejemplo de error o limitación que detectó y cómo lo corrigió.

Declaro que el texto de esta entrega es de mi autoría, que la información anterior es completa y veraz, y que puedo explicar todo el código entregado.

* **Firma:** ___Matías José Zirulnik Hidalgo __

