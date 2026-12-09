# =====================================================================
#  Closed liquid H2 tank: 1D liquid + 1D vapor model (PR)
#  Non-isobaric DAE system with the SAME residual structure as
#  CryoEvap.jl (dae_nonisobaric), with :cylinder or :sphere geometry.
#
#  dP/dt is not computed explicitly: P is an algebraic variable
#  determined by the constraints (total mass, volume, liquid mass
#  balance, interfacial energy balance, T_interface = T_sat(P)).
#
#  State vector u = [V_L, V_V, ρ_L, ρ_V, B_L, P, T_L(1..n_L), T_V(1..n_V)]
#      T_L: from bottom (z=0) to interface;  T_V: from interface to top.
#      B_L: cumulative evaporated mass [kg];  dB_L = evaporation rate [kg/s]
#  Units: SI, MASS basis.  z is measured from the BOTTOM of the tank.
# =====================================================================

using OrdinaryDiffEq
using OrdinaryDiffEqBDF
using SciMLBase: NoInit
using LinearAlgebra
using Printf
# ---------------------------------------------------------------------
# 1. H2 Thermodynamics: Peng-Robinson (mass basis) + Antoine
# ---------------------------------------------------------------------
const Ru   = 8.314462618
const M_H2 = 2.01588e-3
const Rs   = Ru / M_H2

const Tc = 33.145
const Pc = 12.964e5
const ω  = -0.219
const κ  = 0.37464 + 1.54226ω - 0.26992ω^2
const S2 = sqrt(2.0)
const ac = 0.45724 * Rs^2 * Tc^2 / Pc
const b  = 0.07780 * Rs * Tc / Pc

const cp0 = 2.5 * Rs               # ideal gas (frozen rotation, T < ~60 K)
const cv0 = cp0 - Rs

antoine_P(T) = 1e5 * 10^(3.54314 - 99.395 / (T + 7.726))
antoine_T(P) = 99.395 / (3.54314 - log10(P / 1e5)) - 7.726

sq(T)    = 1 + κ * (1 - sqrt(T / Tc))
a_pr(T)  = ac * sq(T)^2
da_pr(T) = -ac * κ * sq(T) / sqrt(T * Tc)
function d2a_pr(T)
    g = 1 / sqrt(T * Tc)
    return 0.5 * ac * κ * g * (κ * g + sq(T) / T)
end
P_pr(T, v)   = Rs * T / (v - b) - a_pr(T) / (v^2 + 2b * v - b^2)
dPdT_v(T, v) = Rs / (v - b) - da_pr(T) / (v^2 + 2b * v - b^2)
dPdv_T(T, v) = -Rs * T / (v - b)^2 + 2 * a_pr(T) * (v + b) / (v^2 + 2b * v - b^2)^2
Lg(v)        = log((v + (1 + S2) * b) / (v + (1 - S2) * b))
u_res(T, v)  = (T * da_pr(T) - a_pr(T)) / (2S2 * b) * Lg(v)
cv_res(T, v) = T * d2a_pr(T) / (2S2 * b) * Lg(v)
h_res(T, v)  = u_res(T, v) + P_pr(T, v) * v - Rs * T

"Specific volumes (m³/kg) from the PR cubic at (T,P), in ascending order."
function volume_roots(T, P)
    A  = a_pr(T) * P / (Rs * T)^2
    B  = b * P / (Rs * T)
    c2 = -(1 - B)
    c1 = A - 3B^2 - 2B
    c0 = -(A * B - B^2 - B^3)
    p  = c1 - c2^2 / 3
    q  = 2c2^3 / 27 - c2 * c1 / 3 + c0
    Δ  = (q / 2)^2 + (p / 3)^3
    if Δ < 0
        r   = 2sqrt(-p / 3)
        ang = acos(clamp(3q / (2p) * sqrt(-3 / p), -1.0, 1.0)) / 3
        t   = [r * cos(ang - 2π * k / 3) for k in 0:2]
    else
        sΔ = sqrt(Δ)
        t  = [cbrt(-q / 2 + sΔ) + cbrt(-q / 2 - sΔ)]
    end
    Z = sort(t .- c2 / 3)
    Z = filter(z -> z > B, Z)
    return Z .* (Rs * T / P)
end
v_liq(T, P) = first(volume_roots(T, P))
v_vap(T, P) = last(volume_roots(T, P))

# CONSTANT (Péneloux) volume translation, calibrated at the initial tank state using
# a saturated liquid reference density at P0 (NIST/CoolProp). Uncorrected PR overestimates
# H2 ρ_L (~25% at 20 K, ~4% at 30 K), so the reference must be close to the operating T.
# Linear interpolation between 20 K and 30 K yielded a β_L (thermal expansion) ~2 times smaller.
c_shift(P0, ρ_ref) = v_liq(antoine_T(P0), P0) - 1 / ρ_ref

ρ_L(T, P, c)  = 1 / (v_liq(T, P) - c)
ρ_V(T, P)  = 1 / v_vap(T, P)
β_V(T, P)  = (v = v_vap(T, P); -dPdT_v(T, v) / (v * dPdv_T(T, v)))
β_L(T, P, c; d = 1e-3) = -(ρ_L(T + d, P, c) - ρ_L(T - d, P, c)) / (2d) / ρ_L(T, P, c)

"Enthalpy of vaporization [J/kg] with PR at (T,P)."
function Δh_vap(T, P)
    vs = volume_roots(T, P)
    length(vs) < 2 && error("PR does not yield both liquid and vapor roots at T=$(T) K, P=$(P) Pa")
    return h_res(T, last(vs)) - h_res(T, first(vs))
end

"Real vapor cp (PR) at (T,v)."
cp_real_V(T, v) = cv0 + cv_res(T, v) + T * dPdT_v(T, v)^2 / (-dPdv_T(T, v))

# ---------------------------------------------------------------------
# 2. Tank and generic geometry (vertical cylinder / sphere)
# ---------------------------------------------------------------------
Base.@kwdef struct Tank1D
    geometry::Symbol = :sphere     # :sphere | :cylinder
    d_i::Float64     = 2.73        # inner diameter [m]
    d_o::Float64     = 2.735       # outer diameter [m]
    height::Float64  = 12.3        # height (cylinder only) [m]
    LF_0::Float64    = 0.95
    P0::Float64      = 8.82e5
    T_air::Float64   = 293.15
    U_L::Float64     = 0.00373
    U_V::Float64     = 0.00373
    U_bot::Float64   = 0.00373     # cylinder only
    U_roof::Float64  = 0.00373     # cylinder only
    Q_slab::Float64  = 0.0         # cylinder only [W]
    eta::Float64     = 0.97
    n_L::Int         = 41
    n_V::Int         = 41
    boundary_roof::Symbol = :Robin     # cylinder only: :Robin | :Neumann
    boundary_bot::Symbol  = :Robin     # cylinder only
    # "constant" phase properties (like const_thermophysical = true)
    cp_L::Float64    = 11.0e3      # J/kg/K  (VERIFY)
    k_L::Float64     = 0.09        # W/m/K   (VERIFY)
    cp_V::Float64    = NaN         # J/kg/K  (NaN => calculated with PR at P0)
    k_V::Float64     = 0.03        # W/m/K   (VERIFY)
    alpha_neq::Float64  = 1.0      # [1/s] bulk boiling (superheated liquid)
    alpha_cond::Float64 = 100.0    # [1/s] condensation (subcooled vapor)
    rho_L_ref::Float64  = 53.35    # kg/m³ saturated liquid at P0 (NIST/CoolProp) -> volume translation
end

zmax(t::Tank1D)    = t.geometry === :sphere ? t.d_i : t.height
tank_volume(t::Tank1D) = t.geometry === :sphere ? π * t.d_i^3 / 6 : π * t.d_i^2 / 4 * t.height
area(t::Tank1D, z)  = t.geometry === :sphere ? π * z * (t.d_i - z) : π * t.d_i^2 / 4
darea(t::Tank1D, z) = t.geometry === :sphere ? π * (t.d_i - 2z) : zero(z)

"Liquid height from the bottom based on V_L."
function height_from_volume(t::Tank1D, VL)
    if t.geometry === :sphere
        R   = t.d_i / 2
        φl  = clamp(VL / tank_volume(t), 1e-9, 1 - 1e-9)
        θ   = (2π - acos(1 - 2φl)) / 3
        return R * (1 + 2cos(θ))
    else
        return VL / (π * t.d_i^2 / 4)
    end
end

c_shift(t::Tank1D) = c_shift(t.P0, t.rho_L_ref)

cp_vapour(t::Tank1D) = isnan(t.cp_V) ?
    cp_real_V(antoine_T(t.P0), v_vap(antoine_T(t.P0), t.P0)) : t.cp_V

# Trapezoidal weights over ξ ∈ [0,1] with n nodes
trap_w(n) = (w = fill(1.0 / (n - 1), n); w[1] *= 0.5; w[end] *= 0.5; w)

# ---------------------------------------------------------------------
# 3. DAE residuals (same structure as CryoEvap's dae_nonisobaric)
# ---------------------------------------------------------------------
function dae_nonisobaric!(res, du, u, tank::Tank1D, t)
    nL, nV = tank.n_L, tank.n_V
    TT = promote_type(eltype(u), eltype(du))

    V_L, V_V, ρL, ρV, B_L, P = u[1], u[2], u[3], u[4], u[5], u[6]
    dV_L, dV_V, dρL, dρV, dB_L, dP = du[1], du[2], du[3], du[4], du[5], du[6]
    T_L  = @view u[7:6+nL]
    T_V  = @view u[7+nL:6+nL+nV]
    dT_L = @view du[7:6+nL]
    dT_V = @view du[7+nL:6+nL+nV]

    c_sh  = c_shift(tank)

    # --- geometry ---
    H     = zmax(tank)
    z_i   = height_from_volume(tank, V_L)
    L_dry = H - z_i
    A_i   = area(tank, z_i)
    zi_dot = dV_L / A_i                       # interface velocity
    h_L   = 1.0 / (nL - 1)
    h_V   = 1.0 / (nV - 1)
    wL, wV = trap_w(nL), trap_w(nV)
    ξL = range(0.0, 1.0, length = nL)
    ξV = range(0.0, 1.0, length = nV)

    zL = [ξL[k] * z_i for k in 1:nL]
    zV = [z_i + ξV[k] * L_dry for k in 1:nV]
    AL = [area(tank, z) for z in zL]
    AV = [area(tank, z) for z in zV]

    # --- average phase densities (A dz weighted average) ---
    ρL_calc = sum(wL[k] * ρ_L(T_L[k], P, c_sh) * AL[k] for k in 1:nL) / sum(wL[k] * AL[k] for k in 1:nL)
    ρV_calc = sum(wV[k] * ρ_V(T_V[k], P) * AV[k] for k in 1:nV) / sum(wV[k] * AV[k] for k in 1:nV)
    T_Vavg  = sum(wV[k] * T_V[k] * AV[k] for k in 1:nV) / sum(wV[k] * AV[k] for k in 1:nV)

    # --- interface ---
    T_i = T_L[nL]
    ΔH  = Δh_vap(T_i, P)

    # --- phase properties ---
    cpV = cp_vapour(tank)
    αL  = tank.k_L / (ρL * tank.cp_L)
    αV  = tank.k_V / (ρV * cpV)
    ηw  = tank.eta

    # --- heat fluxes at the interface ---
    d1bwd_L = (3 * T_L[nL] - 4 * T_L[nL-1] + T_L[nL-2]) / (2h_L)
    d1fwd_V = (-3 * T_V[1] + 4 * T_V[2] - T_V[3]) / (2h_V)
    Q_IL  = tank.k_L * A_i * d1bwd_L / z_i        # heat from interface into liquid
    Q_VI  = tank.k_V * A_i * d1fwd_V / L_dry      # heat from vapor into interface
    Q_Vin = tank.U_V * π * tank.d_o * L_dry * (tank.T_air - T_Vavg)   # vapor wall

    # --- bottom source (cylinder with Robin only) distributed across liquid volume ---
    S_bot = (tank.geometry === :cylinder && tank.boundary_bot === :Robin) ?
            tank.U_bot * area(tank, 0.0) * (tank.T_air - T_L[1]) / V_L : zero(TT)

    # --- liquid PDE (internal nodes) ---
    dTL_calc = zeros(TT, nL)
    S_be = zero(TT)
    for k in 2:nL-1
        dTdξ  = (T_L[k+1] - T_L[k-1]) / (2h_L)
        d2Tdξ = (T_L[k+1] - 2T_L[k] + T_L[k-1]) / h_L^2
        dTdz  = dTdξ / z_i
        d2Tdz = d2Tdξ / z_i^2
        S_wall = tank.U_L * π * tank.d_o * (tank.T_air - T_L[k]) / AL[k] / (ρL * tank.cp_L)
        relax  = tank.alpha_neq * max(T_L[k] - T_i, zero(TT))
        dTL_calc[k] = ξL[k] * zi_dot * dTdz + αL * (d2Tdz + darea(tank, zL[k]) / AL[k] * dTdz) +
                      S_wall + S_bot / (ρL * tank.cp_L) - relax
        S_be += wL[k] * AL[k] * z_i * ρL * tank.cp_L * relax
    end

    # --- vapor PDE (internal nodes) ---
    dTV_calc = zeros(TT, nV)
    S_bc = zero(TT)
    for k in 2:nV-1
        dTdξ  = (T_V[k+1] - T_V[k-1]) / (2h_V)
        d2Tdξ = (T_V[k+1] - 2T_V[k] + T_V[k-1]) / h_V^2
        dTdz  = dTdξ / L_dry
        d2Tdz = d2Tdξ / L_dry^2
        S_wall = tank.U_V * (1 - ηw) * π * tank.d_o * (tank.T_air - T_V[k]) / AV[k] / (ρV * cpV)
        cond   = tank.alpha_cond * max(T_i - T_V[k], zero(TT))
        dTV_calc[k] = (1 - ξV[k]) * zi_dot * dTdz + αV * (d2Tdz + darea(tank, zV[k]) / AV[k] * dTdz) +
                      S_wall + cond
        S_bc += wV[k] * AV[k] * L_dry * ρV * cpV * cond
    end

    # ---------------- residuals ----------------
    res[1] = ρL * dV_L + V_L * dρL + ρV * dV_V + V_V * dρV         # total mass
    res[2] = dV_L + dV_V                                            # constant volume
    res[3] = ρL - ρL_calc                                           # average ρ_L
    res[4] = -dB_L * ΔH + (Q_VI - Q_IL + S_be - S_bc + Q_Vin * ηw)  # interfacial energy
    res[5] = dB_L + ρL * dV_L + V_L * dρL                           # liquid mass
    res[6] = ρV - ρV_calc                                           # average ρ_V

    # liquid: node 1 = bottom condition, 2..nL-1 = PDE, nL = saturation
    if tank.geometry === :cylinder
        d1fwd_L = (-3 * T_L[1] + 4 * T_L[2] - T_L[3]) / (2h_L)
        res[7] = tank.k_L * d1fwd_L / z_i + tank.Q_slab / area(tank, 0.0)
    else
        res[7] = (-3 * T_L[1] + 4 * T_L[2] - T_L[3]) / (2h_L)        # symmetry at the pole
    end
    for k in 2:nL-1
        res[6+k] = dT_L[k] - dTL_calc[k]
    end
    res[6+nL] = T_L[nL] - antoine_T(P)                              # T_i = T_sat(P)

    # vapor: node 1 = continuity, 2..nV-1 = PDE, nV = top condition
    res[6+nL+1] = T_L[nL] - T_V[1]
    for k in 2:nV-1
        res[6+nL+k] = dT_V[k] - dTV_calc[k]
    end
    d1bwd_V = (3 * T_V[nV] - 4 * T_V[nV-1] + T_V[nV-2]) / (2h_V)
    if tank.geometry === :cylinder && tank.boundary_roof === :Robin
        res[6+nL+nV] = tank.k_V * d1bwd_V / L_dry - tank.U_roof * (1 - ηw) * (tank.T_air - T_V[nV])
    else
        res[6+nL+nV] = d1bwd_V
    end
    return nothing
end

# ---------------------------------------------------------------------
# 4. Initial conditions and solver
# ---------------------------------------------------------------------
function initial_conditions(tank::Tank1D)
    nL, nV = tank.n_L, tank.n_V
    V   = tank_volume(tank)
    Ti0 = antoine_T(tank.P0)
    VL0 = tank.LF_0 * V
    u0  = zeros(6 + nL + nV)
    u0[1] = VL0
    u0[2] = V - VL0
    u0[3] = ρ_L(Ti0, tank.P0, c_shift(tank))
    u0[4] = ρ_V(Ti0, tank.P0)
    u0[5] = 0.0
    u0[6] = tank.P0
    u0[7:6+nL]       .= Ti0
    u0[7+nL:6+nL+nV] .= Ti0
    # differential variables: V_L, V_V, ρ_L, ρ_V, B_L and internal T nodes
    dvars = fill(true, length(u0))
    dvars[6] = false                                 # algebraic P
    dvars[7] = false; dvars[6+nL] = false            # bottom and interface (liquid)
    dvars[7+nL] = false; dvars[6+nL+nV] = false      # interface and top (vapor)
    return u0, dvars
end

function solve_tank(tank::Tank1D; t_end = 24 * 3600.0, saveat = 600.0,
                    reltol = 1e-6, abstol = 1e-8)
    u0, dvars = initial_conditions(tank)
    du0 = zeros(length(u0))
    prob = DAEProblem(dae_nonisobaric!, du0, u0, (0.0, t_end), tank; differential_vars = dvars)
    return solve(prob, DFBDF(); saveat = saveat, reltol = reltol, abstol = abstol,
                 initializealg = SciMLBase.NoInit(), dt = 1e-3)
end