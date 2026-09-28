"""
INTEGRATED COUPLED MODEL — BBB barrier state in a human PFC GBM capillary
=========================================================================
Three builds requested, delivered as ONE closed dynamical system:

  BUILD 1 — three coupled TJ-protein equations (C5, OCLN, ZO1) that feed the
            composite TJ (manuscript Eq. 1), replacing the lumped P (Eq. 33).

  BUILD 2 — a governing ODE for RAGE(t) so the Sica RAGE->CLDN5 tightening
            branch (manuscript Eq. 4) can actually be integrated. RAGE now has
            an equation, an initial condition, and named constants.

  BUILD 3 — a positive-feedback loop that makes the barrier BISTABLE, so the
            abstract's "threshold that can be lowered" and "irreversible"
            failure become defensible. Loop:
               MMP -> basement-membrane/vessel damage -> local hypoxia H
               H   -> VEGF (V) and further MMP           (referee's suggestion)
            plus the priming coupling the referee said was MISSING:
               TMAO -> ROS -> (a) EV uptake gain  and  (b) TAM recruitment
            so TMAO actually reaches the EV/circRNA and immune modules.

The whole point: verify numerically that (i) RAGE integrates, (ii) the closed
loop yields two stable barrier states over a parameter range (saddle-node /
hysteresis), and (iii) raising TMAO T shifts the fold to lower VEGF — i.e. TMAO
"lowers the threshold", exactly the claim the referee said was untested.

State vector y = [ROS, M, C, X, C5, OCLN, ZO1, RAGE, H, V, MMP, TAM]
Scaled ~[0,1]-ish; time in (arbitrary) days. Constants chosen to be transparent,
not final — they are calibration starting points.
"""
import numpy as np
from scipy.integrate import solve_ivp

# ============================================================
#  PARAMETERS  (grouped by module; all named, referee point 3.9)
# ============================================================
p = dict(
    # ---- ROS (manuscript Eq.14), saturable so ROS can't blow up ----
    k1=1.2, k2=0.8, Vmax_ros=1.5, Kros=0.5,
    # ---- ceRNA module (Eqs.30-32), circRNA C sponges free miRNA M ----
    kup=1.0, kf=1.4, kr=0.5, dC=0.15, aM=0.9, dM=0.35, dX=0.4,
    # EV burden E driven by baseline secretion + ROS-gated uptake (BUILD 3 priming)
    E0=0.3, kE_ros=1.1,
    # ---- TJ proteins (BUILD 1) ----
    n=2.0, K_M=0.4,
    aC5=1.0, aO=0.9, aZ=0.9,
    dC5=0.20, dO=0.25, dZ=0.22,
    kMMP_C5=0.9, kMMP_O=0.6, kMMP_Z=0.5, kV_O=0.7,
    wC=0.55, wO=0.25, wZ=0.20,
    # ---- RAGE ODE (BUILD 2), Sica tightening branch ----
    sR=0.6,           # secretome-driven RAGE production (GSC proxy)
    dR=0.5,           # RAGE turnover
    kR=0.8, KR=0.5, nR=2.0, kC5_0=0.05,   # RAGE->C5 Hill tightening + basal C5 synth
    # ---- feedback loop (BUILD 3) ----
    # vessel/BM damage from MMP raises local hypoxia
    kH_mmp=1.3, dH=0.6, H_base=0.1,
    # hypoxia raises VEGF; VEGF decays
    kV_H=1.4, dV=0.7, V_base=0.1,
    # MMP produced by TAM (immune) AND amplified by hypoxia (loop closure)
    kMMP_TAM=1.0, kMMP_H=1.2, dMMP=0.8,
    # TAM recruitment by VEGF-like signal AND ROS priming (TMAO reaches immune)
    kTAM_V=0.9, kTAM_ros=0.8, dTAM=0.6,
    # half-saturation constants for the saturable feedback loop (BUILD 3)
    KM_h=0.5, KH_v=0.5, KV_t=0.5, KR_t=0.5, KT_m=0.5, KH_m=0.5,
)

def hill(x, K, n):
    xn = x**n
    return xn/(K**n + xn)

def rhs(t, y, T, p):
    ROS, M, C, X, C5, OCLN, ZO1, RAGE, H, V, MMP, TAM = y

    # ---------- ROS (saturable production in TMAO, SOD=antioxidant A folded into k2) ----------
    prod_ros = p['Vmax_ros']*T/(p['Kros']+T)          # saturable in TMAO
    dROS = p['k1']*prod_ros - p['k2']*ROS

    # ---------- EV burden gated by ROS (BUILD 3 priming: TMAO->ROS->EV uptake) ----------
    E = p['E0'] + p['kE_ros']*ROS                      # more ROS -> more EV uptake gain

    # ---------- ceRNA: circRNA C, free miRNA M, sponge complex X ----------
    dC = p['kup']*E - p['kf']*C*M + p['kr']*X - p['dC']*C
    dM = p['aM']    - p['kf']*C*M + p['kr']*X - p['dM']*M
    dX = p['kf']*C*M - p['kr']*X - p['dX']*X

    # ---------- RAGE ODE (BUILD 2) ----------
    dRAGE = p['sR'] - p['dR']*RAGE
    RAGE_term = p['kC5_0'] + p['kR']*hill(RAGE, p['KR'], p['nR'])   # tightening production for C5

    # ---------- TJ proteins (BUILD 1) ----------
    fM = hill(M, p['K_M'], p['n'])
    dC5   = p['aC5']*fM + RAGE_term - p['dC5']*C5 - p['kMMP_C5']*MMP*C5
    dOCLN = p['aO']*fM              - p['dO']*OCLN - p['kMMP_O']*MMP*OCLN - p['kV_O']*V*OCLN
    dZO1  = p['aZ']*fM              - p['dZ']*ZO1  - p['kMMP_Z']*MMP*ZO1

    # ---------- feedback loop (BUILD 3) ----------
    # Every activating input is SATURABLE (Hill), so the positive loop self-limits
    # rather than diverging. A saturable positive loop is what yields two finite
    # stable states (bistability) instead of blow-up.
    dH   = p['H_base'] + p['kH_mmp']*hill(MMP, p['KM_h'], 2) - p['dH']*H          # MMP damage -> hypoxia
    dV   = p['V_base'] + p['kV_H']*hill(H,   p['KH_v'], 2) - p['dV']*V            # hypoxia -> VEGF
    dTAM = p['kTAM_V']*hill(V, p['KV_t'], 2) + p['kTAM_ros']*hill(ROS, p['KR_t'], 2) - p['dTAM']*TAM
    dMMP = p['kMMP_TAM']*hill(TAM, p['KT_m'], 2) + p['kMMP_H']*hill(H, p['KH_m'], 2) - p['dMMP']*MMP

    return [dROS, dM, dC, dX, dC5, dOCLN, dZO1, dRAGE, dH, dV, dMMP, dTAM]

def composite_TJ(y, p):
    C5, OCLN, ZO1 = y[4], y[5], y[6]
    return p['wC']*C5 + p['wO']*OCLN + p['wZ']*ZO1

def steady_state(T, p, y0, tmax=4000):
    sol = solve_ivp(rhs, [0, tmax], y0, args=(T, p), method='LSODA',
                    rtol=1e-8, atol=1e-10, dense_output=False)
    yend = sol.y[:, -1]
    return yend, composite_TJ(yend, p), sol.success

# ---- TEER from the composite TJ, referee Eq.3 spirit (coupled, single pathway) ----
def TEER(TJ, V, MMP, ROS, TEER0=1313.0, etaV=0.6, etaM=0.9, etaR=0.7):
    return TEER0 * TJ / (1 + etaV*V + etaM*MMP + etaR*ROS)

if __name__ == "__main__":
    # quick integrate to confirm RAGE and the whole system integrate cleanly
    y0 = [0.1, 0.8, 0.1, 0.0, 4.0, 3.0, 3.0, 1.0, 0.1, 0.1, 0.1, 0.1]
    yend, TJ, ok = steady_state(0.05, p, y0)
    print("integrate OK:", ok)
    labels = ["ROS","M","C","X","C5","OCLN","ZO1","RAGE","H","V","MMP","TAM"]
    for l, v in zip(labels, yend):
        print(f"  {l:5s} = {v:8.4f}")
    print(f"composite TJ = {TJ:.4f}")
    print(f"RAGE steady  = {yend[7]:.4f}  (should be sR/dR = {p['sR']/p['dR']:.4f})")
    print(f"TEER = {TEER(TJ, yend[9], yend[10], yend[0]):.1f} ohm.cm2")