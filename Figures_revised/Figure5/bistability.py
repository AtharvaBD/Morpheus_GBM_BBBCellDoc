"""
BISTABILITY ANALYSIS
====================
Goal: prove the closed loop yields TWO stable barrier states over a parameter
range (saddle-node bifurcation + hysteresis), and that raising TMAO T shifts the
fold toward lower VEGF -> "TMAO lowers the threshold".

Strategy:
- Reduce to the feedback core (H, V, MMP, TAM, ROS) driven by an external
  angiogenic bias 'beta' (a VEGF set-point proxy standing in for tumour VEGF
  burden). Sweep beta up then down; if the stable branch jumps at different beta
  values on the way up vs down, the system is bistable (hysteresis).
- Repeat at several TMAO levels T. If the up-jump (the fold) moves to LOWER beta
  as T rises, TMAO lowers the threshold the paper's central claim.

We retune the loop gains so the healthy branch actually exists at low drive.
"""
import numpy as np
from scipy.integrate import solve_ivp

# --- retuned feedback-core parameters so BOTH states exist with a WIDE
#     bistable window. Key: strong, sharply-switching positive loop (higher
#     Hill gains, thresholds near mid-range) so the damaged state self-maintains
#     as beta is lowered -> visible hysteresis. ---
q = dict(
    Vmax_ros=1.0, Kros=0.5, k2=1.0,          # ROS
    H_base=0.02, kH_mmp=2.2, dH=1.0, KM_h=0.9,
    kV_H=2.2, dV=1.0, KH_v=0.9,              # V produced by hypoxia (+ external beta)
    kTAM_V=1.4, kTAM_ros=1.5, dTAM=1.0, KV_t=0.9, KR_t=0.35,
    kMMP_TAM=2.2, kMMP_H=1.0, dMMP=1.0, KT_m=0.9, KH_m=0.9,
)

def hill(x, K, n=4):
    # sharper switch (n=4) makes the two states well-separated -> clear hysteresis
    x = max(x, 0.0)
    xn = x**n
    return xn/(K**n + xn)

def core_rhs(t, y, beta, T, q):
    ROS, H, V, MMP, TAM = y
    dROS = q['Vmax_ros']*T/(q['Kros']+T) - q['k2']*ROS
    dH   = q['H_base'] + q['kH_mmp']*hill(MMP, q['KM_h']) - q['dH']*H
    dV   = beta + q['kV_H']*hill(H, q['KH_v']) - q['dV']*V
    dTAM = q['kTAM_V']*hill(V, q['KV_t']) + q['kTAM_ros']*hill(ROS, q['KR_t']) - q['dTAM']*TAM
    dMMP = q['kMMP_TAM']*hill(TAM, q['KT_m']) + q['kMMP_H']*hill(H, q['KH_m']) - q['dMMP']*MMP
    return [dROS, dH, dV, dMMP, dTAM]

def settle(beta, T, y0, q, tmax=3000):
    sol = solve_ivp(core_rhs, [0, tmax], y0, args=(beta, T, q),
                    method='LSODA', rtol=1e-9, atol=1e-11)
    return sol.y[:, -1]

def hysteresis(T, betas, q):
    """Sweep beta up from a healthy start, then down from a damaged start."""
    up_MMP, down_MMP = [], []
    # UP: start healthy, carry state forward
    y = [0.05, 0.05, 0.05, 0.05, 0.05]
    for b in betas:
        y = settle(b, T, y, q)
        up_MMP.append(y[3])
    # DOWN: start damaged (high), carry state backward
    y = [1.0, 2.0, 2.0, 2.5, 1.5]
    for b in betas[::-1]:
        y = settle(b, T, y, q)
        down_MMP.append(y[3])
    down_MMP = down_MMP[::-1]
    return np.array(up_MMP), np.array(down_MMP)

def find_fold_up(betas, up_MMP, thresh=0.8):
    """beta at which the UP sweep jumps to the damaged branch (MMP crosses thresh)."""
    idx = np.where(up_MMP > thresh)[0]
    return betas[idx[0]] if len(idx) else np.nan

if __name__ == "__main__":
    betas = np.linspace(0.0, 1.2, 61)

    print("=== Hysteresis test (bistability) ===")
    for T in [0.05, 0.25]:
        up, down = hysteresis(T, betas, q)
        gap = np.max(np.abs(up - down))
        bistable = gap > 0.3
        print(f"T={T:.2f}: max |up-down| MMP gap = {gap:.3f}  -> bistable: {bistable}")

    print("\n=== TMAO shifts the fold ===")
    for T in [0.05, 0.15, 0.25, 0.35]:
        up, down = hysteresis(T, betas, q)
        fold = find_fold_up(betas, up)
        print(f"T={T:.2f}: up-sweep fold at beta={fold:.3f}")