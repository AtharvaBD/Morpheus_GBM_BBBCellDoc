"""
COMPONENT 1 — Three coupled tight-junction protein equations
=============================================================
Replaces the single lumped protein P in the manuscript's Eq. (33) with three
protein-specific ODEs (claudin-5, occludin, ZO-1). This makes the composite
Eq. (1)  TJ = wC*C5 + wO*OCLN + wZ*ZO1  have REAL inputs, resolving the
referee's point that the decomposition (Eq. 1) is never used.

Design principles (all defensible from the biology in the manuscript):
- Each TJP is synthesised under control of the FREE endothelial miRNA pool M
  (miR-126 / miR-107 family are positive regulators of TJPs). Sponging of M by
  EV-delivered circRNA lowers free M -> lowers synthesis. This keeps the SAME
  Hill activator sign as Eq. (33), so text/equation finally agree.
- Claudin-5 additionally receives the Sica RAGE tightening term (Component 2)
  and is additionally degraded by MMP. This is why C5 must be its own variable:
  it is the only TJP with the RAGE branch and the steepest TEER dependence.
- Occludin additionally carries VEGF-dependent phosphorylation loss (documented
  in the manuscript's own Discussion).
- Weights wC,wO,wZ reflect the electrophysiology: claudin-5 dominates TEER, so
  wC > wO ~ wZ. Values below are a defensible starting set to be calibrated.
"""
import numpy as np

# ----- protein-specific weights for the composite TJ (Eq. 1) -----
# claudin-5 dominates paracellular electrical resistance
wC, wO, wZ = 0.55, 0.25, 0.20          # sum = 1.0  (referee: give the weights values)

# ----- shared Hill activation by free miRNA M -----
n_hill  = 2.0                           # cooperativity (n>1)
K_M     = 0.4                           # half-activation free-miRNA level

def hill_act(M, K=K_M, n=n_hill):
    Mn = M**n
    return Mn / (K**n + Mn)

# ----- per-protein rate constants (synthesis a, decay d, insult k) -----
# synthesis maxima
aC5, aOCLN, aZO1 = 1.0, 0.9, 0.9
# basal first-order turnover (TJP half-lives hours->days)
dC5, dOCLN, dZO1 = 0.20, 0.25, 0.22
# MMP-mediated proteolysis (claudin-5 most sensitive)
kMMP_C5, kMMP_O, kMMP_Z = 0.9, 0.6, 0.5
# VEGF-dependent occludin phosphorylation/internalisation
kV_OCLN = 0.7

def tjp_rhs(C5, OCLN, ZO1, M, MMP, V, RAGE_term):
    """
    Returns dC5/dt, dOCLN/dt, dZO1/dt.
    M         : free endothelial miRNA (from ceRNA module, Component-shared)
    MMP       : matrix metalloproteinase activity (immune module)
    V         : VEGF signalling
    RAGE_term : Sica tightening production for claudin-5 (Component 2 supplies)
    """
    fM = hill_act(M)
    dC5   = aC5*fM   + RAGE_term            - dC5_*C5   - kMMP_C5*MMP*C5
    dOCLN = aOCLN*fM                        - dOCLN_*OCLN - kMMP_O*MMP*OCLN - kV_OCLN*V*OCLN
    dZO1  = aZO1*fM                         - dZO1_*ZO1  - kMMP_Z*MMP*ZO1
    return dC5, dOCLN, dZO1

# expose decay constants with distinct names to avoid shadowing above
dC5_, dOCLN_, dZO1_ = dC5, dOCLN, dZO1

def composite_TJ(C5, OCLN, ZO1):
    """Eq. (1) with weights now defined."""
    return wC*C5 + wO*OCLN + wZ*ZO1

if __name__ == "__main__":
    # sanity: at high free miRNA, no MMP, no VEGF, no RAGE -> proteins near synthesis/decay steady state
    fM = hill_act(1.0)
    C5ss = (aC5*fM)/dC5_
    print(f"free-miRNA saturated fM={fM:.3f}  ->  C5 steady˜{C5ss:.3f}")
    print(f"composite TJ at (1,1,1) = {composite_TJ(1,1,1):.3f}  (should be 1.0)")