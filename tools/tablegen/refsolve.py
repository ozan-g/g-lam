import numpy as np
def T_of_eps(eps, lam):
    """T as a function of eps = 1 + x (keeps precision near x = -1)."""
    x = eps - 1
    omx2 = eps*(2 - eps)
    y = np.sqrt(1 - lam*lam*omx2)
    with np.errstate(all='ignore'):
        psi = np.where(omx2 > 0, np.arccos(np.clip(x*y + lam*omx2, -1, 1)), np.arccosh(np.maximum(x*y + lam*omx2, 1)))
        return (psi/np.sqrt(np.abs(omx2)) - x + lam*y)/omx2
def T_of_x(x, lam): return T_of_eps(1 + x, lam)
def solve_eps(lam, T):
    lo = np.full_like(T, -80.0); hi = np.full_like(T, 30.0)
    for _ in range(110):
        mid = 0.5*(lo+hi); Tm = T_of_eps(np.exp(mid), lam); big = Tm > T
        lo = np.where(big, mid, lo); hi = np.where(big, hi, mid)
    return np.exp(0.5*(lo+hi))
def solve(lam, T): return solve_eps(lam, T) - 1
