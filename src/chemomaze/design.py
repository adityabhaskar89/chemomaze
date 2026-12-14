"""Experiment-facing helpers: acid-to-base inventory ratio, surface-tension isotherm and success prediction."""
import numpy as np
from .successlaw import P_eq16

# Szyszkowski fit to the stalagmometric data of Lagzi et al. (JACS 2010, Fig. S3):
# Pi = A ln(1 + K c), A = 8.84 mN/m, K = 54.2 per mM (R^2 = 0.996); Gamma_inf = A/RT = 3.6 umol/m^2.
SZ_A_mN_per_m, SZ_K_per_mM = 8.84, 54.2

def surface_pressure(c_mM):
    """Surface-tension drop (mN/m) for HDA concentration c (mM)."""
    return SZ_A_mN_per_m * np.log1p(SZ_K_per_mM * np.asarray(c_mM, float))

def inventory_ratio(V_base_uL, pH_base, V_gel_uL, c_acid_mM=None, pH_gel=None):
    """r = moles of acid in the gel / moles of hydroxide in the maze fill."""
    c_oh = 10 ** (pH_base - 14) * 1e3            # mM
    if c_acid_mM is None: c_acid_mM = 10 ** (-pH_gel) * 1e3
    return (c_acid_mM * V_gel_uL) / (c_oh * V_base_uL)

def gel_volume_for(r, V_base_uL, pH_base, c_acid_mM):
    c_oh = 10 ** (pH_base - 14) * 1e3
    return r * c_oh * V_base_uL / c_acid_mM

def predict_success(r, sigma_r, pKa=None, eta=None, n=10, release=1.0):
    """Shortest-route probability from the independent-pair law (eqn 16) on random n x n mazes.
    Give pKa for an equilibrium (protonation) sensor or eta for the kinetic sensor.
    release: release time in units of n^2 field times."""
    if (pKa is None) == (eta is None): raise ValueError('give exactly one of pKa or eta')
    kind = f'sat{pKa}' if pKa is not None else 'kin'
    return P_eq16(n, r, kind, 0.024 if eta is None else eta, sigma_r, release)
