"""Global sensitivity analysis (Section 6.9)."""
import sys, json, numpy as np
from scipy.stats import qmc
from chemomaze.successlaw import P_eq16

def model(x, which):
    # x in unit cube
    lr = np.log(0.05) + x[0] * (np.log(1.5) - np.log(0.05)); r = float(np.exp(lr))
    ls = np.log(1e-5) + x[2] * (np.log(1e-1) - np.log(1e-5)); sigma = float(np.exp(ls))
    t0f = 0.5 + x[3] * 3.5
    n = int(round(6 + x[4] * 8)); n = n - (n % 2)          # 6, 8, 10, 12, 14
    if which == 'eq':
        pka = 5 + x[1] * 6; return P_eq16(n, r, f'sat{pka:.3f}', 0.024, sigma, t0f)
    eta = float(np.exp(np.log(0.006) + x[1] * (np.log(0.096) - np.log(0.006))))
    return P_eq16(n, r, 'kin', eta, sigma, t0f)

def sobol(which, m=9):
    k = 5; s = qmc.Sobol(2 * k, scramble=True, seed=3); X = s.random_base2(m); A, B = X[:, :k], X[:, k:]
    fA = np.array([model(a, which) for a in A]); fB = np.array([model(b, which) for b in B])
    V = np.var(np.r_[fA, fB]); S1, ST = [], []; FAB = []
    for i in range(k):
        ABi = A.copy(); ABi[:, i] = B[:, i]; fAB = np.array([model(a, which) for a in ABi])
        S1.append(float(np.mean(fB * (fAB - fA)) / V)); ST.append(float(0.5 * np.mean((fA - fAB) ** 2) / V))
        print(which, i, S1[-1], ST[-1], flush=True)
        FAB.append(fAB)
    rng = np.random.default_rng(0); B1 = []; BT = []
    for _ in range(500):
        ii = rng.integers(0, len(A), len(A)); Vb = np.var(np.r_[fA[ii], fB[ii]])
        B1.append([np.mean(fB[ii] * (FAB[i][ii] - fA[ii])) / Vb for i in range(k)])
        BT.append([0.5 * np.mean((fA[ii] - FAB[i][ii]) ** 2) / Vb for i in range(k)])
    B1 = np.array(B1); BT = np.array(BT)
    return dict(S1=S1, ST=ST, S1_ci=np.percentile(B1, [2.5, 97.5], 0).T.tolist(), ST_ci=np.percentile(BT, [2.5, 97.5], 0).T.tolist(), mean=float(np.mean(fA)), var=float(V), N=int(len(A)))

if __name__ == '__main__':
    which = sys.argv[1]; m = int(sys.argv[2]) if len(sys.argv) > 2 else 9
    names = ['acid inventory r', 'pKa' if which == 'eq' else 'kinetic gain eta', 'sensing noise sigma_r', 'release time t0/n^2', 'maze size n']
    res = sobol(which, m); res['names'] = names
    json.dump(res, open(f'sobol_{which}.json', 'w'), indent=1)
