"""Finite acid inventory field + kinetic / saturating transducers."""
import numpy as np, json, sys, math
from .graph_sim import make_maze, bfs, pH_of, KW, US, UB, SIGMAS
GAMMA = 1.0

class FiniteField:
    """C du/dt = -Gamma L u, gel node 0 has capacity Vg (in cell volumes); r = acid/base inventory."""
    def __init__(self, adj, r):
        N = len(adj); L = np.zeros((N, N))
        for i, a in enumerate(adj):
            L[i, i] = len(a)
            for j in a: L[i, j] = -1
        if r is None:   # infinite reservoir: gel held fixed
            self.inf = True
            lam, Q = np.linalg.eigh(L[1:, 1:]); self.lam, self.Q = lam, Q
            self.c = Q.T @ np.ones(N - 1); self.N = N
            return
        self.inf = False
        Vg = r * (N - 1) * abs(UB) / US
        Cs = np.ones(N); Cs[0] = Vg
        ci = 1 / np.sqrt(Cs)
        M = (ci[:, None] * L) * ci[None, :]
        lam, Q = np.linalg.eigh(M)
        u0 = np.full(N, UB); u0[0] = US
        self.lam, self.Q, self.ci = lam, Q, ci
        self.a = Q.T @ (np.sqrt(Cs) * u0)
        self.N = N
    def u(self, t):
        if self.inf:
            w = np.ones(self.N); w[1:] = 1 - self.Q @ (np.exp(-GAMMA * self.lam * t) * self.c)
            return UB + (US - UB) * w
        return self.ci * (self.Q @ (np.exp(-GAMMA * self.lam * t) * self.a))

def sensed(u, kind):
    pH = pH_of(u)
    if kind == 'log':   return -pH * np.log(10)            # ln c_p, equilibrium, unsaturated (gain ln10 per pH)
    if kind == 'kin':                                       # ln c_p = -k2 t_tr [OH-] = -eta [OH-]/[OH-]_b
        OH = 10 ** (pH - 14); return -0.024 * OH / 0.01
    if kind.startswith('sat'):
        pka = float(kind[3:]); return -np.log(1 + 10 ** (pH - pka))   # ln f_p
    raise ValueError

SIG_R = np.logspace(-5, -1, 13)   # noise in ln c_p (relative concentration noise)

def run(n, r, kind, t0_frac, n_mazes=40, n_trials=6, p_loop=0.08, sigmas=SIG_R, seed=7):
    rng = np.random.default_rng(seed + 1000 * n)
    S = len(sigmas); popt = np.zeros(S); lr = np.zeros(S); cnt = 0; ds = []
    contrasts = []; acid_frac = []
    for m in range(n_mazes):
        adj = make_maze(n, p_loop, rng); N = n * n; src, rel = 0, N - 1
        dist = bfs(adj, src); d = int(dist[rel]); ds.append(d)
        F = FiniteField(adj, r)
        t0 = t0_frac * n * n
        acid_frac.append(float(np.mean(pH_of(F.u(t0))[:] < 7)))
        # contrasts along the shortest route at time of passage
        route = [rel]
        while route[-1] != src:
            i = route[-1]; route.append(min(adj[i], key=lambda j: dist[j]))
        prev = None
        for k, i in enumerate(route[:-1]):
            fw = [j for j in adj[i] if j != prev]
            if len(fw) >= 2:
                ph = sensed(F.u(t0 + k), kind); corr = route[k + 1]
                for wj in fw:
                    if wj != corr and dist[wj] != dist[corr]: contrasts.append(ph[corr] - ph[wj])
            prev = i
        T = S * n_trials; sig = np.repeat(sigmas, n_trials)
        pos = np.full(T, rel); prv = np.full(T, -1); steps = np.zeros(T, int); done = np.zeros(T, bool)
        k = 0; cap = 10 * n * n
        while not done.all() and k < cap:
            ph = sensed(F.u(t0 + k), kind)
            for tr in np.nonzero(~done)[0]:
                i = pos[tr]; fw = [j for j in adj[i] if j != prv[tr]]
                if len(fw) == 0: nxt = prv[tr]
                elif len(fw) == 1: nxt = fw[0]
                else:
                    y = ph[fw] + sig[tr] * rng.standard_normal(len(fw)); nxt = fw[int(np.argmax(y))]
                prv[tr] = i; pos[tr] = nxt; steps[tr] += 1
                if nxt == src: done[tr] = True
            k += 1
        steps[~done] = cap
        for si in range(S):
            st = steps[si * n_trials:(si + 1) * n_trials]
            popt[si] += np.sum(st == d); lr[si] += np.sum(st / d)
        cnt += n_trials
    popt /= cnt; lr /= cnt
    out = dict(n=n, r=r, kind=kind, t0_frac=t0_frac, d=float(np.mean(ds)), popt=popt.tolist(), lenratio=lr.tolist(),
               med_contrast=float(np.median(np.abs(contrasts))) if contrasts else 0.0, acid_frac=float(np.mean(acid_frac)))
    half = popt[0] / 2; ls = np.log(sigmas); j = np.nonzero(popt < half)[0]
    if len(j) and j[0] > 0:
        a = j[0]; f = (half - popt[a - 1]) / (popt[a] - popt[a - 1]); out['sig_half'] = float(np.exp(ls[a - 1] + f * (ls[a] - ls[a - 1])))
    idx = np.nonzero(lr >= 1.25)[0]
    if len(idx) and idx[0] > 0:
        a = idx[0]; f = (1.25 - lr[a - 1]) / (lr[a] - lr[a - 1]); out['sig_star'] = float(np.exp(ls[a - 1] + f * (ls[a] - ls[a - 1])))
    elif len(idx) and idx[0] == 0: out['sig_star'] = float(sigmas[0]) / 10
    else: out['sig_star'] = float(sigmas[-1])
    return out

if __name__ == '__main__':
    n = int(sys.argv[1]); r = None if sys.argv[2] == 'inf' else float(sys.argv[2]); kind = sys.argv[3]
    tf = float(sys.argv[4]); nm = int(sys.argv[5]) if len(sys.argv) > 5 else 40
    res = run(n, r, kind, tf, n_mazes=nm)
    print(json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in res.items() if k not in ('popt', 'lenratio')}),
          [round(x, 2) for x in res['popt']])
