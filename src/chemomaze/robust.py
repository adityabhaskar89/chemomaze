"""Robustness studies: noise models, transport number, unequal diffusivities, kinetic gain, pKa, inventory."""
import numpy as np, json, sys, math
from .graph_sim import make_maze, bfs, pH_of, Field, t_arr, US, UB, KW
from scipy.special import ndtr

# ---------------- fields ----------------
class LinField:
    """Equal diffusivities; r=None unlimited acid, else finite inventory ratio r. gamma = field rate (cells^2 per cell-time)."""
    def __init__(self, adj, r, gamma=1.0):
        N = len(adj); L = np.zeros((N, N))
        for i, a in enumerate(adj):
            L[i, i] = len(a)
            for j in a: L[i, j] = -1
        self.N, self.g = N, gamma
        if r is None:
            lam, Q = np.linalg.eigh(L[1:, 1:]); self.inf = True
            self.lam, self.Q, self.c = lam, Q, Q.T @ np.ones(N - 1)
        else:
            self.inf = False
            Vg = r * (N - 1) * abs(UB) / US; Cs = np.ones(N); Cs[0] = Vg; ci = 1 / np.sqrt(Cs)
            lam, Q = np.linalg.eigh((ci[:, None] * L) * ci[None, :])
            u0 = np.full(N, UB); u0[0] = US
            self.lam, self.Q, self.ci, self.a = lam, Q, ci, Q.T @ (np.sqrt(Cs) * u0)
    def u(self, t):
        if self.inf:
            w = np.ones(self.N); w[1:] = 1 - self.Q @ (np.exp(-self.g * self.lam * t) * self.c)
            return UB + (US - UB) * w
        return self.ci * (self.Q @ (np.exp(-self.g * self.lam * t) * self.a))

class TwoSpecies:
    """H+ (A) and OH- (B) diffuse with rates gA, gB on the graph and neutralize instantly. r=None: gel held at u_g."""
    def __init__(self, adj, r, gA, gB, dt=0.05):
        N = len(adj); L = np.zeros((N, N))
        for i, a in enumerate(adj):
            L[i, i] = len(a)
            for j in a: L[i, j] = -1
        self.L, self.N, self.gA, self.gB, self.dt, self.r = L, N, gA, gB, dt, r
        self.C = np.ones(N)
        if r is not None: self.C[0] = r * (N - 1) * abs(UB) / US
        self.A = np.zeros(N); self.B = np.full(N, -UB); self.A[0] = US; self.B[0] = 0; self.t = 0.0
    def _step(self, h):
        L, C = self.L, self.C
        self.A = self.A - h * self.gA * (L @ self.A) / C
        self.B = self.B - h * self.gB * (L @ self.B) / C
        if self.r is None: self.A[0] = US; self.B[0] = 0.0
        m = np.minimum(self.A, self.B); self.A -= m; self.B -= m
        self.t += h
    def advance(self, t):
        while self.t < t - 1e-12: self._step(min(self.dt, t - self.t))
        return self.A - self.B

# ---------------- transducers ----------------
def sensed(u, kind, eta=0.024):
    pH = pH_of(u)
    if kind == 'log': return -pH * np.log(10)
    if kind == 'kin': return -eta * 10 ** (pH - 14) / 0.01
    if kind.startswith('sat'): return -np.log(1 + 10 ** (pH - float(kind[3:])))
    raise ValueError(kind)

# ---------------- noise ----------------
def make_noise(mode, N, adj, rng, n_tr):
    """Returns per-trajectory structures for noise generation."""
    st = {'mode': mode}
    if mode in ('frozen', 'smooth'):
        Z = rng.standard_normal((n_tr, N))
        if mode == 'smooth':      # spatially correlated over ~2 cells: two passes of neighbor averaging
            for _ in range(2):
                Z = np.stack([np.array([(Z[k, i] + Z[k, adj[i]].sum()) / (1 + len(adj[i])) for i in range(N)]) for k in range(n_tr)])
            Z /= Z.std(axis=1, keepdims=True)
        st['Z'] = Z
    if mode == 'hetero':
        m = np.exp(0.5 * rng.standard_normal(N)); st['mult'] = m / np.sqrt(np.mean(m ** 2))
    return st

def draw(st, rng, tr, nodes):
    k = len(nodes); mode = st['mode']
    if mode == 'iid': return rng.standard_normal(k)
    if mode == 't3': return rng.standard_t(3, k) / np.sqrt(3.0)
    if mode in ('frozen', 'smooth'): return st['Z'][tr, nodes]
    if mode == 'hetero': return st['mult'][nodes] * rng.standard_normal(k)
    raise ValueError(mode)

# ---------------- runner ----------------
def run(n, field='lin', r=None, kind='log', noise='iid', gamma=1.0, dratio=1.0, eta=0.024,
        t0_mode='tarr', t0_frac=1.0, sigmas=None, n_mazes=40, n_trials=6, p_loop=0.08, seed=11):
    mrng = np.random.default_rng(seed + 1000 * n); rng = np.random.default_rng(seed + 7 + 1000 * n)
    S = len(sigmas); popt = np.zeros(S); lr = np.zeros(S); theory = np.zeros(S); cnt = 0; permaze = []
    for m in range(n_mazes):
        adj = make_maze(n, p_loop, mrng); N = n * n; src, rel = 0, N - 1
        dist = bfs(adj, src); d = int(dist[rel])
        if t0_mode == 'tarr':
            t0 = 1.1 * t_arr(Field(adj), rel) / gamma
        else:
            t0 = t0_frac * n * n / gamma
        if field == 'lin':
            F = LinField(adj, r, gamma); getu = lambda t: F.u(t)
        else:
            gA, gB = gamma * np.sqrt(dratio), gamma / np.sqrt(dratio)
            F = TwoSpecies(adj, r, gA, gB); getu = lambda t: F.advance(t)
        # route & theory (independent-pair law, eqn 16) on the noise-free field
        route = [rel]
        while route[-1] != src:
            i = route[-1]; route.append(min(adj[i], key=lambda j: dist[j]))
        terms = []; prev = None
        cache = {}
        T = S * n_trials; sig = np.repeat(sigmas, n_trials)
        st = make_noise(noise, N, adj, rng, T)
        pos = np.full(T, rel); prv = np.full(T, -1); steps = np.zeros(T, int); done = np.zeros(T, bool)
        k = 0; cap = 10 * n * n
        while (not done.all() and k < cap) or k < len(route):
            ph = sensed(getu(t0 + k), kind, eta)
            if k < len(route) - 1:
                i = route[k]; fw = [j for j in adj[i] if j != prev]
                if len(fw) >= 2:
                    corr = route[k + 1]
                    for wj in fw:
                        if wj != corr and dist[wj] != dist[corr]: terms.append(ph[corr] - ph[wj])
                prev = i
            for tr in np.nonzero(~done)[0]:
                i = pos[tr]; fw = [j for j in adj[i] if j != prv[tr]]
                if len(fw) == 0: nxt = prv[tr]
                elif len(fw) == 1: nxt = fw[0]
                else:
                    y = ph[fw] + sig[tr] * draw(st, rng, tr, fw); nxt = fw[int(np.argmax(y))]
                prv[tr] = i; pos[tr] = nxt; steps[tr] += 1
                if nxt == src: done[tr] = True
            k += 1
        steps[~done] = cap
        terms = np.array(terms)
        for si in range(S):
            s_ = steps[si * n_trials:(si + 1) * n_trials]
            popt[si] += np.sum(s_ == d); lr[si] += np.sum(s_ / d); permaze.append((m, si, int(np.sum(s_ == d)), len(s_)))
            theory[si] += np.prod(ndtr(terms / (np.sqrt(2) * sigmas[si]))) if len(terms) else 1.0
        cnt += n_trials
    popt /= cnt; lr /= cnt; theory /= n_mazes
    out = dict(n=n, field=field, r=r, kind=kind, noise=noise, gamma=gamma, dratio=dratio, eta=eta,
               t0_mode=t0_mode, t0_frac=t0_frac, sigmas=list(map(float, sigmas)),
               popt=popt.tolist(), lenratio=lr.tolist(), theory=theory.tolist(), permaze=permaze,
               maxdev=float(np.max(np.abs(popt - theory))))
    half = popt[0] / 2; ls = np.log(sigmas); j = np.nonzero(popt < half)[0]
    if len(j) and j[0] > 0:
        a = j[0]; f = (half - popt[a - 1]) / (popt[a] - popt[a - 1]); out['sig_half'] = float(np.exp(ls[a - 1] + f * (ls[a] - ls[a - 1])))
    return out
