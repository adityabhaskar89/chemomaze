import numpy as np, json, sys, math
from collections import deque
from scipy.special import ndtr

US, UB, KW = 0.063, -0.010, 1e-14
GAMMA = 1.0
SIGMAS = np.logspace(-3, np.log10(0.5), 13)

def make_maze(n, p_loop, rng):
    N = n * n
    adj = [set() for _ in range(N)]
    seen = np.zeros(N, bool); stack = [0]; seen[0] = True
    def nbrs(i):
        r, c = divmod(i, n); out = []
        if r > 0: out.append(i - n)
        if r < n - 1: out.append(i + n)
        if c > 0: out.append(i - 1)
        if c < n - 1: out.append(i + 1)
        return out
    while stack:
        i = stack[-1]
        cand = [j for j in nbrs(i) if not seen[j]]
        if cand:
            j = cand[rng.integers(len(cand))]
            adj[i].add(j); adj[j].add(i); seen[j] = True; stack.append(j)
        else:
            stack.pop()
    for i in range(N):
        for j in nbrs(i):
            if j > i and j not in adj[i] and rng.random() < p_loop:
                adj[i].add(j); adj[j].add(i)
    return [sorted(a) for a in adj]

def bfs(adj, s):
    d = np.full(len(adj), -1); d[s] = 0; q = deque([s])
    while q:
        i = q.popleft()
        for j in adj[i]:
            if d[j] < 0: d[j] = d[i] + 1; q.append(j)
    return d

def pH_of(u):
    h = np.where(u >= 0, 0.5 * (u + np.sqrt(u * u + 4 * KW)),
                 2 * KW / (-u + np.sqrt(u * u + 4 * KW)))
    return -np.log10(h)

class Field:
    def __init__(self, adj):
        N = len(adj); L = np.zeros((N, N))
        for i, a in enumerate(adj):
            L[i, i] = len(a)
            for j in a: L[i, j] = -1
        LII = L[1:, 1:]
        lam, Q = np.linalg.eigh(LII)
        self.lam, self.Q = lam, Q
        self.c = Q.T @ np.ones(N - 1)
        self.N = N
    def w(self, t):
        out = np.ones(self.N)
        out[1:] = 1 - self.Q @ (np.exp(-GAMMA * self.lam * t) * self.c)
        return out
    def w_node(self, t, i):
        return 1 - self.Q[i - 1] @ (np.exp(-GAMMA * self.lam * t) * self.c)
    def phi(self, t):
        return -pH_of(UB + (US - UB) * self.w(t))

def t_arr(F, node):
    target = -UB / (US - UB)
    lo, hi = 0.0, 1.0
    while F.w_node(hi, node) < target: hi *= 2
    for _ in range(60):
        m = 0.5 * (lo + hi)
        if F.w_node(m, node) < target: lo = m
        else: hi = m
    return hi

def run_size(n, n_mazes=50, n_trials=6, p_loop=0.08, delta=0.1, sigmas=SIGMAS, seed=0, sat_pka=None):
    rng = np.random.default_rng(seed + 1000 * n)
    S = len(sigmas)
    res = dict(n=n, d=[], H=[], contrasts=[], popt=np.zeros(S), lenratio=np.zeros(S),
               theory=np.zeros(S), dec_err={}, dec_cnt={})
    cnt = 0
    for m in range(n_mazes):
        adj = make_maze(n, p_loop, rng)
        N = n * n; src, rel = 0, N - 1
        dist = bfs(adj, src); d = int(dist[rel])
        F = Field(adj)
        t0 = (1 + delta) * t_arr(F, rel)
        # shortest route via greedy descent on dist
        route = [rel]
        while route[-1] != src:
            i = route[-1]; route.append(min(adj[i], key=lambda j: dist[j]))
        # route-selection information and contrasts
        H = 0.0; prev = None; terms = []
        for k, i in enumerate(route[:-1]):
            fw = [j for j in adj[i] if j != prev]
            if len(fw) >= 2:
                H += math.log2(len(fw))
                ph = phi_fn(F, t0 + k, sat_pka)
                corr = route[k + 1]
                for wj in fw:
                    if wj == corr or dist[wj] == dist[corr]: continue
                    terms.append(ph[corr] - ph[wj])
            prev = i
        res['d'].append(d); res['H'].append(H); res['contrasts'] += terms
        terms = np.array(terms)
        for si, sg in enumerate(sigmas):
            res['theory'][si] += np.prod(ndtr(terms / (np.sqrt(2) * sg))) if len(terms) else 1.0
        # lockstep simulation of all sigma x trials
        T = S * n_trials
        sig = np.repeat(sigmas, n_trials)
        pos = np.full(T, rel); prv = np.full(T, -1); steps = np.zeros(T, int); done = np.zeros(T, bool)
        cap = 10 * n * n; k = 0
        while not done.all() and k < cap:
            ph = phi_fn(F, t0 + k, sat_pka)
            for tr in np.nonzero(~done)[0]:
                i = pos[tr]; fw = [j for j in adj[i] if j != prv[tr]]
                if len(fw) == 0: nxt = prv[tr]
                elif len(fw) == 1: nxt = fw[0]
                else:
                    y = ph[fw] + sig[tr] * rng.standard_normal(len(fw))
                    nxt = fw[int(np.argmax(y))]
                    dm = min(dist[j] for j in fw)
                    key = (len(fw), tr // n_trials)
                    res['dec_cnt'][key] = res['dec_cnt'].get(key, 0) + 1
                    if dist[nxt] != dm: res['dec_err'][key] = res['dec_err'].get(key, 0) + 1
                prv[tr] = i; pos[tr] = nxt; steps[tr] += 1
                if nxt == src: done[tr] = True
            k += 1
        for si in range(S):
            st = steps[si * n_trials:(si + 1) * n_trials]
            res['popt'][si] += np.sum(st == d); res['lenratio'][si] += np.sum(st / d)
        cnt += n_trials
        print(n, m, d, round(t0, 1), k, file=sys.stderr, flush=True)
    res['popt'] /= cnt; res['lenratio'] /= cnt; res['theory'] /= n_mazes
    # information per decision
    I = np.zeros(S)
    for si in range(S):
        tot = 0; acc = 0
        for (kk, s2), c in res['dec_cnt'].items():
            if s2 != si: continue
            p = res['dec_err'].get((kk, s2), 0) / c
            h = 0 if p in (0, 1) else -p * math.log2(p) - (1 - p) * math.log2(1 - p)
            Ik = math.log2(kk) - h - (p * math.log2(kk - 1) if p > 0 else 0)
            acc += c * Ik; tot += c
        I[si] = acc / tot if tot else np.nan
    out = dict(n=n, d=float(np.mean(res['d'])), H=float(np.mean(res['H'])),
               med_contrast=float(np.median(res['contrasts'])),
               p10_contrast=float(np.percentile(res['contrasts'], 10)),
               sigmas=list(sigmas), popt=list(res['popt']), lenratio=list(res['lenratio']),
               theory=list(res['theory']), info=list(I))
    lr = np.array(res['lenratio']); ls = np.log(sigmas)
    idx = np.nonzero(lr >= 1.25)[0]
    if len(idx) and idx[0] > 0:
        a = idx[0]; f = (1.25 - lr[a - 1]) / (lr[a] - lr[a - 1])
        out['sigma_star'] = float(np.exp(ls[a - 1] + f * (ls[a] - ls[a - 1])))
    return out

def phi_fn(F, t, sat_pka):
    w = F.w(t); pH = pH_of(UB + (US - UB) * w)
    if sat_pka is None: return -pH
    return -np.log10(1 + 10 ** (pH - sat_pka))

if __name__ == '__main__':
    n = int(sys.argv[1]); nm = int(sys.argv[2]) if len(sys.argv) > 2 else 50
    r = run_size(n, n_mazes=nm)
    json.dump(r, open(f'res_n{n}.json', 'w'))
    print(json.dumps({k: v for k, v in r.items() if k not in ('sigmas',)}, default=float))
