"""Explicit droplets in 2D continuum fields on random mazes vs the graph model on the same mazes:
acid-inventory dependence (design-map validation)."""
import sys, json, numpy as np
from chemomaze.graph_sim import make_maze, bfs
from chemomaze.robust import run as grun, sensed as gsensed
from chemomaze.continuum import Field2D, pH_of, US, UB
from chemomaze.droplet import simulate, Frames, fill_outside
from scipy import ndimage

PITCH, CH = 8, 6
def render(adj, n):
    H = n * PITCH; m = np.zeros((H, H), bool); cid = -np.ones((H, H), int)
    for i in range(n * n):
        r, c = divmod(i, n); y, x = r * PITCH + 1, c * PITCH + 1
        m[y:y + CH, x:x + CH] = True; cid[y:y + CH, x:x + CH] = i
        for j in adj[i]:
            r2, c2 = divmod(j, n)
            if r2 == r and c2 == c + 1: m[y:y + CH, x + CH:x + CH + 2] = True
            if c2 == c and r2 == r + 1: m[y + CH:y + CH + 2, x:x + CH] = True
    return m, cid

def sensed(u, kind):
    pH = pH_of(u)
    if kind == 'log': return -pH * np.log(10)
    return -np.log(1 + 10 ** (pH - float(kind[3:])))

def one(n, adj, r, kind, sigmas, ndrop=200, seed=0):
    m, cid = render(adj, n); N = n * n
    gel = cid == 0
    tau = PITCH ** 2                       # px-time per graph time unit (D=1 px^2/px-time)
    F = Field2D(m, gel, r, dt=0.25 * tau)
    t0 = n * n                             # release time in graph units (t0 = n^2 as in Section 6.6)
    frames = []; tmax = 12 * n * n
    while F.t / tau <= t0 + tmax + 1:
        F.step()
        if F.t / tau >= t0 - 0.25:
            S = F.grid(sensed(F.u(), kind)); S = fill_outside(np.nan_to_num(S, nan=-60), m); frames.append(S.astype(np.float32))
    fr = Frames(np.array(frames), 0.0, 0.25)
    dist = bfs(adj, 0); route = [N - 1]
    while route[-1] != 0: i = route[-1]; route.append(min(adj[i], key=lambda j: dist[j]))
    rs = set(route)
    centers = np.array([[(i // n) * PITCH + 1 + CH / 2 - 0.5, (i % n) * PITCH + 1 + CH / 2 - 0.5] for i in route])
    P = np.argwhere(m); dd = np.min(np.hypot(P[:, None, 0] - centers[None, :, 0], P[:, None, 1] - centers[None, :, 1]), 1)
    off = np.zeros_like(m); off[P[:, 0], P[:, 1]] = dd > 6.5
    goal = gel.copy()
    start = ((N - 1) // n * PITCH + 1 + CH / 2 - 0.5, (N - 1) % n * PITCH + 1 + CH / 2 - 0.5)
    out = []
    for k, sg in enumerate(sigmas):
        res = simulate(fr, m, start, sg, off, goal, n=ndrop, R=2.5, K=8, V0=PITCH * 1.0, dt=0.1, tmax=tmax, seed=seed * 100 + k)
        out.append(float(res['success'].mean()))
    return out

if __name__ == '__main__':
    n = 8; n_mazes = int(sys.argv[1]) if len(sys.argv) > 1 else 16
    R_list = [0.05, 0.1, 0.25, 0.5, 1.0, None]
    kinds = ['sat9', 'log']
    sig_drop = [0.003, 0.03]               # per-rim-sample noise (relative)
    res = {}
    mrng = np.random.default_rng(4321)
    mazes = [make_maze(n, 0.08, mrng) for _ in range(n_mazes)]
    for kind in kinds:
        for r in R_list:
            acc = np.zeros(len(sig_drop))
            for mi, adj in enumerate(mazes):
                acc += np.array(one(n, adj, r, kind, sig_drop, seed=mi))
            res[f'{kind}|{r}'] = (acc / n_mazes).tolist()
            print(kind, r, np.round(acc / n_mazes, 3), flush=True)
    json.dump(dict(n=n, n_mazes=n_mazes, R=[str(x) for x in R_list], sig_drop=sig_drop, res=res), open('dmap2d.json', 'w'))
