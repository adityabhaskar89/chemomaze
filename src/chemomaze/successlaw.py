"""Global sensitivity (Sobol first-order and total indices, Jansen estimators) of the shortest-route
success probability, using the independent-pair success law (eqn 16) on the graph field as surrogate."""
import numpy as np
from .graph_sim import make_maze, bfs
from .robust import LinField, sensed
from scipy.special import ndtr

MZ = {}
def mazes(n, k=8):
    if n not in MZ:
        rng = np.random.default_rng(77 + n); MZ[n] = []
        for _ in range(k):
            adj = make_maze(n, 0.08, rng); N = n * n; dist = bfs(adj, 0)
            route = [N - 1]
            while route[-1] != 0: i = route[-1]; route.append(min(adj[i], key=lambda j: dist[j]))
            jun = []; prev = None
            for kk in range(len(route) - 1):
                i = route[kk]; fw = [j for j in adj[i] if j != prev]
                if len(fw) >= 2:
                    corr = route[kk + 1]; wr = [w for w in fw if w != corr and dist[w] != dist[corr]]
                    if wr: jun.append((kk, corr, wr))
                prev = i
            MZ[n].append((adj, jun))
    return MZ[n]

def P_eq16(n, r, kind, eta, sigma, t0f):
    out = []
    for adj, jun in mazes(n):
        F = LinField(adj, r); t0 = t0f * n * n; terms = []
        for kk, corr, wr in jun:
            s = sensed(F.u(t0 + kk), kind, eta)
            terms += [s[corr] - s[w] for w in wr]
        out.append(np.prod(ndtr(np.array(terms) / (np.sqrt(2) * sigma))) if terms else 1.0)
    return float(np.mean(out))

