"""Network (1D Fick-Jacobs) model on the skeleton of the same maze, and junction analysis."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl, networkx as nx
from scipy import ndimage
from .continuum import *

def prune(G, minlen=6):
    G = G.copy()
    for _ in range(5):
        ends = [v for v in G if G.degree(v) == 1]; removed = False
        for e in ends:
            path = [e]; cur = e; prev = None
            while True:
                nb = [x for x in G[cur] if x != prev]
                if len(nb) != 1 or G.degree(cur) > 2 and cur != e: break
                prev, cur = cur, nb[0]; path.append(cur)
                if G.degree(cur) != 2: break
            if G.degree(path[-1]) >= 3 and len(path) - 1 < minlen:
                G.remove_nodes_from(path[:-1]); removed = True
        if not removed: break
    return G

def contract_junctions(G):
    """Merge clusters of adjacent degree>=3 skeleton pixels into single junction labels."""
    J = [v for v in G if G.degree(v) >= 3]; H = G.subgraph(J)
    return [list(c) for c in nx.connected_components(H)]

class NetField:
    def __init__(self, G, m, gel, r=None, dt=20.0):
        dtm = ndimage.distance_transform_edt(m)
        self.nodes = list(G.nodes()); ix = {v: i for i, v in enumerate(self.nodes)}; N = len(self.nodes)
        wid = np.array([2 * dtm[v] for v in self.nodes])         # local channel width (cells)
        rows, cols, vals = [], [], []
        for a, b, d in G.edges(data=True):
            i, j = ix[a], ix[b]; k = 0.5 * (wid[i] + wid[j]) / d['l']
            rows += [i, j, i, j]; cols += [j, i, i, j]; vals += [-k, -k, k, k]
        L = sp.csr_matrix((vals, (rows, cols)), shape=(N, N)).tocsc()
        # capacity: area represented by each node = width * (half sum of incident edge lengths)
        lsum = np.zeros(N)
        for a, b, d in G.edges(data=True): lsum[ix[a]] += d['l'] / 2; lsum[ix[b]] += d['l'] / 2
        C = wid * lsum
        g = np.array([gel[v] for v in self.nodes]); self.g = g; self.ix = ix; self.r = r; self.dt = dt
        if r is None:
            f = ~g; self.f = f
            A = sp.diags(C[f]) + dt * L[f][:, f]
            self.solve = spl.factorized(A.tocsc()); self.Lfg = L[f][:, g]; self.Cf = C[f]
            self.w = np.zeros(N); self.w[g] = 1
        else:
            # gel nodes lumped: give them total capacity equal to r * base inventory
            Ctot_free = C[~g].sum(); Cg = r * Ctot_free * abs(UB) / US
            C = C.copy(); C[g] = Cg / g.sum()
            # strongly couple gel nodes to each other (well mixed)
            gi = np.nonzero(g)[0]
            extra = sp.lil_matrix((N, N))
            for a in gi[1:]:
                extra[a, gi[0]] -= 1e3; extra[gi[0], a] -= 1e3; extra[a, a] += 1e3; extra[gi[0], gi[0]] += 1e3
            L = (L + extra.tocsc()).tocsc()
            self.solve = spl.factorized((sp.diags(C) + dt * L).tocsc()); self.C = C
            self.v = np.full(N, UB); self.v[g] = US
        self.t = 0.0; self.N = N
    def step(self):
        if self.r is None:
            self.w[self.f] = self.solve(self.Cf * self.w[self.f] - self.dt * (self.Lfg @ self.w[self.g]))
        else:
            self.v = self.solve(self.C * self.v)
        self.t += self.dt
    def u(self):
        return UB + (US - UB) * self.w if self.r is None else self.v.copy()
