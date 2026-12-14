"""2D continuum acid-base field on the digitized maze of Lagzi et al. (JACS 2010, Fig. S2)
and a skeleton network model of the same maze, for direct comparison."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl
from scipy import ndimage
from skimage.morphology import skeletonize
import networkx as nx
from pathlib import Path
DATA = Path(__file__).resolve().parents[2] / 'data'

PX_PER_CM = 38.0            # scale bar in Fig. S2 (38 px = 1 cm)
US, UB, KW = 0.063, -0.010, 1e-14

def load_mask(up=3):
    ch = np.load(DATA / 'lagzi_figS2_channel_mask.npy')
    m = np.kron(ch, np.ones((up, up), bool))
    m = ndimage.binary_opening(m, iterations=1)
    lab, n = ndimage.label(m); sz = ndimage.sum(m, lab, range(1, n + 1))
    m = lab == (1 + int(np.argmax(sz)))
    h_mm = 10.0 / PX_PER_CM / up
    return m, h_mm

def gel_mask(m, up=3):
    """Acid gel: leftmost columns of the lower-left exit box (rows 100-113, cols 11-15 at native res)."""
    g = np.zeros_like(m); g[100 * up:114 * up, 11 * up:15 * up] = True
    return g & m

def laplacian(m):
    idx = -np.ones(m.shape, int); P = np.argwhere(m); idx[m] = np.arange(len(P))
    rows, cols = [], []
    for dy, dx in ((1, 0), (-1, 0), (0, 1), (0, -1)):
        y2, x2 = P[:, 0] + dy, P[:, 1] + dx
        ok = (y2 >= 0) & (y2 < m.shape[0]) & (x2 >= 0) & (x2 < m.shape[1])
        ok[ok] &= m[y2[ok], x2[ok]]
        rows.append(np.nonzero(ok)[0]); cols.append(idx[y2[ok], x2[ok]])
    r = np.concatenate(rows); c = np.concatenate(cols)
    A = sp.csr_matrix((np.ones(len(r)), (r, c)), shape=(len(P), len(P)))
    L = sp.diags(np.asarray(A.sum(1)).ravel()) - A
    return L.tocsc(), idx, P

class Field2D:
    """w(x,t): fraction of the acid-base contrast. Unlimited acid: w=1 held on gel cells.
    Finite inventory: gel cells are a well-mixed reservoir of area Ag (cells) holding r * total base."""
    def __init__(self, m, gel, r=None, dt=20.0):
        L, idx, P = laplacian(m); self.idx, self.P, self.N = idx, P, len(P)
        self.g = gel[P[:, 0], P[:, 1]]; self.r = r; self.dt = dt
        if r is None:
            free = ~self.g; self.free = free
            Lff = L[free][:, free]; self.Lfg = L[free][:, self.g]
            self.solve = spl.factorized((sp.identity(free.sum()) + dt * Lff).tocsc())
            self.w = np.zeros(self.N); self.w[self.g] = 1.0
        else:
            # lump gel cells into one node with capacity C_g so that acid inventory = r * base inventory
            nb = (~self.g).sum(); Cg = r * nb * abs(UB) / US
            keep = ~self.g; K = keep.sum(); M = L[keep][:, keep].tolil()
            coup = -np.asarray(L[keep][:, self.g].sum(1)).ravel()     # links from free cells into gel
            Lr = sp.lil_matrix((K + 1, K + 1)); Lr[:K, :K] = M
            j = np.nonzero(coup)[0]
            for a in j:
                Lr[a, K] = -coup[a]; Lr[K, a] = -coup[a]
            Lr[K, K] = coup.sum()
            C = np.ones(K + 1); C[K] = Cg
            self.Cinv = sp.diags(1 / C); self.Lr = Lr.tocsc(); self.keep = keep
            self.solve = spl.factorized((sp.identity(K + 1) + dt * self.Cinv @ self.Lr).tocsc())
            # u-space: u = UB everywhere, US in gel. Work directly with u.
            self.v = np.full(K + 1, UB); self.v[K] = US
        self.t = 0.0
    def step(self):
        if self.r is None:
            wf = self.solve(self.w[self.free] - self.dt * (self.Lfg @ self.w[self.g]))
            self.w[self.free] = wf
        else:
            self.v = self.solve(self.v)
        self.t += self.dt
    def u(self):
        if self.r is None: return UB + (US - UB) * self.w
        out = np.empty(self.N); out[self.keep] = self.v[:-1]; out[self.g] = self.v[-1]; return out
    def grid(self, arr):
        G = np.full(self.idx.shape, np.nan); G[self.P[:, 0], self.P[:, 1]] = arr; return G

def pH_of(u):
    h = np.where(u >= 0, 0.5 * (u + np.sqrt(u * u + 4 * KW)), 2 * KW / (-u + np.sqrt(u * u + 4 * KW)))
    return -np.log10(h)

def skeleton_graph(m):
    sk = skeletonize(m); G = nx.Graph()
    P = np.argwhere(sk); S = set(map(tuple, P))
    for y, x in P:
        for dy in (-1, 0, 1):
            for dx in (-1, 0, 1):
                if (dy or dx) and (y + dy, x + dx) in S:
                    G.add_edge((y, x), (y + dy, x + dx), l=float(np.hypot(dy, dx)))
    return G, sk
