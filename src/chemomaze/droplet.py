"""Explicit Marangoni droplet in the 2D continuum field.
The droplet samples the sensed signal s = ln(protonated surfactant) at K points on its rim (radius R),
each with independent relative noise sigma, and moves at speed V0 along the noisy first moment of the
rim signal (the direction of the Marangoni force). Walls are impenetrable (sliding contact)."""
import numpy as np
from scipy import ndimage

def fill_outside(S, m):
    _, (iy, ix) = ndimage.distance_transform_edt(~m, return_indices=True)
    return S[iy, ix]

class Frames:
    """sensed-signal frames on the fine grid, sampled every dt_f seconds starting at t_start"""
    def __init__(self, frames, t_start, dt_f): self.F, self.t0, self.dt = frames, t_start, dt_f
    def at(self, t):
        k = (t - self.t0) / self.dt; k0 = np.clip(np.floor(k).astype(int), 0, len(self.F) - 2); a = np.clip(k - k0, 0, 1)
        return k0, a

def bilin(S, y, x):
    y0 = np.floor(y).astype(int); x0 = np.floor(x).astype(int); fy = y - y0; fx = x - x0
    y0 = np.clip(y0, 0, S.shape[0] - 2); x0 = np.clip(x0, 0, S.shape[1] - 2)
    return (S[y0, x0] * (1 - fy) * (1 - fx) + S[y0 + 1, x0] * fy * (1 - fx) + S[y0, x0 + 1] * (1 - fy) * fx + S[y0 + 1, x0 + 1] * fy * fx)

def simulate(fr, m, start, sigma, offroute, ingoal, n=400, R=7.0, K=8, V0=11.4, dt=0.05, tmax=200.0, seed=0, t_rel=0.0):
    """V0 in cells/s. Returns success (reached goal without entering off-route zone), arrival time, reached flag."""
    rng = np.random.default_rng(seed)
    th = 2 * np.pi * np.arange(K) / K; ny, nx = np.sin(th), np.cos(th)
    y = np.full(n, float(start[0])); x = np.full(n, float(start[1]))
    alive = np.ones(n, bool); clean = np.ones(n, bool); tarr = np.full(n, np.nan)
    t = 0.0
    while t < tmax and alive.any():
        k0, a = fr.at(t_rel + t)
        S = fr.F[k0] * (1 - a) + fr.F[k0 + 1] * a
        idx = np.nonzero(alive)[0]
        yy = y[idx, None] + R * ny[None]; xx = x[idx, None] + R * nx[None]
        s = bilin(S, yy, xx) + sigma[idx, None] * rng.standard_normal((len(idx), K)) if np.ndim(sigma) else bilin(S, yy, xx) + sigma * rng.standard_normal((len(idx), K))
        Fy = (s * ny).sum(1); Fx = (s * nx).sum(1); nrm = np.hypot(Fy, Fx) + 1e-30
        dy = V0 * dt * Fy / nrm; dx = V0 * dt * Fx / nrm
        y1 = y[idx] + dy; x1 = x[idx] + dx
        ok = m[np.clip(np.round(y1).astype(int), 0, m.shape[0] - 1), np.clip(np.round(x1).astype(int), 0, m.shape[1] - 1)]
        # sliding: try axis-wise moves for blocked ones
        yb = y[idx] + dy; xb = x[idx]
        oky = m[np.clip(np.round(yb).astype(int), 0, m.shape[0] - 1), np.clip(np.round(xb).astype(int), 0, m.shape[1] - 1)]
        xc = x[idx] + dx; yc = y[idx]
        okx = m[np.clip(np.round(yc).astype(int), 0, m.shape[0] - 1), np.clip(np.round(xc).astype(int), 0, m.shape[1] - 1)]
        ny_ = np.where(ok, y1, np.where(oky, yb, y[idx])); nx_ = np.where(ok, x1, np.where(okx & ~oky, xc, x[idx]))
        y[idx] = ny_; x[idx] = nx_
        iy = np.round(y[idx]).astype(int); ix_ = np.round(x[idx]).astype(int)
        clean[idx] &= ~offroute[iy, ix_]
        g = ingoal[iy, ix_]
        tarr[idx[g]] = t + dt; alive[idx[g]] = False
        t += dt
    reached = ~np.isnan(tarr)
    return dict(success=reached & clean, reached=reached, tarr=tarr)
