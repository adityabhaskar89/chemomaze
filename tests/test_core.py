import numpy as np
from chemomaze.graph_sim import make_maze, bfs, pH_of, US, UB
from chemomaze.robust import LinField, sensed
from chemomaze.design import inventory_ratio, gel_volume_for, surface_pressure, predict_success
from chemomaze.continuum import load_mask, gel_mask, Field2D

def test_pH_limits():
    assert abs(pH_of(np.array([0.1]))[0] - 1.0) < 1e-6
    assert abs(pH_of(np.array([-0.01]))[0] - 12.0) < 1e-6
    assert abs(pH_of(np.array([0.0]))[0] - 7.0) < 1e-6

def test_maze_is_spanning_and_connected():
    adj = make_maze(8, 0.0, np.random.default_rng(0))
    assert sum(len(a) for a in adj) // 2 == 63          # perfect maze: N-1 edges
    assert (bfs(adj, 0) >= 0).all()

def test_finite_inventory_conserves_charge():
    adj = make_maze(6, 0.08, np.random.default_rng(1)); r = 0.3
    F = LinField(adj, r); Vg = r * 35 * abs(UB) / US
    tot = lambda u: u[0] * Vg + u[1:].sum()
    assert abs(tot(F.u(0.0)) - tot(F.u(50.0))) < 1e-9

def test_inventory_ratio_round_trip():
    r = inventory_ratio(220, 12.0, 10, c_acid_mM=63.0)
    assert abs(gel_volume_for(r, 220, 12.0, 63.0) - 10) < 1e-9
    assert 0.2 < r < 0.35

def test_isotherm_monotone_and_saturating():
    p = surface_pressure([0.1, 0.5, 1.0, 2.0])
    assert np.all(np.diff(p) > 0) and (p[3] - p[2]) < (p[1] - p[0])

def test_success_law_bounds_and_noise_order():
    lo = predict_success(0.25, 1e-4, pKa=9, n=6); hi = predict_success(0.25, 1e-1, pKa=9, n=6)
    assert 0 <= hi <= lo <= 1

def test_continuum_field_monotone_in_time():
    m, h = load_mask(2); g = gel_mask(m, 2); F = Field2D(m, g, None, dt=20.0)
    w1 = F.w.copy(); [F.step() for _ in range(20)]
    assert np.all(F.w >= w1 - 1e-12) and F.w.max() <= 1 + 1e-12
