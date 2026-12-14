# chemomaze

Simulation code for *Acid inventory, surfactant pKa and deprotonation kinetics set the navigational capacity of chemotactic droplets: an information-theoretic analysis of maze solving* (A. Kushagra and A. Bhaskar, RSC Advances, submitted).

The package reproduces every simulation, table and figure in the article and its electronic supplementary information (ESI). All random generators are seeded.

## Install

```bash
pip install -e .            # Python >= 3.9; numpy, scipy, matplotlib, networkx, scikit-image
pytest -q tests             # 7 quick checks (< 5 s)
```

## Package (`src/chemomaze`)

| module | content |
|---|---|
| `graph_sim` | main sweep on random maze graphs, unlimited acid, logarithmic sensor (Sections 6.1-6.5, Table 2) |
| `finite` | finite acid inventory with kinetic, saturating and logarithmic transducers (Section 6.6) |
| `robust` | generalized runner: inventory, pKa, kinetic gain, transport number, unequal ion diffusivities, five noise models (Sections 6.7-6.8) |
| `continuum` | 2D continuum acid-base field on a pixel maze, including the maze digitized from Lagzi et al. (Section 6.9) |
| `network` | skeleton (Fick-Jacobs) network model of the same maze |
| `droplet` | explicit Marangoni droplet that samples the field on its rim and moves along the noisy force |
| `successlaw` | independent-pair success law, eqn (16), on graph fields |
| `design` | acid-to-base inventory ratio, Szyszkowski isotherm of HDA and success prediction |

Example:

```python
from chemomaze.design import inventory_ratio, predict_success
r = inventory_ratio(V_base_uL=220, pH_base=12.0, V_gel_uL=10, c_acid_mM=63)   # 0.29
predict_success(r, sigma_r=4.6e-3, pKa=9)                                    # shortest-route probability
```

## Studies (`studies/`, run from that folder; outputs are written to the working folder)

| script | article item | runtime (2 cores) |
|---|---|---|
| `python -m chemomaze.graph_sim <n>` | Table 2, Figs 3-4 | minutes per n |
| `drive2.py`, `fig6.py` | Section 6.6, Fig. 6 | ~20 min |
| `drive3.py`, `fig7.py` | Section 6.7, Fig. 7 | ~1 h |
| `drive4.py`, `fig8.py`, `fig_s1.py` | Section 6.8, Fig. 8, Tables S2-S3, Fig. S1 | ~1.5 h |
| `sobol.py eq 10`, `sobol.py kin 10` | Section 6.10, Fig. 10b, Table S6 | ~2 min each |
| `analyze_s2.py`, `decisions.py`, `agree.py`, `speeds.py`, `converge.py` | Section 6.9, Fig. 9a-c, Tables S4-S5 | ~2 min |
| `run_drop_s2.py`, `drop_theory.py` | Fig. 9d | ~10 min |
| `dmap2d.py 16`, `gmap8.py` | Fig. 10a | ~20 min |
| `fig9.py`, `fig10.py`, `figS2.py` | Figs 9, 10 and S2 | seconds |

`data/` holds the results used in the article (`*.json`), the channel mask digitized from Fig. S2 of Lagzi et al. (`lagzi_figS2_channel_mask.npy`), the digitized droplet tracks and the digitized surface-tension isotherm (Fig. S3 of the same work). To redraw figures from the archived results, copy `data/*.json` into `studies/` first.

`notebooks/reproduce_figures.ipynb` runs the quick studies and redraws the figures.

Note: `res_n*.json` come from an independent re-implementation of the main sweep and reproduce Table 2 within the stated sampling error.

## Design calculator

`designer/droplet_maze_designer.html` is a stand-alone page (open it in any browser, no installation) that computes the acid-to-base inventory ratio of a planned experiment and reads the predicted shortest-route probability from the design map of Section 6.8.

## License and citation

MIT license. Please cite the article and the archived release (see `CITATION.cff`).
