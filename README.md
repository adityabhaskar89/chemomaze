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
| `fig1_schematic.py` | Fig. 1 (schematic) | seconds |
| `python -m chemomaze.graph_sim <n>` | Table 2, Figs 4-5 | minutes per n |
| `fig2_fig5.py` | Figs 2 and 5 | seconds |
| `fig3_redraw.py` | Fig. 3, the example maze, pH field, route and trajectory (`data/fig3_digitized_maze.json`) | seconds |
| `fig4_redraw.py` | Fig. 4, redrawn from the digitized curves of the original runs (`data/fig4_*`) | seconds |
| `fig6_redraw.py` | Fig. 6, release-time dependence (`data/fig6_digitized.json`) | seconds |
| `drive6.py eq` / `drive6.py kin` | Fig. 12(a,b): success over inventory ratio and noise, 120 mazes per cell (`data/res6_*.json`) | about 1 min each |
| `fig12_stats.py` | Fig. 12(c,d): maze-level bootstrap of the optimum and parity of eqn (16) (`data/fig12_summary.json`) | seconds |
| `fig12.py` | Fig. 12 | seconds |
| `junction_stats.py` | Section 6.12 and Table 5: junction statistics of other reported experiments and the three-path test (`data/junction_stats.json`) | seconds |
| `drive2.py`, `fig7.py` | Section 6.6, Fig. 7 | ~20 min |
| `drive3.py`, `fig8.py` | Section 6.7, Fig. 8 | ~1 h |
| `drive4.py`, `fig9.py`, `fig_s1.py` | Section 6.8, Fig. 9, Tables S2-S3, Fig. S1 | ~1.5 h |
| `drive5.py eq`, `drive5.py kin` | maze-level replication of the design map, Tables S8-S9 | ~2 min |
| `analyze_s2.py`, `decisions.py`, `agree.py`, `speeds.py`, `converge.py` | Section 6.9, Fig. 10a-c, Tables S4-S5 | ~2 min |
| `run_drop_s2.py`, `drop_theory.py`, `fig10.py` | Fig. 10 | ~10 min |
| `dmap2d.py 16`, `gmap8.py`, `sobol.py eq 10`, `sobol.py kin 10`, `fig11.py` | Section 6.10, Fig. 11, Table S6 | ~25 min |
| `figS2.py` | Fig. S2 | seconds |

`data/` holds the results used in the article (`*.json`), the channel mask digitized from Fig. S2 of Lagzi et al. (`lagzi_figS2_channel_mask.npy`), the digitized droplet tracks and the digitized surface-tension isotherm (Fig. S3 of the same work). To redraw figures from the archived results, copy `data/*.json` into `studies/` first.

`notebooks/reproduce_figures.ipynb` runs the quick studies and redraws the figures.

Note: `res_n*.json` come from an independent re-implementation of the main sweep and reproduce Table 2 within the stated sampling error.

## Interactive droplet maze designer

`index.html` (also `designer/droplet_maze_designer.html`) is a single self-contained page: open it in any browser, no installation. Set the KOH fill, the acid gel, the surfactant (pKa or deprotonation kinetics) and the sensing noise; the page shows the acid-to-base inventory ratio, the predicted shortest-route probability from the design map of Section 6.8, and animates a droplet crossing a random maze in the resulting pH field. With GitHub Pages enabled on this repository it is served at the repository's Pages address.

## License and citation

MIT license. Please cite the article and the archived release (see `CITATION.cff`).
