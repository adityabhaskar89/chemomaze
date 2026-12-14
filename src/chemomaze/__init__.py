"""chemomaze: information-theoretic analysis of maze solving by chemotactic droplets.

Modules
-------
graph_sim   main sweep on random maze graphs (unlimited acid, logarithmic sensor)
finite      finite acid inventory with kinetic, saturating and logarithmic transducers
robust      generalized runner: inventory, pKa, kinetic gain, transport, unequal diffusivities, noise models
continuum   2D continuum acid-base field on a pixel maze (digitized Lagzi et al. maze included)
network     skeleton network (Fick-Jacobs) model of the same maze
droplet     explicit Marangoni droplet moving in a 2D field
successlaw  independent-pair success law (eqn 16) evaluated on graph fields
design      inventory ratio, surface-tension isotherm and success prediction for experiments
"""
__version__ = '1.0.0'
