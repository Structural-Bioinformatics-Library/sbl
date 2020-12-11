from SBL import SBL_PPIN_simulation, SBL_PPIN_simulation_statistics
from SBL_PPIN_simulation import *
from SBL_PPIN_simulation_statistics import *

restart_probabilities = [float(i) / 100 for i in range(5, 50, 5)]
simulation_inputs = [
    PPIN_simulation_input('../demos/data/MINT.in', '../demos/data/proteins-sources-ucancer-top-320-entries.in', '../demos/data/proteins-targets-apoptosis-103-entries-fixed.in', '../demos/data/pathways', restart_probability)
    for restart_probability in restart_probabilities
]
simulations = [
    PPIN_simulation(simulation_input, '../demos/Updated_MINT_experiments')
    for simulation_input in simulation_inputs
]

mss = PPIN_multiple_simulations_statistics(simulations)

for restart_probability in restart_probabilities:
    print(restart_probability, len(mss.k_top_pairs_for_r_up_to(36, restart_probability)))