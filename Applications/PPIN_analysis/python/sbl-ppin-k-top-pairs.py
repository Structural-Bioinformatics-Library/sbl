from SBL import SBL_PPIN_simulation, SBL_PPIN_simulation_statistics
from SBL_PPIN_simulation import *
from SBL_PPIN_simulation_statistics import *

restart_probabilities = [0, 0.01] + [float(i) / 100 for i in range(5, 55, 5)]
simulation_inputs = [
    PPIN_simulation_input('../demos/data/MINT.in', '../demos/data/proteins-sources-ucancer-top-320-entries.in', '../demos/data/proteins-targets-apoptosis-103-entries-fixed.in', '../demos/data/pathways', restart_probability)
    for restart_probability in restart_probabilities
]
simulations = [
    PPIN_simulation(simulation_input, '../demos/Updated_MINT_experiments')
    for simulation_input in simulation_inputs
]

mss = PPIN_multiple_simulations_statistics(simulations)

last_len = 0
for restart_probability in restart_probabilities:
    top_pairs = mss.k_top_pairs_for_r_up_to(5, restart_probability)
    #print(top_pairs)
    print(restart_probability, len(top_pairs), '+%d'%(len(top_pairs) - last_len))
    last_len = len(top_pairs)
