import argparse

from SBL import SBL_PPIN_simulation, SBL_PPIN_simulation_statistics
from SBL_PPIN_simulation import *
from SBL_PPIN_simulation_statistics import *

parser = argparse.ArgumentParser()

parser.add_argument("-b", "--base_dir", dest="base_dir", default="./")
parser.add_argument("-g", "--ppin_file", dest="ppin_file", required=True)
parser.add_argument("-s", "--sources_file", dest="sources_file", required=True)
parser.add_argument("-t", "--targets_file", dest="targets_file", required=True)
parser.add_argument("-p", "--pathways_dir", dest="pathways_dir", required=True)
parser.add_argument(
    "-r",
    "--restart_probabilities",
    nargs="+",
    type=float,
    dest="restart_probabilities",
    required=True,
)
parser.add_argument("-k", dest="k", nargs='+', type=int, required=True)

args = parser.parse_args()

simulation_inputs = [
    PPIN_simulation_input(
        args.ppin_file,
        args.sources_file,
        args.targets_file,
        args.pathways_dir,
        restart_probability,
    )
    for restart_probability in args.restart_probabilities
]
simulations = [
    PPIN_simulation(simulation_input, args.base_dir)
    for simulation_input in simulation_inputs
]

mss = PPIN_multiple_simulations_statistics(simulations)

for k in args.k:
    print('k =', k)
    last_len = 0
    for restart_probability in args.restart_probabilities:
        top_pairs = mss.k_top_pairs_for_r_up_to(k, restart_probability)
        # print(top_pairs)
        print('%.2f\t%d\t+%d' % (restart_probability, len(top_pairs), len(top_pairs) - last_len))
        last_len = len(top_pairs)
    print()
