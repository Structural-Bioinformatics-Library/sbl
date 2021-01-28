# os dependent
import os
import multiprocessing

from SBL_Genetrank_simulation import Genetrank_simulation_input, Genetrank_simulation
from SBL_Genetrank_simulation_statistics import Genetrank_simulation_visualizations

from itertools import product

from enum import Enum

class Genetrank_application_steps(Enum):
    GENERATE_MARKOV_CHAINS=1
    CALCULATE_HIT_PROBABILITIES=2
    CALCULATE_SCORES=3
    GENERATE_RESULTS_TABLES=4
    GENERATE_GENE_SCATTER_PLOTS=5

##\sbl_add_package_main_class{Genetrank,SBL::SBL_PPIN_application::PPIN_application,
##                            Execution of simulations from inputs + generation of visualizations,
##                            Execution of simulations parametrized by inputs (PPIN\, set of experimental genes\, set of pathway genes\, set of pathway interactions\, set of restart probabilities) and generation of the relevant visualizations for those simulations
##}
class Genetrank_application:

    ## \name Constructions
    ## @{

    ## Default constructor
    def __init__(self, output_directory, directions=['XP', 'PX'], steps=[1, 2, 3, 4], logFC_logCPM_file=None, validated_sources=None):
        self.output_directory = output_directory
        if not os.path.exists(self.output_directory):
            cmd = 'mkdir -p %s' % output_directory
            print('Creating Application output directory (cmd = %s)' % cmd)
            os.system(cmd)
        self.directions = directions
        self.steps = [Genetrank_application_steps(step_number) for step_number in steps]

        self.ppin_file_paths = []
        self.sources_file_paths = []
        self.targets_file_paths = []
        self.pathways_dir_paths = []
        self.restart_probabilities = []

        self.logFC_logCPM_file = logFC_logCPM_file

        self.validated_sources = validated_sources

        self.inputs = []
        self.simulations = []

        self.processes = []

    ## @}
    ## \name Simulation Inputs
    ## @{

    ## Function to add a PPIN file to inputs
    def add_ppin_file(self, ppin_file_path):
        assert os.path.exists(ppin_file_path), 'File not found %s' % ppin_file_path
        self.ppin_file_paths.append(ppin_file_path)

    ## Function to add a sources file to inputs
    def add_sources_file(self, sources_file_path):
        assert os.path.exists(sources_file_path), 'File not found %s' % sources_file_path
        self.sources_file_paths.append(sources_file_path)

    ## Function to add a targets file to inputs
    def add_targets_file(self, targets_file_path):
        assert os.path.exists(targets_file_path), 'File not found %s' % targets_file_path
        self.targets_file_paths.append(targets_file_path)

    ## Function to add a pathways directory to inputs
    def add_pathways_dir(self, pathways_dir_path):
        assert os.path.exists(pathways_dir_path), 'File not found %s' % pathways_dir_path
        self.pathways_dir_paths.append(pathways_dir_path)

    ## Function to add a restart probability to inputs
    def add_restart_probability(self, restart_probability):
        assert restart_probability >= 0 and restart_probability < 1, 'Restart probability must be in the range [0, 1['
        self.restart_probabilities.append(restart_probability)

    ## The cross product of all input elements converted into SBL::SBL_PPIN_simulation::PPIN_simulation_input
    def generate_inputs(self):
        self.inputs = [Genetrank_simulation_input(ppin, sources, targets, pathways, r) for ppin, sources, targets, pathways, r in product(self.ppin_file_paths, self.sources_file_paths, self.targets_file_paths, self.pathways_dir_paths, self.restart_probabilities)]

    ## @}
    ## \name Simulation
    ## @{

    ## From the set of SBL::SBL_PPIN_simulation::PPIN_simulation_inputs generates the set of SBL::SBL_PPIN_simulation::PPIN_simulation
    def instantiate_simulations(self):
        self.simulations = [Genetrank_simulation(simulation_input, self.output_directory) for simulation_input in self.inputs]

    def generate_markov_chains_for_direction(self, direction):
        for simulation in self.simulations:
            # simulation.generate_markov_chains_for_direction(direction)
            p = multiprocessing.Process(target=simulation.generate_markov_chains_for_direction, args=(direction,))
            p.start()
            self.processes.append(p)
        for process in self.processes:
            process.join()
        self.processes = []

    ## Runs the first step of the simulations: Generating the markov chains for each source + normalization
    def generate_markov_chains(self):
        for direction in self.directions:
            self.generate_markov_chains_for_direction(direction)

    def calculate_hit_probabilities_for_direction(self, direction):
        for simulation in self.simulations:
            # simulation.calculate_hit_probabilities_for_direction(direction)
            p = multiprocessing.Process(target=simulation.calculate_hit_probabilities_for_direction, args=(direction,))
            p.start()
            self.processes.append(p)
        for process in self.processes:
            process.join()
        self.processes = []

    ## Runs the second step of the simulations: Calculating the hit probabilities for the markov chains generated in step 1
    def calculate_hit_probabilities(self):
        for direction in self.directions:
            self.calculate_hit_probabilities_for_direction(direction)

    ## Runs the third and final step of the simulations: Calculating the scores from the hit probabilities and centrality
    def calculate_scores(self):
        for simulation in self.simulations:
            # simulation.calculate_scores_for_direction(direction)
            p = multiprocessing.Process(target=simulation.calculate_scores)
            p.start()
            self.processes.append(p)
        for process in self.processes:
            process.join()
        self.processes = []

    ## Runs all the simulations in their entirety
    def run_simulations(self):
        self.generate_inputs()
        self.instantiate_simulations()

        if Genetrank_application_steps.GENERATE_MARKOV_CHAINS in self.steps:
            self.generate_markov_chains()
        if Genetrank_application_steps.CALCULATE_HIT_PROBABILITIES in self.steps:
            self.calculate_hit_probabilities()
        if Genetrank_application_steps.CALCULATE_SCORES in self.steps:
            self.calculate_scores()
        if Genetrank_application_steps.GENERATE_RESULTS_TABLES in self.steps:
            self.generate_results_tables()
        if Genetrank_application_steps.GENERATE_GENE_SCATTER_PLOTS in self.steps:
            self.generate_gene_score_radar_scatter_plots()
            self.generate_gene_ratio_radar_scatter_plots()

    ## Returns one of the simulations from the PPIN, sources, and targets files, the pathways directory, and restart probability
    def get_simulation(self, ppin_file_path, sources_file_path, targets_file_path, pathways_dir_path, restart_probability):
        simulation_input = Genetrank_simulation_input(
            ppin_file_path,
            sources_file_path,
            targets_file_path,
            pathways_dir_path,
            restart_probability
        )

        if simulation_input not in self.inputs:
            raise KeyError

        # Here we can return a new instance of PPIN_simulation
        # because the simulation doesn't depend on internal state
        # since all the important files are saved to disk, or created from
        # the files saved to disk
        return Genetrank_simulation(simulation_input, output_path=self.output_directory)

    ## Returns the results from a specific simulation
    def get_simulation_results(self, ppin_file_path, sources_file_path, targets_file_path, pathways_dir_path, restart_probability):
        return self.get_simulation(ppin_file_path, sources_file_path, targets_file_path, pathways_dir_path, restart_probability).results
    
    def generate_results_tables(self):
        for simulation in self.simulations:
            # simulation.results.generate_results_table('pairwise_scores.csv', self.logFC_logCPM_file)
            p = multiprocessing.Process(target=simulation.results.generate_results_table, args=('pairwise_scores.csv', self.logFC_logCPM_file,))
            p.start()
        p.join()

    ## @}
    ## \name Visualizations
    ## @{

    ## Generates the gene score radar scatter plot
    def generate_gene_score_radar_scatter_plots(self):
        for simulation in self.simulations:
            simulation_visualizations = Genetrank_simulation_visualizations(simulation)
            simulation_visualizations.generate_gene_score_radar_scatter_plot(self.logFC_logCPM_file, genes_to_save=self.validated_sources)
    
    def generate_gene_ratio_radar_scatter_plots(self):
        for simulation in self.simulations:
            simulation_visualizations = Genetrank_simulation_visualizations(simulation)
            simulation_visualizations.generate_gene_ratio_radar_scatter_plot(self.logFC_logCPM_file, genes_to_save=self.validated_sources)
    
    ## @}