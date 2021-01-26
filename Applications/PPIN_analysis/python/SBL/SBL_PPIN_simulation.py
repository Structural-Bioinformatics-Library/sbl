import os
import glob
import shutil
from pathlib import Path

import numpy as np

import pandas as pd

from SBL_PPIN_gene_to_protein import PPIN_GeneProteinTranslator

##\sbl_add_package_main_class{PPIN_analysis,SBL::SBL_PPIN_simulation::PPIN_simulation_input,
##                            Class that represents an input set for a simulation,
##                            Class that represents a set (PPIN\, source proteins\, target proteins\, pathways\, restart probability) that will be used as the input for a simulation
##}
class PPIN_simulation_input:

    ## \name Constructions
    ## @{

    ## Default constructors
    def __init__(self, ppin_file_path, sources_file_path, targets_file_path, pathways_dir_path, restart_probability):
        # Validate the file paths for PPIN, Sources and Targets.
        if os.path.isfile(ppin_file_path):
            self.ppin_file_path = ppin_file_path
        else:
            raise ValueError

        if os.path.isfile(sources_file_path):
            self.sources_file_path = sources_file_path
        else:
            raise ValueError

        if os.path.isfile(targets_file_path):
            self.targets_file_path = targets_file_path
        else:
            raise ValueError

        self.restart_probability = restart_probability

        if os.path.isdir(pathways_dir_path):
            self.pathways_dir_path = pathways_dir_path
        else:
            raise ValueError

    ## @}
    ## \name Getters
    ## @{

    ## Constructs the output directory for a given direction from the file names and restart probability
    def get_iodir_for_direction(self, direction):
        if direction == 'XP':
            sources_file_name = self.get_sources_file_name()
            targets_file_name = self.get_targets_file_name()
        elif direction == 'PX':
            targets_file_name = self.get_sources_file_name()
            sources_file_name = self.get_targets_file_name()
        else:
            raise ValueError

        return 'r%.2f/%s_%s_%s_r%.2f' % \
        (self.restart_probability,
        self.get_ppin_file_name(),
        sources_file_name,
        targets_file_name,
        self.restart_probability)

    def get_ppin_file_name(self):
        return Path(self.ppin_file_path).resolve().stem

    def get_ppin_proteins(self):
        ppin_proteins = set()
        for line in open(self.ppin_file_path):
            ppin_proteins.update(map(lambda s: s.strip(), line.split('\t')))
        return ppin_proteins

    def get_sources(self):
        return set(source.strip() for source in open(self.sources_file_path))
    
    def get_effective_sources(self):
        return self.get_sources().intersection(self.get_ppin_proteins())

    def get_sources_file_name(self):
        return Path(self.sources_file_path).resolve().stem

    def get_targets(self):
        return set(source.strip() for source in open(self.targets_file_path))
    
    def get_effective_targets(self):
        return self.get_targets().intersection(self.get_ppin_proteins())

    def get_targets_file_name(self):
        return Path(self.targets_file_path).resolve().stem

    ## @}
    ## \name Comparations
    ## @{

    ## Equality comparator, checks if the file names and restart probability are the exact same between two inputs
    def __eq__(self, other):
        return (self.ppin_file_path == other.ppin_file_path)\
            and (self.sources_file_path == other.sources_file_path)\
            and (self.targets_file_path == other.targets_file_path)\
            and (self.pathways_dir_path == other.pathways_dir_path)\
            and (self.restart_probability == other.restart_probability)

    ## @}

##\sbl_add_package_main_class{PPIN_analysis,SBL::SBL_PPIN_simulation::PPIN_simulation_result,
##                            Class that gives an interface for getting the results of a simulation,
##                            Class that gives an interface for getting the results of a simulation\, which are saved as files\, in the form of Pandas DataFrames for easy manipulation.
##}
class PPIN_simulation_result:

    ## \name Constructions
    ## @{

    ## Default constructor
    def __init__(self, basedir, simulation_input):
        self.simulation_input = simulation_input
        self.output_directories = {
            'XP': basedir + '/' + self.simulation_input.get_iodir_for_direction('XP'),
            'PX': basedir + '/' + self.simulation_input.get_iodir_for_direction('PX')
            }
        self.hit_probabilities = None
        self.hit_scores = None

    ## @}
    ## \name Internal Methods
    ## @{

    ## Gets the relation from protein name to idx (used internally in the Markov Chains) for one direction
    def get_protein_name_to_id_translation_for_direction(self, direction):
        assert direction in ['XP', 'PX'], 'Invalid direction %s'%direction
        translation_map = pd.read_csv(
            self.output_directories[direction] + '/map_protein_name_idx.txt',
            sep='\t',
            names=['Protein', 'idx']
        )

        return translation_map

    ## Gets the relation from protein name to idx (used internally in the Markov Chains) for both directions
    def get_protein_name_to_id_translations(self):
        st_map = self.get_protein_name_to_id_translation_for_direction('XP')
        ts_map = self.get_protein_name_to_id_translation_for_direction('PX')

        return pd.merge(st_map, ts_map, on='Protein', suffixes=['_XP', '_PX'])

    ## @}
    ## \name Hit Probabilities
    ## @{

    ## Gets the hit probabilities calculated by a simulation in a given direction
    def get_hit_probabilities_for_direction(self, direction):
        assert direction in ['XP', 'PX'], 'Invalid direction %s'%direction

        if direction == 'XP':
            column1 = 'Source_ID'
            column2 = 'Target_ID'
        else:
            column1 = 'Target_ID'
            column2 = 'Source_ID'

        protein_name_to_id = self.get_protein_name_to_id_translation_for_direction(direction)

        hit_probabilities = pd.read_csv(
            self.output_directories[direction] + '/hit-vectors.txt',
            sep='\t',
            names=[column1, column2, 'Hit Probability']
            )
        hit_probabilities = hit_probabilities.merge(
            protein_name_to_id[['Protein', 'idx']],
            left_on='Source_ID',
            right_on='idx')
        hit_probabilities['Source'] = hit_probabilities['Protein']
        hit_probabilities = hit_probabilities.drop(['Source_ID', 'Protein', 'idx'], axis=1)
        hit_probabilities = hit_probabilities.merge(
            protein_name_to_id[['Protein', 'idx']],
            left_on='Target_ID',
            right_on='idx'
        )
        hit_probabilities['Target'] = hit_probabilities['Protein']
        hit_probabilities = hit_probabilities.drop(['Target_ID', 'Protein', 'idx'], axis=1)

        return hit_probabilities[['Source', 'Target', 'Hit Probability']]

    ## Gets the hit probabilities calculated by a simulation in both directions
    def get_hit_probabilities(self):
        st_hit_probabilities = self.get_hit_probabilities_for_direction('XP')
        ts_hit_probabilities = self.get_hit_probabilities_for_direction('PX')

        hit_probabilities = pd.merge(
            st_hit_probabilities, ts_hit_probabilities,
            on=['Source', 'Target'],
            how='outer', # IMPORTANT!: In cases where sources and targets share
                         # a protein, there will be pairs that are only present
                         # in one direction, which will result in pairs with
                         # one of the hit probabilities being NaN!
            suffixes=['_XP', '_PX']
        )

        return hit_probabilities

    ## @}
    ## \name Normalization
    ## @{

    ## Normalizations calculated by the simulation in a given direction
    def get_normalization_values_for_direction(self, direction):
        assert direction in ['XP', 'PX'], 'Invalid direction %s'%direction

        protein_name_to_id = self.get_protein_name_to_id_translation_for_direction(direction)

        normalization = pd.read_csv(
            self.output_directories[direction] + '/normalization-distribution.txt',
            sep='\t',
            names=['Target_ID', 'Centrality']
        )
        normalization = normalization.merge(
            protein_name_to_id[['Protein', 'idx']],
            left_on='Target_ID',
            right_on='idx'
        )
        normalization['Target'] = normalization['Protein']
        normalization = normalization.drop(['Target_ID', 'Protein', 'idx'], axis=1)
        normalization.set_index('Target')

        return normalization

    ## Normalizations calculated by the simulation in both directions
    def get_normalization_values(self):
        st_normalization = self.get_normalization_values_for_direction('XP')
        ts_normalization = self.get_normalization_values_for_direction('PX')

        normalization = pd.merge(
            st_normalization, ts_normalization,
            on='Target',
            how='outer',
            suffixes=['_XP', '_PX']
        ).set_index('Target')

        return normalization

    ## @}
    ## \name Scores
    ## @{

    ## Scores calculated from the hit probabilities and normalization values for a given direction
    def get_scores_for_direction(self, direction):
        # Maybe this should be in the results
        assert direction in ['XP', 'PX'], 'Invalid direction: %s' % direction

        if direction == 'XP':
            target_column = 'Target'
        else:
            target_column = 'Source'

        pairwise_hit_probabilities = self.get_hit_probabilities_for_direction(direction)
        normalization_values = self.get_normalization_values_for_direction(direction)

        normalization_values = normalization_values.rename(columns={'Target': target_column})
        pairwise_scores = pd.merge(
            pairwise_hit_probabilities, normalization_values,
            left_on=target_column,
            right_on=target_column
            )
        pairwise_scores['Score'] = pairwise_scores['Hit Probability'] / pairwise_scores['Centrality']

        return pairwise_scores.drop(['Hit Probability', 'Centrality'], axis=1)

    ## Scores calculated from the hit probabilities and normalization values for a both directions
    def get_scores(self):
        # Calculate for XP
        pairwise_scores_st = self.get_scores_for_direction('XP')

        # Calculate for PX
        pairwise_scores_ts = self.get_scores_for_direction('PX')

        # Merge and put into results
        pairwise_scores = pd.merge(
            pairwise_scores_st, pairwise_scores_ts,
            on=['Source', 'Target'],
            how='outer', # IMPORTANT!: In cases where sources and targets share
                         # a protein, there will be pairs that are only present
                         # in one direction, which will result in pairs with
                         # one of the hit probabilities being NaN!
            suffixes=['_XP', '_PX']
        )

        return pairwise_scores

    ## Scores calculated from Hit Probabilities and Normalization values for both directions with Gene name along with Protein name, can also contain the scores in log scale
    def get_scores_by_gene_and_protein(self, with_ratios=True, with_logscale=True):
        pairwise_scores = self.get_scores()

        # pairwise_scores = pairwise_scores[pairwise_scores['Score_XP'] > 0]
        # pairwise_scores = pairwise_scores[pairwise_scores['Score_PX'] > 0]
        # pairwise_scores.head()

        sources = pairwise_scores['Source'].to_list()
        targets = pairwise_scores['Target'].to_list()

        translator = PPIN_GeneProteinTranslator('hsapiens', direction='protein2gene')
        source_translations = pd.DataFrame.from_dict(translator.translate(sources, ignore_variant=True).get_successful())
        source_translations.columns = ['Source Protein', 'Source Gene']
        target_translations = pd.DataFrame.from_dict(translator.translate(targets, ignore_variant=True).get_successful())
        target_translations.columns = ['Target Protein', 'Target Gene']

        target_translations.head()

        pairwise_scores = pd.merge(pairwise_scores, source_translations, left_on='Source', right_on='Source Protein', how='inner')
        pairwise_scores = pd.merge(pairwise_scores, target_translations, left_on='Target', right_on='Target Protein', how='right')

        pairwise_scores = pairwise_scores[['Source', 'Source Gene', 'Target', 'Target Gene', 'Score_XP', 'Score_PX']]
        pairwise_scores.columns = ['Source (Protein)', 'Source (Gene)', 'Target (Protein)', 'Target (Gene)', 'XP', 'PX']

        if with_ratios:
            pairwise_scores['Ratio XP PX'] = pairwise_scores['XP'] / pairwise_scores['PX']
            pairwise_scores['Ratio PX XP'] = 1 / pairwise_scores['Ratio XP PX'] # pairwise_scores['PX'] / pairwise_scores['XP']

        if with_logscale:
            pairwise_scores['XP (logscale)'] = np.log(pairwise_scores['XP'])
            pairwise_scores['PX (logscale)'] = np.log(pairwise_scores['PX'])
            if with_ratios:
                pairwise_scores['Ratio XP PX (logscale)'] = pairwise_scores['XP (logscale)'] / pairwise_scores['PX (logscale)']
                pairwise_scores['Ratio PX XP (logscale)'] = 1 / pairwise_scores['Ratio XP PX (logscale)'] # pairwise_scores['PX (logscale)'] / pairwise_scores['XP (logscale)']

        return pairwise_scores

    ## @}

    def generate_results_table(self, output_file_name, logFC_logCPM_file=None, how='outer'):
        pairwise_scores = self.get_scores_by_gene_and_protein(with_logscale=False, with_ratios=False)

        if logFC_logCPM_file is not None:
            mmc4 = pd.read_csv(logFC_logCPM_file, sep='\t')
            mmc4.rename(columns={'Gene': 'Source (Gene)'}, inplace=True)
            pairwise_scores = pairwise_scores.merge(mmc4, on='Source (Gene)', how=how)

        pairwise_scores.to_csv(os.path.dirname(self.output_directories['XP']) + '/' + output_file_name, sep='\t', index=False)

##\sbl_add_package_main_class{PPIN_analysis,SBL::SBL_PPIN_simulation::PPIN_simulation,
##                            Class that performs a simulation,
##                            Class that performs a simulation given an input
##}
class PPIN_simulation:

    ## \name Constructions
    ## @{

    ## Default constructions
    def __init__(self, simulation_input, output_path=None):
        self.simulation_input = simulation_input

        if output_path is None:
            output_path = './' + self.simulation_input.get_ppin_file_name()
        if not os.path.exists(output_path):
            cmd = 'mkdir -p %s' % output_path
            # Maybe use inspect's currentframe() to display file
            # and line number to make debugging easier
            print('Creating simulation output directory (cmd=%s)' % cmd)
            os.system(cmd)
        self.output_path = output_path

        self.markov_chain_exe = shutil.which('sbl-ppin-st-Markov-transition-matrix.exe')
        if self.markov_chain_exe is None and 'SBL_DIR' in os.environ.keys():
            sbl_dir = os.environ.get('SBL_DIR')
            package_dir = '%s/Applications/PPIN_analysis/src/build/' % sbl_dir
            self.markov_chain_exe = shutil.which('sbl-ppin-st-Markov-transition-matrix.exe', path=package_dir)
        assert self.markov_chain_exe is not None, 'sbl-ppin-st-Markov-transition-matrix.exe not found'

        self.hit_vectors_exe = shutil.which('sbl-ppin-st-hit-probability-vectors.exe')
        if self.hit_vectors_exe is None and 'SBL_DIR' in os.environ.keys():
            sbl_dir = os.environ.get('SBL_DIR')
            package_dir = '%s/Applications/PPIN_analysis/src/build/' % sbl_dir
            self.hit_vectors_exe = shutil.which('sbl-ppin-st-hit-probability-vectors.exe', path=package_dir)
        assert self.hit_vectors_exe is not None, 'sbl-ppin-st-hit-probability-vectors.exe not found'

        self.results = PPIN_simulation_result(self.output_path, self.simulation_input)

        self.verbose = False

    ## @}
    ## \name First Step: Generate Markov Chains
    ## @{

    ## Generate the Markov Chains for the given direction
    def generate_markov_chains_for_direction(self, direction):
        assert direction in ['XP', 'PX'], 'Invalid direction %s' % direction
        if not os.path.isdir('%s/%.2f'%(self.output_path, self.simulation_input.restart_probability)):
            cmd = 'mkdir -p %s/r%.2f'%(self.output_path, self.simulation_input.restart_probability)
            print('Creating directory for r=%.2f (cmd=%s)'%(self.simulation_input.restart_probability, cmd))
            os.system(cmd)

        if direction == 'XP':
            sources = self.simulation_input.sources_file_path
            targets = self.simulation_input.targets_file_path
        else:
            targets = self.simulation_input.sources_file_path
            sources = self.simulation_input.targets_file_path

        cmd = '%s -g %s -p %s -s %s -t %s -r %.2f -o %s/r%.2f' %\
            (self.markov_chain_exe,
            self.simulation_input.ppin_file_path,
            self.simulation_input.pathways_dir_path,
            sources,
            targets,
            self.simulation_input.restart_probability,
            self.output_path,
            self.simulation_input.restart_probability)

        print('\n\nGenerating Markov Chains (one for each source)...')
        print('\tPPIN = %s\n\tSOURCES = %s\n\tTARGETS = %s\n\tr = %.2f' %\
            (Path(self.simulation_input.ppin_file_path).resolve().stem,
                Path(sources).resolve().stem,
                Path(targets).resolve().stem,
                self.simulation_input.restart_probability))

        print('\tRunning cmd=%s' % cmd)
        os.system(cmd)

        self.verify_generation_successful_for_direction(direction)
        print('...Markov Chains generated.')
        print('(they can be found at %s/%s)\n\n' % (self.output_path, self.simulation_input.get_iodir_for_direction(direction)))

    def verify_generation_successful_for_direction(self, direction):
        assert direction in ['XP', 'PX'], 'Invalid direction %s' % direction
        
        output_dir = self.output_path + '/' + self.simulation_input.get_iodir_for_direction(direction)
        if direction == 'XP':
            generated_count = len(glob.glob1(output_dir, '*.mcl'))
            expected_count = len(self.simulation_input.get_effective_sources()) + 1
            if generated_count != expected_count:
                raise RuntimeError('Error generating Markov Chains for direction XP: %d of %d Markov Chains found at %s. System probably ran out of memory during generation step' % (generated_count, expected_count, output_dir))
        else: # direction == 'PX'
            generated_count = len(glob.glob1(output_dir, '*.mcl'))
            expected_count = len(self.simulation_input.get_effective_targets()) + 1
            if generated_count != expected_count:
                raise RuntimeError('Error generating Markov Chains for direction XP: %d of %d Markov Chains generated. System probably ran out of memory during generation step' % (generated_count, expected_count))

    ## Generate the Markov Chains for both directions
    def generate_markov_chains(self):
        self.generate_markov_chains_for_direction('XP')
        self.generate_markov_chains_for_direction('PX')

    ## @}
    ## \name Step 2: Calculate Hit Probabilities
    ## @{

    ## Calculate the hit probabilities for the given direction
    def calculate_hit_probabilities_for_direction(self, direction):
        assert direction in ['XP', 'PX'], 'Invalid direction %s' % direction
        assert self.verify_generation_successful_for_direction(direction), 'Did not find expected Markov Chain files. Previous step probably failed.'
        iodir = self.simulation_input.get_iodir_for_direction(direction)
        assert os.path.exists(self.output_path + '/' + iodir), 'Output directory not found: %s' % iodir

        # TODO: Verify that the output dir has the .mcl files (otherwise say that step 1 wasn't performed!)

        # TODO: Add time-to-hit switch!
        cmd = '%s -i %s/%s -o %s/%s | grep Status' %\
            (
                self.hit_vectors_exe,
                self.output_path,
                iodir,
                self.output_path,
                iodir
            )

        print('\n\nCalculating Hit Probability Vectors...')
        print('\tPPIN = %s\n\tSOURCES = %s\n\tTARGETS = %s\n\tr = %.2f' %\
            (Path(self.simulation_input.ppin_file_path).resolve().stem,
                iodir.split('_')[1],
                iodir.split('_')[2],
                self.simulation_input.restart_probability))

        print('\tRunning cmd=%s' % cmd)
        os.system(cmd)

        print('...Hit Probabilities Calculated.')
        hit_probabilities = self.results.get_hit_probabilities_for_direction(direction)
        print(hit_probabilities.head())
        print('\n')

        self.verify_calculations_successful_for_direction(direction)
        return hit_probabilities

    def verify_calculations_successful_for_direction(self, direction):
        calculated_probabilities = self.results.get_hit_probabilities_for_direction(direction)
        
        if calculated_probabilities.shape != (len(self.simulation_input.get_effective_sources())*len(self.simulation_input.get_effective_targets()), 3):
            raise RuntimeError('Error calculating hit probabilities for direction %s: Not all probabilities were calculated' % direction)

    ## Calculate the hit probabilities for both directions
    def calculate_hit_probabilities(self):
        self.calculate_hit_probabilities_for_direction('XP')
        self.calculate_hit_probabilities_for_direction('PX')

        return self.results.get_hit_probabilities()

    ## @}
    ## \name Step 3: Calculate Scores
    ## @{

    ## Calculate the scores through the results object and save it to a file
    def calculate_scores(self):
        # This function only gets the scores from the result
        # Object and writes them to a file.
        # The calculation itself is done in the result object.
        # The alternative would be to calculate them in the
        # simulation, write them to disk, and in the result object
        # only read them, but it's important to remember that the
        # score is a direct result of other calculated values.
        pairwise_scores = self.results.get_scores()

        pairwise_scores.to_csv(
            '%s/r%.2f/%s_%s-pairwise_scores.csv' %\
                (
                    self.output_path,
                    self.simulation_input.restart_probability,
                    self.simulation_input.get_sources_file_name(),
                    self.simulation_input.get_targets_file_name()
                    ),
            sep='\t',
            index=False,
            )
        return pairwise_scores

    ## @}
    ## \name Run
    ## @{

    ## Run all three steps in sequence for this simulation and return the results object
    def run(self, verbose=False):
        self.verbose = verbose

        self.generate_markov_chains()
        self.calculate_hit_probabilities()
        self.calculate_scores()

        return self.results

    ## @}
