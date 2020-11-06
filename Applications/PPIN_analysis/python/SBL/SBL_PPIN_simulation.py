import os
import shutil
from pathlib import Path

import pandas as pd

class PPIN_simulation_input:
# ppin + sources + target + r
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

    def get_iodir_for_direction(self, direction):
        if direction == 'ST':
            sources = self.sources_file_path
            targets = self.targets_file_path
        elif direction == 'TS':
            targets = self.sources_file_path
            sources = self.targets_file_path
        else:
            raise ValueError

        return 'r%.2f/%s_%s_%s_r%.2f' % \
        (self.restart_probability,
        Path(self.ppin_file_path).resolve().stem,
        Path(sources).resolve().stem,
        Path(targets).resolve().stem,
        self.restart_probability)

    def get_sources(self):
        return set(source.strip() for source in open(self.sources_file_path))

    def get_targets(self):
        return set(source.strip() for source in open(self.targets_file_path))

class PPIN_simulation_result:
    def __init__(self, basedir, simulation_input):
        self.simulation_input = simulation_input
        self.output_directories = {
            'ST': basedir + '/' + self.simulation_input.get_iodir_for_direction('ST'),
            'TS': basedir + '/' + self.simulation_input.get_iodir_for_direction('TS')
            }
        self.hit_probabilities = None
        self.hit_scores = None

    def get_protein_name_to_id_translation_for_direction(self, direction):
        assert direction in ['ST', 'TS'], 'Invalid direction %s'%direction
        translation_map = pd.read_csv(
            self.output_directories[direction] + '/map_protein_name_idx.txt',
            sep='\t',
            names=['Protein', 'idx']
        )
        
        return translation_map

    def get_protein_name_to_id_translations(self):
        st_map = self.get_protein_name_to_id_translation_for_direction('ST')
        ts_map = self.get_protein_name_to_id_translation_for_direction('TS')

        return pd.merge(st_map, ts_map, on='Protein', suffixes=['_ST', '_TS'])

    def get_hit_probabilities_for_direction(self, direction):
        assert direction in ['ST', 'TS'], 'Invalid direction %s'%direction

        if direction == 'ST':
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

    def get_hit_probabilities(self):
        st_hit_probabilities = self.get_hit_probabilities_for_direction('ST')
        ts_hit_probabilities = self.get_hit_probabilities_for_direction('TS')

        hit_probabilities = pd.merge(
            st_hit_probabilities, ts_hit_probabilities,
            on=['Source', 'Target'],
            how='outer', # IMPORTANT!: In cases where sources and targets share
                         # a protein, there will be pairs that are only present
                         # in one direction, which will result in pairs with
                         # one of the hit probabilities being NaN!
            suffixes=[' (ST)', ' (TS)']
        )

        return hit_probabilities

    def get_normalization_values_for_direction(self, direction):
        assert direction in ['ST', 'TS'], 'Invalid direction %s'%direction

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

    def get_normalization_values(self):
        st_normalization = self.get_normalization_values_for_direction('ST')
        ts_normalization = self.get_normalization_values_for_direction('TS')
        
        normalization = pd.merge(
            st_normalization, ts_normalization,
            on='Target',
            how='outer',
            suffixes=[' (ST)', ' (TS)']
        ).set_index('Target')

        return normalization

class PPIN_simulation:
# compute an instance of SBL_PPIN_simulation_result for a given SBL_PPIN_simulation_input
    def __init__(self, simulation_input, output_path=None):
        self.simulation_input = simulation_input

        if output_path is None:
            output_path = './' + Path(self.simulation_input.ppin_file_path).resolve().stem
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
            package_dir = '%s/Application/PPIN_analysis/src/build/' % sbl_dir
            self.markov_chain_exe = shutil.which('sbl-ppin-st-Markov-transition-matrix.exe', path=package_dir)
        assert self.markov_chain_exe is not None, 'sbl-ppin-st-Markov-transition-matrix.exe not found'

        self.hit_vectors_exe = shutil.which('sbl-ppin-st-hit-vectors.exe')
        if self.hit_vectors_exe is None and 'SBL_DIR' in os.environ.keys():
            sbl_dir = os.environ.get('SBL_DIR')
            package_dir = '%s/Application/PPIN_analysis/src/build/' % sbl_dir
            self.hit_vectors_exe = shutil.which('sbl-ppin-st-hit-vectors.exe', path=package_dir)
        assert self.hit_vectors_exe is not None, 'sbl-ppin-st-hit-vectors.exe not found'

        self.results = SBL_PPIN_simulation_result(self.output_path, self.simulation_input)

        self.verbose = False

    def generate_markov_chains_for_direction(self, direction):
        assert direction in ['ST', 'TS'], 'Invalid direction %s' % direction
        if direction == 'ST':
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
        
        if self.verbose:
            print('\tcmd=%s' % cmd)
        os.system(cmd)

        print('...Markov Chains generated.')
        print('(they can be found at %s/%s)\n\n' % (self.output_path, self.simulation_input.get_iodir_for_direction(direction)))

    def generate_markov_chains(self):
        if not os.path.isdir('%s/%.2f'%(self.output_path, self.simulation_input.restart_probability)):
            cmd = 'mkdir -p %s/r%.2f'%(self.output_path, self.simulation_input.restart_probability)
            print('Creating directory for r=%.2f (cmd=%s)'%(self.simulation_input.restart_probability, cmd))
            os.system(cmd)

        self.generate_markov_chains_for_direction('ST')
        self.generate_markov_chains_for_direction('TS')
    
    def calculate_hit_probabilities_for_direction(self, direction):
        assert direction in ['ST', 'TS'], 'Invalid direction %s' % direction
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

        if self.verbose:
            print('\tcmd=%s' % cmd)
        os.system(cmd)

        print('...Hit Probabilities Calculated.')
        hit_probabilities = self.results.get_hit_probabilities_for_direction(direction)
        print(hit_probabilities.head())
        print('\n')

        return hit_probabilities

    def calculate_hit_probabilities(self):
        self.calculate_hit_probabilities_for_direction('ST')
        self.calculate_hit_probabilities_for_direction('TS')

        return self.results.get_hit_probabilities()

    def calculate_scores_for_direction(self, direction):
        # Maybe this should be in the results
        assert direction in ['ST', 'TS'], 'Invalid direction: %s' % direction

        if direction == 'ST':
            target_column = 'Target'
        else:
            target_column = 'Source'

        pairwise_hit_probabilities = self.results.get_hit_probabilities_for_direction(direction)
        normalization_values = self.results.get_normalization_values_for_direction(direction)

        normalization_values = normalization_values.rename(columns={'Target': target_column})
        pairwise_scores = pd.merge(
            pairwise_hit_probabilities, normalization_values,
            left_on=target_column, 
            right_on=target_column
            )
        pairwise_scores['Score'] = pairwise_scores['Hit Probability'] / pairwise_scores['Centrality']

        return pairwise_scores.drop(['Hit Probability', 'Centrality'], axis=1)

    def calculate_scores(self):
        # Calculate for ST
        pairwise_scores_st = self.calculate_scores_for_direction('ST')

        # Calculate for TS
        pairwise_scores_ts = self.calculate_scores_for_direction('TS')

        # Merge and put into results
        pairwise_scores = pd.merge(
            pairwise_scores_st, pairwise_scores_ts,
            on=['Source', 'Target'],
            how='outer', # IMPORTANT!: In cases where sources and targets share
                         # a protein, there will be pairs that are only present
                         # in one direction, which will result in pairs with
                         # one of the hit probabilities being NaN!
            suffixes=[' (ST)', ' (TS)']
        )

        return pairwise_scores

    def run(self, verbose=False):
        self.verbose = verbose

        self.generate_markov_chains()
        self.calculate_hit_probabilities()
        self.calculate_scores()

        return self.results
