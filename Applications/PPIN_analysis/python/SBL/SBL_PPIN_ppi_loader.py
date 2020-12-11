import sys
if sys.version_info[0] < 3:
    from StringIO import StringIO
else:
    from io import StringIO

from os.path import splitext

import json
import requests
import pandas as pd

class ProteinProteinInteraction:
    def __init__(self, source_protein, target_protein, weight=1, characteristics=None):
        self.source_protein = source_protein
        self.target_protein = target_protein
        self.weight = weight
        self.characteristics = characteristics

    def is_self_interaction(self):
        return self.source_protein == self.target_protein

    def share_terminals(self, other):
        return (self.source_protein == other.source_protein) and (self.target_protein == other.target_protein)
    
class PPINetwork:
    def __init__(self, database: str, interactions=None):
        self.database = database
        self.interactions = interactions

    def __group_interactions_by_terminals(self):
        groups = {}
        for interaction in self.interactions:
            try:
                groups[(interaction.source_protein, interaction.target_protein)].append(interaction)
            except KeyError:
                groups[(interaction.source_protein, interaction.target_protein)] = [interaction]
    
        return groups

    def __color_proteins(self):
        proteins = self.get_proteins()
        protein_color = {protein: i for i, protein in enumerate(proteins)}

        color_changes = 1
        while color_changes > 0:
            color_changes = 0
            for interaction in self.interactions:
                if protein_color[interaction.source_protein] != protein_color[interaction.target_protein]:
                    new_color = min(protein_color[interaction.source_protein], protein_color[interaction.target_protein])
                    protein_color[interaction.source_protein] = new_color
                    protein_color[interaction.target_protein] = new_color
                    color_changes += 1

        return protein_color

    def get_proteins(self):
        proteins = set()
        for interaction in self.interactions:
            proteins.add(interaction.source_protein)
            proteins.add(interaction.target_protein)
        return proteins

    def summary(self):
        print('PPIN induced from interactions from %s' % self.database)
        print('# Interactions: %d' % len(self.interactions))
        print('# Proteins: %d' % len(self.get_proteins()))

    def without_self_interactions(self):
        return PPINetwork(self.database, list(filter(lambda interaction: not interaction.is_self_interaction(), self.interactions)))
    
    def with_collapsed_edges(self):
        return PPINetwork(self.database, [interactions[0] for _, interactions in self.__group_interactions_by_terminals().items()])

    def largest_connected_component(self):
        protein_color = self.__color_proteins()
        color_count = {}
        most_common_color = 0
        for protein in protein_color:
            color = protein_color[protein]
            try:
                color_count[color] += 1
            except KeyError:
                color_count[color] = 0

            if color_count[color] > color_count.get(most_common_color, -1):
                most_common_color = color

        lgst_conn_component = [protein for protein in protein_color if protein_color[protein] == most_common_color]

        return PPINetwork(self.database, list(filter(lambda interaction: interaction.source_protein in lgst_conn_component and interaction.target_protein in lgst_conn_component, self.interactions)))

    
    def save_as_sbl_ppin(self, output_file_path):
        with open(output_file_path, 'w') as out_file:
            for interaction in self.interactions:
                out_file.write('%s\t%s\t%f\n' % (interaction.source_protein, interaction.target_protein, interaction.weight))

class PPILoader:
    def load_from_file(self, filepath: str):
        pass

    def get_PPINetwork(self) -> PPINetwork:
        pass

class BioGRIDLoader(PPILoader):
    base_url = 'https://webservice.thebiogrid.org/'

    def __init__(self, access_key, output_file_path):
        self.access_key = access_key
        self.max_result_count = 10000

        self.output_file_path = output_file_path

        self.df = pd.DataFrame()

    def save(self):
        self.df.to_csv(self.output_file_path, sep='\t', index=False)

    def get_columns(self, endpoint, params):
        params['start'] = 0
        params['max'] = 1
        params['includeHeader'] = True
        response = requests.get(self.base_url + endpoint + '/', params=params)
        response_text = response.text.split('\n')

        self.df = pd.DataFrame(columns=response_text[0].split('\t'))

    def get_page(self, params, page_no):
        params['max'] = self.max_result_count
        response = requests.get(self.base_url + 'interactions/', params=params)
        #print(response.text)

        page_df = pd.read_csv(StringIO(response.text), sep='\t', names=self.df.columns)
        page_df.to_csv(splitext(self.output_file_path)[0] + '_page' + str(page_no) + splitext(self.output_file_path)[1], sep='\t', index=False)

        self.df = self.df.append(page_df)

    def get(self, inter_species_excluded=None, self_interactions_excluded=None, evidence_list=None, include_evidence=None, gene_list=None, search_ids=None, search_names=None, search_synonyms=None, search_biogrid_ids=None, additional_identifier_types=None, exclude_genes=None, include_interactors=None, include_interactor_interactions=None, pubmed_list=None, exclude_pubmeds=None, htp_threshold=None, throughput_tag=None, tax_id=None, include_header=None, response_format=None, translate=None):
        params = {
                'accessKey': self.access_key,
                'includeHeader': False,
                'max': self.max_result_count
                }

        if inter_species_excluded is not None:
            params["interSpeciesExcluded"] = inter_species_excluded
        if self_interactions_excluded is not None:
            params["selfInteractionsExcluded"] = self_interactions_excluded
        if evidence_list is not None:
            params["evidenceList"] = evidence_list
        if include_evidence is not None:
            params["includeEvidence"] = include_evidence
        if gene_list is not None:
            params["geneList"] = gene_list
        if search_ids is not None:
            params["searchIds"] = search_ids
        if search_names is not None:
            params["searchNames"] = search_names
        if search_synonyms is not None:
            params["searchSynonyms"] = search_synonyms
        if search_biogrid_ids is not None:
            params["searchBiogridIds"] = search_biogrid_ids
        if additional_identifier_types is not None:
            params["additionalIdentifierTypes"] = additional_identifier_types
        if exclude_genes is not None:
            params["excludeGenes"] = exclude_genes
        if include_interactors is not None:
            params["includeInteractors"] = include_interactors
        if include_interactor_interactions is not None:
            params["includeInteractorInteractions"] = include_interactor_interactions
        if pubmed_list is not None:
            params["pubmedList"] = pubmed_list
        if exclude_pubmeds is not None:
            params["excludePubmeds"] = exclude_pubmeds
        if htp_threshold is not None:
            params["htpThreshold"] = htp_threshold
        if throughput_tag is not None:
            params["throughputTag"] = throughput_tag
        if tax_id is not None:
            params["taxId"] = tax_id
        if include_header is not None:
            params["includeHeader"] = include_header
        if response_format is not None:
            params["responseFormat"] = response_format
        if translate is not None:
            params["translate"] = translate

        params['format'] = 'count'
        response = requests.get(self.base_url + 'interactions/', params=params)
        interaction_count = int(response.text)
        print(interaction_count)
        params['format'] = 'tab2'

        self.get_columns('interactions', params)

        params['includeHeader'] = False
        for i in range(0, interaction_count, self.max_result_count):
            print('Getting page %d of %d' % (i//self.max_result_count, interaction_count//self.max_result_count))
            params['start'] = i
            self.get_page(params, page_no=(i//self.max_result_count))

    def load_from_file(self, file_path):
        self.df = pd.read_csv(file_path, sep='\t')

    def get_PPINetwork(self):
        pass

class MINTLoader(PPILoader):
    base_url = "http://www.ebi.ac.uk/Tools/webservices/psicquic/mint/webservices/current/search/"

    def __init__(self, output_file_path):
        self.output_file_path = output_file_path

        self.columns = [
                'Unique identifier for interactor A',
                'Unique identifier for interactor B',
                'Alternative identifier for interactor A',
                'Alternative identifier for interactor B',
                'Aliases for A',
                'Aliases for B',
                'Interaction detection methods',
                'First author',
                'Identifier of the publication',
                'NCBI Taxonomy identifier for interactor A',
                'NCBI Taxonomy identifier for interactor B',
                'Interaction types',
                'Source databases and identifiers',
                'Interaction identifier(s) in the corresponding source database',
                'Confidence score',
                'Complex expansion',
                'Biological role A',
                'Biological role B',
                'Experimental role A',
                'Experimental role B',
                'Interactor type A',
                'Interactor type B',
                'Annotations for the interaction',
                'NCBI Taxonomy identifier for the host organism',
                'Parameters of the interaction',
                'Creation date',
                'Update date',
                'negative Boolean value',
                'Feature(s) for interactor A',
                'Feature(s) for interactor B',
                'Stoichiometry for interactor A',
                'Stoichiometry for interactor B',
                'Participant identification method for interactor A',
                'Participant identification method for interactor B',
                ]

        self.df = pd.DataFrame(columns=self.columns)

    def save(self):
        self.df.to_csv('MINT.ppin', sep='\t', index=False)

    def get(self, id_A=None, id_B=None, identifiers=None, alias=None, identifier=None, pub_auth=None, pub_id=None, tax_id_A=None, tax_id_B=None, species=None, int_type=None, det_method=None, source=None, interaction_id=None):

        query = ''
        if id_A is not None:
            query += 'idA:%s'%id_A
        if id_B is not None:
            if len(query) > 0:
                query += ' AND '
            query += 'idB:%s'%id_B
        if identifiers is not None:
            if len(query) > 0:
                query += ' AND '
            query += 'id:%s'%(identifiers)
        if alias is not None:
            if len(query) > 0:
                query += ' AND '
            query += 'alias:%s' % alias
        if identifier is not None:
            if len(query) > 0:
                query += ' AND '
            query += 'identifier:%s' % identifier
        if pub_auth is not None:
            if len(query) > 0:
                query += ' AND '
            query += 'pubauth:%s' % pub_auth
        if pub_id is not None:
            if len(query) > 0:
                query += ' AND '
            query += 'pubid:%s' % pub_id
        if tax_id_A is not None:
            if len(query) > 0:
                query += ' AND '
            query += 'taxidA:%s' % tax_id_A
        if tax_id_B is not None:
            if len(query) > 0:
                query += ' AND '
            query += 'taxidB:%s' % tax_id_B
        if species is not None:
            if len(query) > 0:
                query += ' AND '
            query += 'species:%s' % species
        if int_type is not None:
            if len(query) > 0:
                query += ' AND '
            query += 'type:%s' % int_type
        if det_method is not None:
            if len(query) > 0:
                query += ' AND '
            query += 'detmethod:%s' % det_method
        if source is not None:
            if len(query) > 0:
                query += ' AND '
            query += 'source:%s' % source
        if interaction_id is not None:
            if len(query) > 0:
                query += ' AND '
            query += 'interaction_id:%s' % interaction_id

        request_url = self.base_url + 'query/' + query
        print(request_url)
        response = requests.get(request_url)

        for line in response.text.split('\n'):
            row = {}
            for column, value in zip(self.columns, line.split('\t')):
                row[column] = value
            self.df = self.df.append(row, ignore_index=True)

    def load_from_file(self, file_path=None):
        if file_path is None:
            file_path = self.output_file_path
        self.df = pd.read_csv(file_path, sep='\t')
    
    def get_PPINetwork(self):
        interactions = []
        for _, row in self.df.iterrows():
            source_protein = row['Unique identifier for interactor A']
            source_protein = source_protein.replace('uniprotkb:', '')
            target_protein = row['Unique identifier for interactor B']
            target_protein = target_protein.replace('uniprotkb:', '')
            interaction = ProteinProteinInteraction(source_protein, target_protein, characteristics=row.to_dict())
            interactions.append(interaction)
        
        return PPINetwork('MINT', interactions)
