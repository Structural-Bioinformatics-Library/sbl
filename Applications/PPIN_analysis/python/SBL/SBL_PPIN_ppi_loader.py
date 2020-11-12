import sys
if sys.version_info[0] < 3:
    from StringIO import StringIO
else:
    from io import StringIO

from os.path import splitext

import json
import requests
import pandas as pd

class BioGRIDLoader:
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

class MINTLoader:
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

    def load_from_file(self, file_path):
        self.df = pd.read_csv(file_path, sep='\t')
