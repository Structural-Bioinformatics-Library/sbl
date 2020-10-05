import argparse
import requests

class GeneProteinTranslator:
    def __init__(self, organism, proteinToGene=False):
        self.gProfiler_url = 'https://biit.cs.ut.ee/gprofiler/api/convert/convert/'
        self.organism = organism
        if proteinToGene:
            self.target = 'UNIPROT_GN'
        else:
            self.target = 'UNIPROTSWISSPROT'

    def translate(self, input_list):
        response = requests.post(
                url=self.gProfiler_url,
                json={
                    'organism': self.organism,
                    'target': self.target,
                    'query': input_list
                    }
                )
        results = response.json()['result']

        translations = {}

        for result in results:
            try:
                if translations[result['incoming']] != result['name']:
                    print('Protein %s resulted in different possible translations: %s' % (result['incoming'], result['name']))
            except KeyError:
                pass
            finally:
                translations[result['incoming']] = result['name']

        return translations
