import argparse
import requests

class PPIN_GeneProteinTranslator:
    def __init__(self, identifiers, organism, proteinToGene=False):
        self.gProfiler_url = 'https://biit.cs.ut.ee/gprofiler/api/convert/convert/'

        self.identifiers = identifiers
        self.organism = organism
        if proteinToGene:
            self.target = 'UNIPROT_GN'
        else:
            self.target = 'UNIPROTSWISSPROT'

        self.translations = {}

    def translate(self):
        response = requests.post(
                url=self.gProfiler_url,
                json={
                    'organism': self.organism,
                    'target': self.target,
                    'query': self.identifiers
                    }
                )
        results = response.json()['result']

        # xfc todo: this must be clarified since cases such as the following are unclear
        # Protein Q9NR28 resulted in different possible translations: DIABLO
        for result in results:
            try:
                if self.translations[result['incoming']] != result['name']:
                    print('Protein %s resulted in different possible translations: %s' % (result['incoming'], result['name']))
            except KeyError:
                pass
            finally:
                self.translations[result['incoming']] = result['name']
        return self.translations

    def get_translations(self):
        return translations

    def count_failed_translations(self):
        failed_translations = 0
        for source_identifier in self.translations:
            print(source_identifier, '\t\t', self.translations[source_identifier])
            if self.translations[source_identifier] == 'None':
                failed_translations += 1
        print()
        print("Of %d identifiers %d weren't translated (API call returned 'None')" % \
              (len(self.identifiers), failed_translations))
