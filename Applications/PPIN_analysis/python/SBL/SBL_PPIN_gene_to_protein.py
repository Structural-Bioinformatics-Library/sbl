import re
import argparse
import requests

class PPIN_GeneProteinTranslator:
    def __init__(self, organism, direction):
        self.gProfiler_url = 'https://biit.cs.ut.ee/gprofiler/api/convert/convert/'

        self.organism = organism
        if direction == 'protein2gene':
            self.target = 'UNIPROT_GN'
        elif direction == 'gene2protein':
            self.target = 'UNIPROTSWISSPROT'
        else:
            raise Exception('Invalid direction %s: Direction must either be "gene2protein" (default) or "protein2gene"' % direction)

    def strip_variant(self, identifier):
        stripped_identifier = re.compile('(^[^-]*)').match(identifier).group(0)
        return stripped_identifier

    def translate(self, identifiers, ignore_variant=False):
        if ignore_variant:
            identifiers = list(map(self.strip_variant, identifiers))

        # Make API call
        response = requests.post(
                url=self.gProfiler_url,
                json={
                    'organism': self.organism,
                    'target': self.target,
                    'query': identifiers
                    }
                )
        results = response.json()['result']

        # Process resulting translations
        translations = {}
        for result in results:
            try:
                if result['name'] not in translations[result['incoming']]:
                    translations[result['incoming']].append(result['name'])
            except KeyError:
                translations[result['incoming']] = [result['name']]

        return translations

    def succesful_ambiguous_failed_split(self, translations):
        succesful_translations = {}
        ambiguous_translations = {}
        failed_translations = []
        for source in translations:
            if len(translations[source]) > 1:
                ambiguous_translations[source] = translations[source]
            elif translations[source][0] == 'None':
                failed_translations.append(source)
            else:
                succesful_translations[source] = translations[source][0]

        return (succesful_translations, ambiguous_translations, failed_translations)

    def print_translations_summary(self, translations):
        succesful_translations, ambiguous_translations, failed_translations = self.succesful_ambiguous_failed_split(translations)

        print('Of %s identifiers:' % len(translations.keys()))
        print('\t%s succesfully translated' % len(succesful_translations.keys()))
        print('\t%s ambiguously translated' % len(ambiguous_translations.keys()))
        print('\t%s unable to be translated' % len(failed_translations))

    def print_translations(self, translations):
        succesful_translations, ambiguous_translations, failed_translations = self.succesful_ambiguous_failed_split(translations)

        print('Succesful Translations:')
        for source in succesful_translations:
            print('\t', source, ':\t', succesful_translations[source])

        print('Ambiguous Translations:')
        for source in ambiguous_translations:
            print('\t', source, ':')
            for translation in ambiguous_translations[source]:
                print('\t\t\t', translation)

        print('Unable to Translate:')
        for source in failed_translations:
            print('\t', source)

    def count_failed_translations(self, translations):
        failed_translations = 0
        for source in translations:
            if translations[source][0] == 'None':
                failed_translations += 1
        return failed_translations
