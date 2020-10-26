import re
import argparse
import requests

class PPIN_Translations:
    def __init__(self, translations_dict):
        self.successful, self.ambiguous, self.failed = self.successful_ambiguous_failed_split(translations_dict)

    def successful_ambiguous_failed_split(self, translations_dict):
        successful_translations_dict = {}
        ambiguous_translations_dict = {}
        failed_translations_dict = []
        for source in translations_dict:
            if len(translations_dict[source]) > 1:
                ambiguous_translations_dict[source] = translations_dict[source]
            elif translations_dict[source][0] == 'None':
                failed_translations_dict.append(source)
            else:
                successful_translations_dict[source] = translations_dict[source][0]

        return (successful_translations_dict, ambiguous_translations_dict, failed_translations_dict)

    def summary(self):
        total_successful = len(self.successful)
        total_ambiguous = len(self.ambiguous)
        total_failed = len(self.failed)
        total_identifiers = total_successful + total_ambiguous + total_failed

        print('Of %s identifiers:' % total_identifiers)
        print('\t%s successfully translated' % total_successful)
        print('\t%s ambiguously translated' % total_ambiguous)
        print('\t%s unable to be translated' % total_failed)

    def get_successful(self):
        return {'Sources': list(self.successful.keys()), 'Translations': list(self.successful.values())}

    def __str__(self):
        str_representation = 'Succesful Translations:\n'
        for source in self.successful:
            str_representation += '\t' + source + ':\t' + self.successful[source] + '\n'

        str_representation += 'Ambiguous Translations:\n'
        for source in self.ambiguous:
            str_representation += '\t' + source + ':' '\n'
            for translation in self.ambiguous[source]:
                str_representation += '\t\t' + translation + '\n'

        str_representation += 'Unable to Translate:\n'
        for source in self.failed:
            str_representation += '\t' + source + '\n'

        return str_representation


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
        # I need to add a check here to make sure that the API call succeeded, otherwise
        # to raise an exception that can be treated.
        results = response.json()['result']

        # Process resulting translations
        translations = {}
        for result in results:
            try:
                if result['name'] not in translations[result['incoming']]:
                    translations[result['incoming']].append(result['name'])
            except KeyError:
                translations[result['incoming']] = [result['name']]

        return PPIN_Translations(translations)
