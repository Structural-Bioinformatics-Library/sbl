import re
import argparse
import requests

##\sbl_add_package_main_class{PPIN_analysis,SBL::SBL_PPIN_gene_to_protein::PPIN_Translations,
##                            Class containing the translations resulting from use of SBL::SBL_PPIN_gene_to_protein::PPIN_GeneProteinTranslator,
##                            Class containing the translations resulting from use of SBL::SBL_PPIN_gene_to_protein::PPIN_GeneProteinTranslator as dictionaries with source identifiers as keys and translations as items\, split in successful translations\, ambiguous translations\, and failed translations.
##}
class PPIN_Translations:

    ## \name Constructions
    ## @{

    ## Default constructor
    def __init__(self, translations_dict):
        self.successful, self.ambiguous, self.failed = self.successful_ambiguous_failed_split(translations_dict)

    ## @}
    ## \name Internal Methods
    ## @{

    ## Splits a mixed translations dict into successful translations dict, ambiguous translations dict, and a list with the identifiers for which translation failed
    def successful_ambiguous_failed_split(self, translations_dict):
        successful_translations_dict = {}
        ambiguous_translations_dict = {}
        failed_translations_dict = []
        for source in translations_dict:
            if len(translations_dict[source]) > 1:
                ambiguous_translations_dict[source] = translations_dict[source]
            elif 'nan' in translations_dict[source]:
                failed_translations_dict.append(source)
            else:
                successful_translations_dict[source] = next(iter(translations_dict[source]))

        return (successful_translations_dict, ambiguous_translations_dict, failed_translations_dict)

    ## @}
    ## \name Agregation Methods
    ## @{

    ## Prints a summary of the translation results
    def summary(self):
        total_successful = len(self.successful)
        total_ambiguous = len(self.ambiguous)
        total_failed = len(self.failed)
        total_identifiers = total_successful + total_ambiguous + total_failed

        print('Of %s identifiers:' % total_identifiers)
        print('\t%s successfully translated' % total_successful)
        print('\t%s ambiguously translated' % total_ambiguous)
        print('\t%s unable to be translated' % total_failed)

    ## @}
    ## \name Getters
    ## @{

    ## Returns the successful translations
    def get_successful(self):
        return {'Sources': list(self.successful.keys()), 'Translations': list(self.successful.values())}

    ## @}
    ## \name Encoders
    ## @{

    ## Returns a string representing the contents of the translation object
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

    ## @}

##\sbl_add_package_main_class{PPIN_analysis,SBL::SBL_PPIN_gene_to_protein::PPIN_GeneProteinTranslator,
##                            Class that translates between identifier types (Requires a connection),
##                            Class that translates between gene ids and protein ids through use of the gProfiler API (Requires a connection)
##}
class PPIN_GeneProteinTranslator:

    ## \name Constructions
    ## @{

    ## Default constructor
    def __init__(self, organism, direction):
        self.gProfiler_url = 'https://biit.cs.ut.ee/gprofiler/api/convert/convert/'

        self.organism = organism
        if direction == 'protein2gene':
            self.target = 'UNIPROT_GN'
        elif direction == 'gene2protein':
            self.target = 'UNIPROTSWISSPROT'
        else:
            raise Exception('Invalid direction %s: Direction must either be "gene2protein" (default) or "protein2gene"' % direction)

    ## @}
    ## \name Internal Methods
    ## @{

    ## Remove the variant piece of the identifier (everything starting from the '-')
    def strip_variant(self, identifier):
        stripped_identifier = re.compile('(^[^-.]*)').match(identifier).group(0)
        return stripped_identifier

    ## @}
    ## \name Translate
    ## @{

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
        if self.target == 'UNIPROT_GN':
            translation_column = 'name'
        else:
            translation_column = 'converted'
        for result in results:
            try:
                translations[result['incoming']].add(result[translation_column])
            except KeyError:
                translations[result['incoming']] = {result[translation_column]}

        if ignore_variant:
            for entry in translations:
                translations[entry] = set(map(self.strip_variant, translations[entry]))

        return PPIN_Translations(translations)

    ## @}
