#! /usr/bin/python

from PALSE import *

pdb_DB = PALSE_xml_DB()
pdb_DB.load_from_directory(".", "toto")

errors = pdb_DB.get_leftmost_value_as_float_from_database("error")
errors_m = pdb_DB.get_all_values_as_float_from_database("error_m")


for error in errors:
    print error


