from SBL import PALSE
from PALSE import *

database = PALSE_xml_DB()

database.load_from_directory("data",".*volumes.xml")

volumes = database.get_all_data_values_from_database("restrictions/item/total_volume", float)

volumes = PALSE_DS_manipulator.convert_listoflists_to_list(volumes)
print(sum(volumes)/float(len(volumes)))

database.sort_databases_from_options("radius-water", float)
