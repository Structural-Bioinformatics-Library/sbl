from SBL import PALSE
from PALSE import *

database = PALSE_xml_DB()

database.load_from_directory("data",".*volumes.xml")
option_values = database.sort_databases("radius-water", float)

volumes = database.get_all_data_values_from_database_compare_to("restrictions/item/total_volume", float)

for i in range(len(volumes)):
    print("%f : %f" % (option_values[i], volumes[i][0]))
