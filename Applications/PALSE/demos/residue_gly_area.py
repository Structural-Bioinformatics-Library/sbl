from SBL import PALSE
from PALSE import *

database = PALSE_xml_DB()

database.load_from_directory("data",".*volume.xml")

residues = database.get_all_elements_from_database("residues/item")[0]
gly_residues = database.filter_elements_by_data_values_equal_to(residues, "residue_name", "GLY")
        
areas = database.get_all_data_values_from_elements(gly_residues, "area", float)
areas = [x for x in PALSE_DS_manipulator.convert_listoflists_to_list(areas) if x > 0]
print(sum(areas)/float(len(areas)))
