#! /usr/bin/python

from SBL import Batch_manager
from Batch_manager import *
from SBL import PALSE
from PALSE import *

for i in range(1, len(sys.argv)):
    
    batch = BM_Batch()
    #Load files of the dataset.
    batch.load_dataset(sys.argv[i])
    #Load the  batch-vorlume-txt.spec specification to compute the volume of the balls in the file.
    batch.load_run_specification("batch-vorlume-txt.spec")
    #Run.
    batch.run()

    database = PALSE_xml_DB()

    
    database.load_from_directory("sbl-vorlume-example-"+os.path.basename(sys.argv[i]),".*volumes.xml")

    volumes = database.get_all_data_values_from_database("restrictions/item/total_volume", float)

    volumes = PALSE_DS_manipulator.convert_listoflists_to_list(volumes)
    print(sum(volumes)/float(len(volumes)))
