#OLD

#! /usr/bin/python
import sys 
import os
from PALSE import *
import numpy as np
from xml.etree.ElementTree import ParseError

infos = {}
forbidden_ids = []

if len(sys.argv) > 1:
    with open(sys.argv[1]) as fh:
        for line in fh:
            forbidden_ids.append(line.strip())

for res_dir in sorted(os.listdir(".")):
    if not os.path.isdir(res_dir):
        continue
    # ad-hoc
    pdb_id = res_dir[:4]
    if pdb_id in forbidden_ids:
        sys.stderr.write("%s discarded\n" % pdb_id)
        continue
    
    infos[res_dir] = [0, 0, 0, 0]
    db = PALSE_xml_DB()
     # temporary disabling of PALSE output on stdout
    tmp = sys.stdout
    sys.stdout = open("/dev/null", "w")
    db.load_from_directory(res_dir, "sbl-vorpack-pdb__packing.xml")
    sys.stdout.close()
    sys.stdout = tmp
    # NB: this gives the stats for the A side (Ig here), for the B side, query BA_packing
    try:
        particles_packing = db.get_all_elements_from_database("AB_packing/particle_packing")[0]
        # particles_packing.extend(db.get_all_elements_from_database("BA_packing/particle_packing")[0])
    except IndexError as e:
        sys.stderr.write("    %s: missing data (%s)\n" % (res_dir, e))
        continue
    except ParseError as e:
        sys.stderr.write("    Error in directory %s: %s\n" % (res_dir), e)
        continue
    for part in particles_packing:
        shelling_order = int(part.find("shelling_order").text)
        volume_ratio = float(part.find("volume_ratio").text)
        print(volume_ratio)
