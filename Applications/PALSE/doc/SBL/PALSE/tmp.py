import re  #regular expressions
import sys #misc system
import os
import pdb
import shutil # python 3 only

from SBL import PALSE
from PALSE import *

import sqlite3

exe  = "sbl-vorlume-pdb.exe"
odir = "results"

idir = "../../../demos/data"
files = ["1avw.pdb", "1brs.pdb"] #, "1dfj.pdb"]
radii = [0, 1.4]

def compute_surfaces_volumes_of_pdb_files():
    for radius in radii:
        odir = "sbl-vorlume-pdb-data-radius%s" % radius
        os.system( ("mkdir %s" % odir))
        for ifile in files:
            cmd = "%s -f %s/%s --directory %s --verbose --output-prefix --log --no-water --radius %s --report-options" % (exe, idir, ifile, odir,radius)
            print
            os.system(cmd)



## PALSE, section 2.3
def exple_average_volume_by_increasing_radius():
    
    database = PALSE_xml_DB()
    database.load_from_directory("sbl-vorlume-pdb-data-radius0",".*volumes.xml")
    volumes = database.get_all_data_values_from_database("restrictions/item/total_volume", float)
    volumes = PALSE_DS_manipulator.convert_listoflists_to_list(volumes)
    print("Average restriction volume without added radius: ", sum(volumes)/float(len(volumes)))
    
    database = PALSE_xml_DB()
    database.load_from_directory("sbl-vorlume-pdb-data-radius1.4",".*volumes.xml")
    volumes = database.get_all_data_values_from_database("restrictions/item/total_volume", float)
    volumes = PALSE_DS_manipulator.convert_listoflists_to_list(volumes)
    print("Average restriction volume with added radius 1.4 A: ", sum(volumes)/float(len(volumes)))

## PALSE, section 2.4
def exple_average_area_specific_residue_type():

    database = PALSE_xml_DB()
    database.load_from_directory("sbl-vorlume-pdb-data-radius1.4",".*volume.xml")
    residues = database.get_all_elements_from_database("residues/item")[0]
    gly_residues = database.filter_elements_by_data_values_equal_to(residues, "residue_name", "GLY")
    areas = database.get_all_data_values_from_elements(gly_residues, "area", float)
    areas = [x for x in PALSE_DS_manipulator.convert_listoflists_to_list(areas) if x > 0]
    print("Average residue free surface area of GLY with added radius 1.4 A: ", sum(areas)/float(len(areas)))


## PALSE, section 2.5
def exple_average_volume_atom_property():
    
    database = PALSE_xml_DB()
    database.load_from_directory("sbl-vorlume-pdb-data-radius1.4",".*volumes.xml")
    particles = database.get_all_elements_from_database("restrictions/item")
    particles = PALSE_DS_manipulator.convert_listoflists_to_list(particles)
    residue_names = database.get_all_data_values_from_elements(particles, "particle/residue_name")
    residue_names = sorted(set(PALSE_DS_manipulator.convert_listoflists_to_list(residue_names)))
    for resname in residue_names:
        particles_of_residue = database.filter_elements_by_data_values_equal_to(particles, "particle/residue_name", resname)
        carbons_of_residue = database.filter_elements_by_data_values_equal_to(particles_of_residue, "particle/atom_name", "C")
        volumes = database.get_all_data_values_from_elements(carbons_of_residue, "total_volume", float)
        volumes = PALSE_DS_manipulator.convert_listoflists_to_list(volumes)
        if len(volumes) > 0:
            print("Average volume of carbons in %s" % resname, sum(volumes)/float(len(volumes)))
        else:
            print("Average volume of carbons in %s" % resname, 0)

## PALSE, section 2.6
def distribution_residue_volumes():
    
    database = PALSE_xml_DB()
    database.load_from_directory("sbl-vorlume-pdb-data-radius1.4",".*volumes.xml")
    residue_volumes = []
    particles = database.get_all_elements_from_database("restrictions/item")
    for particles_per_file in particles:
        chain_identifiers = database.get_all_data_values_from_elements(particles_per_file, "particle/chain_identifier")
        chain_identifiers = sorted(set(PALSE_DS_manipulator.convert_listoflists_to_list(chain_identifiers)))
        for chain in chain_identifiers:
            particles_per_chain = database.filter_elements_by_data_values_equal_to(particles_per_file, "particle/chain_identifier", chain)
            residue_sequence_numbers = database.get_all_data_values_from_elements(particles_per_chain, "particle/residue_sequence_number", int)
            residue_sequence_numbers = sorted(set(PALSE_DS_manipulator.convert_listoflists_to_list(residue_sequence_numbers)))
            for i in residue_sequence_numbers:
                particles_of_residue = database.filter_elements_by_data_values_equal_to(particles_per_chain, "particle/residue_sequence_number", str(i))
                volumes_of_particles = database.get_all_data_values_from_elements(particles_of_residue, "total_volume", float)
                volumes_of_particles = PALSE_DS_manipulator.convert_listoflists_to_list(volumes_of_particles)
                residue_volumes.append(sum(volumes_of_particles))
                
    PALSE_statistic_handle.hist2d(residue_volumes, "residue_volumes_histogram.ps", 'Volume_of_Residues', 16, 20)
    print("Histogram stored in residue_volumes_histogram.ps")

## PALSE, section 2.7
def PALSE_and_SQLite():
    
    def create_sqlite_DB():
    
        dbname = "PDB-surface-volume.sqlite"
        if os.path.isfile(dbname):
            os.system( ("rm %s" % dbname) )
        conn = sqlite3.connect(dbname)
    
        c = conn.cursor()
        c.execute('''CREATE TABLE PDBvorlume (filename text, Asymmetric_unit_surface_area real, Asymmetric_unit_volume real)''')
        return conn

    def process_output_directory(adir, conn):
        
        palse_DB = PALSE_xml_DB()
        palse_DB.load_from_directory(adir,".*volumes.xml")

        filenames = palse_DB.filenames


        areas_ = palse_DB.get_all_data_values_from_database("total_area", float)
        areas = PALSE_DS_manipulator.convert_listoflists_to_list(areas_)

        volumes_ = palse_DB.get_all_data_values_from_database("total_volume", float)
        volumes = PALSE_DS_manipulator.convert_listoflists_to_list(volumes_)

        tuples = []
        for i in range(0, len(areas)):
            t = (filenames[i], areas[i], volumes[i])
            tuples.append( t )

        statement = "insert into PDBvorlume (filename, Asymmetric_unit_surface_area, Asymmetric_unit_volume) values (?, ?, ?)"
        cur = conn.cursor()
        cur.executemany(statement, tuples)
        cur.close()
        print("Areas and Volumes from %s inserted into database" % adir)
        
    conn = create_sqlite_DB()
    process_output_directory("sbl-vorlume-pdb-data-radius0", conn)
    process_output_directory("sbl-vorlume-pdb-data-radius1.4", conn)
    

# data generation
compute_surfaces_volumes_of_pdb_files()
# run 2.3
exple_average_volume_by_increasing_radius()
# run 2.4
exple_average_area_specific_residue_type()
# run 2.5
exple_average_volume_atom_property()
# run 2.6
distribution_residue_volumes()
# run 2.7
PALSE_and_SQLite()
