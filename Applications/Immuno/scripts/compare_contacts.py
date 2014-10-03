# OLD

#! /usr/bin/python

from __future__ import division
from pprint import pprint
import sys
sys.path.insert(0, "/user/smarille/home/projects/proj-research/abs-soft-suite/Third_party_libraries/PALSE/PALSE-1.0/src")
from PALSE import *


if len(sys.argv) < 4:
    sys.exit("Usage: %s cluster_files {H, L} {res, atm}")
else:
    working_chain = sys.argv[2]

try:
    file_handler = open(sys.argv[1], "r")
except IOError:
    sys.exit("Could not open file: %s" % sys.argv[1])


# compare at residue level instead of atomic
if sys.argv[3] == "res":
    residue_level = True
elif sys.argv[3] == "atm":
    residue_level = False
else:
    sys.exit("Wrong argument, should be in: res, atm")


# for a given cluster
for line in file_handler:
    if line[0] == "#" or len(line.strip()) == 0:
        continue
    
    ids = line.strip().split(" ")

           
    # contacts for every structure
    # contains [PDB_ID, residue_sequence_number(IG), residue_name(IG), atom_name(IG), residue_sequence_number(Ag), residue_name(Ag), atom_name(Ag)]
    # each entry has to be compared to all the others (since we are inside a cluster)
    contact_dict = []

    # for all complexes in the cluster
    for file_id in ids:
        file_id = file_id.strip()
        result_dir = "results_%s" % file_id    

        intervor_interf_DB = PALSE_xml_DB()
     
        # get intervor results and check it worked
        intervor_interf_DB.load_from_directory(result_dir,"intervor_Ag%s-interfaces.xml" % working_chain)
        if len(intervor_interf_DB.database) == 0:
            continue

        #nb_contacts = intervor_interf_DB.get_leftmost_data_values_from_database_as_integer("Ag%s_interface_output/Ag%s_interface_statistics/number_of_contacts" % (working_chain,working_chain))[0]
        
        contacts = intervor_interf_DB.get_all_elements_from_database("Ag%sW_interface_output/Ag%sW_interface_details/connected_component/contacts" % (working_chain,working_chain))
        #contacts = intervor_interf_DB.get_all_elements_from_database("Ag%s_interface_output/Ag%s_interface_details/connected_component/contacts" % (working_chain,working_chain))

        # if we compare at residue level, many entries are redundant in the XML file
        # using a dictionary removes the redundancy
        if residue_level:
            contact_dict.append([file_id, set()])
        else:
            contact_dict.append([file_id, []])
            
        # retrieve and store all contacts
        for cons in contacts[0]:
            for con in cons.findall("contact"):
                try:
                    #part_1 = con.find("particle_1/particle_representation")
                    #part_2 = con.find("particle_2/particle_representation")
                    part_1 = con.find("particle_1")
                    part_2 = con.find("particle_2")
                    sys_index_1 = int(part_1.find("system_index").text)
                    sys_index_2 =  int(part_2.find("system_index").text)

                    # only IG Ag contacts are interesting 1-> L chain 2-> H chain, 3 -> Ag
                    if (sys_index_1 != 3 and sys_index_2 != 3):
                        continue

                    seq_nb_1 = part_1.find("residue_sequence_number").text
                    seq_nb_2 = part_2.find("residue_sequence_number").text
                    res_name_1 = part_1.find("residue_name").text
                    res_name_2 = part_2.find("residue_name").text
                    atm_name_1 = part_1.find("atom_name").text
                    atm_name_2 = part_2.find("atom_name").text
                    # atm_sn_1 = part_1.find("atom_serial_number").text
                    # atm_sn_2 = part_2.find("atom_serial_number").text


                    if residue_level:
                        # contact_dict[{0,1}] is for the IG side, and contact_dict[{2,3}] is for Ag side
                        if sys_index_1 == "3":
                            temp =  (seq_nb_2, res_name_2, seq_nb_1, res_name_1)
                            if temp not in contact_dict[-1][1]:
                                contact_dict[-1][1].add(temp)
                        else:
                            temp =  (seq_nb_1, res_name_1, seq_nb_2, res_name_2)
                            if temp not in contact_dict[-1][1]:
                                contact_dict[-1][1].add(temp)
                    else:
                       # contact_dict[{0,1,2}] is for the IG side, and contact_dict[{3,4,5}] is for Ag side
                        if sys_index_1 == "3":
                            contact_dict[-1][1].append([seq_nb_2, res_name_2, atm_name_2, seq_nb_1, res_name_1, atm_name_1])
                        else:
                            contact_dict[-1][1].append([seq_nb_1, res_name_1, atm_name_1, seq_nb_2, res_name_2, atm_name_2])

                except AttributeError:
                    print "Warning, exception Attribute error catched"
                    pass


    # ugly temporary section
    # just a workaround to make all pairwise comparisons of contacts
    # between all pairs of structures in the same cluster.
    if residue_level:
        index_list = [0,1,2,3]
    else:
        index_list = [0,1,2,3,4,5]

    # similarity indexed by pair of IDs
    sim_score = {}

    # ugly nested c-like pseudo-for loops :/ 
    i = j = 0
    while i < len(contact_dict) - 1:
        j = i + 1

        while j < len(contact_dict):
            # number of somilar contacts, unnormalised 
            temp_score = 0

            for cont_1 in contact_dict[i][1]:
                for cont_2 in contact_dict[j][1]:
                    same_contact = True                    

                    for k in index_list:
                        same_contact = same_contact and (cont_1[k] == cont_2[k])

                    if (same_contact):
                        temp_score += 1
            
            # normalise by the highest number of contacts between the two structures
            sim_score["%s_%s" % (contact_dict[i][0], contact_dict[j][0])] = temp_score / max(len(contact_dict[i][1]), len(contact_dict[j][1]))
            j += 1
        i += 1

    # print 
    for key, value in sim_score.items():
        print key +  " " + str(value)

    print


            
                
