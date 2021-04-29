
# -*- coding: utf-8 -*-
"""
Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
All rights reserved.

This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
to use this file for non-commercial research purposes only.
This file remains at your institution and is not published, distributed, 
or otherwise transferred or made available to other than institution employees
and students involved in research under your supervision.

NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).

This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
and fitness for a particular purpose are disclaimed.

You should have received a copy of the license along with SBL (see LICENSE.txt). 
If not, see <http://sbl.inria.fr/license>

Author(s)     : Deepesh Agarwal <ag.deepesh@gmail.com> 
                Coudert David <David.Coudert@inria.fr>
                Molle-caillouet Christelle <Christelle.Molle-Caillouet@inria.fr>
                Frederic Cazals <Frederic.Cazals@inria.fr>
              
"""


# To import set of contacts
from Connectivity_inference_data_structures import MCI_set_of_contacts

# counts for edges in 3 solution sets
alpha_0 =   { "(a,b)": 1, "(b,c)": 3};
alpha_0dot5 = { "(a,b)": 1, "(b,c)": 3};
alpha_1 =   { "(a,b)": 1, "(b,c)": 3};

contact_counts_maps = [alpha_0, alpha_0dot5, alpha_1];

def get_set_of_contacts(contact_count_map):
    set_of_contacts = set()
    for tuple in contact_count_map.items():
        #contact_str = "(%s,%s)" % (tuple[0][0],tuple[0][1])
        set_of_contacts.add(tuple[0])
        
    return set_of_contacts

def extract_all_contacts(contact_counts_maps):
    
    set_of_all_contacts = set()
    
    for map in contact_counts_maps:
        
        if len(set_of_all_contacts)==0:
            set_of_all_contacts=get_set_of_contacts(map)
        else:
            set_of_all_contacts = set_of_all_contacts.union(get_set_of_contacts(map))
    
    return list(set_of_all_contacts)


def get_format_string(alphas_list):
    columns = "| l |"
    
    for i in range(0, len(alphas_list)):
        columns += "r|"
            
    #columns += "|"
    return columns

def get_table_header_beg(alphas_list):

    str = "{\\Large \n \\centering \n \\begin{longtable}{%s}\n" % get_format_string(alphas_list)
    str += "\\hline\n"
    return str

# one row == one contact
# one column: one count if it is non null
# one row == one alpha
# one column == one contact
# retrieve counts for contact in all solution sets
def get_body_line(contact, contact_counts_maps, set_of_ref_contacts, alphas_list):
    
    line_str_suffix = ""
    map_index       = 0
    contact_chosen  = False
    for map in contact_counts_maps:
        if contact in map.keys():
            line_str_suffix += " & %s "%(map[contact])
            if alphas_list[map_index] > 0: contact_chosen = True
        else: #this contact does not exist in this solution
            line_str_suffix += " & "
        map_index += 1        
    #for loop ends
        
    if len(set_of_ref_contacts) != 0 and (contact not in set_of_ref_contacts):
        if contact_chosen: 
            contact_str = "\\color{orange}{(%s,%s)}"%(contact[0],contact[1])
        else:
            contact_str = "\\color{red}{(%s,%s)}"%(contact[0],contact[1])
    else:
        contact_str = "(%s,%s)"%(contact[0],contact[1])
    
    line_str = ""
    line_str += "%s " %(contact_str)
    
    line_str += line_str_suffix
    
    line_str += "\\\\ \n \\hline\n"
    return line_str


# todo: call the previous function in a loop for all contacts
def get_table_body(contact_counts_maps, list_nb_sol, list_soln_size, alphas_list, set_of_ref_contacts):
    L_of_all_contacts = extract_all_contacts(contact_counts_maps)
    table_body_str = ""
    
    #concatenate alpha values
    table_body_str += "alpha value "
    for alpha in alphas_list:
        table_body_str += "& %s"%alpha
        
    table_body_str += "\\\\\n\\hline\\hline\n"
    
    #concatenate nb of solutions
    table_body_str += "\#solutions "
    for nbsol in list_nb_sol:
        table_body_str += "& %s" %nbsol
    
    table_body_str += "\\\\\n\\hline\\hline\n"
    table_body_str += "$\\precisionMILPRefSol{\\Cref}{\\solSetMILP}$ "
    for i in range(len(list_nb_sol)):
        table_body_str += "&  "

    table_body_str += "\\\\\n\\hline\n"

    table_body_str += "$\\precisionMILPRefSol{\\Cref}{\\solSetConsMILP}$ "
    
    for i in range(len(list_nb_sol)):
        table_body_str += "&  "

    table_body_str += "\\\\\n\\hline\n"

    table_body_str += "soln size"
    
    for solnsize in list_soln_size:
        table_body_str += "& %s" %solnsize

    table_body_str += "\\\\\n\\hline\\hline\n"
    table_body_str += "\\multicolumn{5}{|c|}{Contact count}\\\\\n\\hline\n"
    #concatenate contact count for each alpha value
    L_of_all_contacts.sort()
    
    for contact in L_of_all_contacts:
        line_str = get_body_line(contact, contact_counts_maps, set_of_ref_contacts,alphas_list)
        table_body_str += line_str
            
    #print "table_body_str", table_body_str
    return table_body_str

def get_table_header_end():
    return "\\end{longtable}}"

def dump_table(list_contact_counts_map, list_nb_sol, list_soln_size, alphas_list, ftable, fname_ref_data):
    
    set_of_contacts            = MCI_set_of_contacts([])
    if fname_ref_data != "no-ref-data":
        ref_contacts_set = set_of_contacts.get_contacts_from_file(fname_ref_data)
    else:
        ref_contacts_set = set()
    
        
    str = "%\\documentclass{article}\n%\\usepackage{longtable}\n%\\usepackage{xcolor}\n\n%\\begin{document}\n\n"
    str +=  get_table_header_beg(alphas_list)
    str += get_table_body(list_contact_counts_map,list_nb_sol, list_soln_size, alphas_list, ref_contacts_set)
    str += get_table_header_end()
    str += "\n%\\end{document}\n\n"
    #print str
    
    tex_fp = open(ftable, "w")
    tex_fp.write(str)
    tex_fp.close()

#dump_table(list_contact_count_maps)


def edge(u,v):
    """
    This method is to be consistent with global assumption that for an
    edge e=(u,v) we have u<v.
    """
    return (u,v) if u<v else (v,u)
    


