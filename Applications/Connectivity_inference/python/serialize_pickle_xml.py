#!/usr/bin/python

#http://www.picklingtools.com/html/xmldoc.html#xml-support-new-in-picklingtools-1-3-0
# section: Python Tools: XMLDumper

# lib : http://www.picklingtools.com/
# to use: 
# setenv PYTHONPATH ${PYTHONPATH}:${HOME}/Download/toto/PicklingTools151Release/Python


import xmldumper
import sys    # for sys.stdout

from xmldumper import *

#command line option parser
from optparse import OptionParser

from Connectivity_inference_data_structures import *

'''
# Demonstrative example
more = {"a":1, "b":2}
example = { 'a':1, 'b':2.2, 'c':'three' , 'd':more}

print "Dumping into stdout"
xd = XMLDumper(sys.stdout)      # dump XML to stdout
xd.XMLDumpKeyValue('top', example)

print "\nDumping into file"
fp = open("titi.xml", "w")
xd = XMLDumper(fp)      # dump XML to file
xd.XMLDumpKeyValue('top', example)
fp.close()
'''


## generate dictionary to help generate xml format output
def generate_dictionary(list_alpha, list_roc_cvg_score_tuple, pool_size, nb_missed_contacts, list_soln_tuple, foutput_string):
    
    dictionary_xml = {}
    rem_file = MCI_regex.re_file.match(foutput_string)
    max_oligo_size = 0; mode = ""
    if rem_file:
        max_oligo_size = rem_file.group(1)
        mode           = rem_file.group(2)      
    
    #Extract mode from the foutput_string
    
    dictionary_xml['system']         = 'yeast-exosome'
    dictionary_xml['max_oligo_size'] = max_oligo_size
    dictionary_xml['pool_size']      = pool_size
    dictionary_xml['missed_size']    = nb_missed_contacts
    dictionary_xml['mode']           = mode
    
    dictionary_alpha = {}
    for i in range(len(list_alpha)):
        key = 'alpha%s'%(i+1)
        dictionary_alpha[key] = {'alpha_value':list_alpha[i], 'roc_cvg_score_tuple':str(list_roc_cvg_score_tuple[i]), 'soln_tuple':str(list_soln_tuple[i])}
    
    dictionary_xml['stats'] = dictionary_alpha
    
    return dictionary_xml
    
    


## Input 'dictionary' is dumped into a file 'fout' in an xml format
def dump_output_into_xml_format(dictionary, fout):
    
    fp = open(fout, "w")
    xd = XMLDumper(fp)      # dump XML to file
    # xd.XMLDumpKeyValue('top', example)
    xd.XMLDumpKeyValue('top', dictionary)
    fp.close()

    

    
