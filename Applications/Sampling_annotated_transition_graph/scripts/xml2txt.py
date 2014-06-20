#! /usr/bin/python

import os
import os.path
import sys
import re
from optparse import OptionParser
from PALSE    import *

class XML_to_txt:

    def __prepare_tmp_dir__(self, filename):

        os.system("mkdir tmp_xml2txt");
        os.system("cp %s tmp_xml2txt" % filename);
        os.chdir("tmp_xml2txt")

    def __clear_tmp_dir__(self):

        os.chdir("..")
        os.system("rm -rf tmp_xml2txt");
     
    def __get_stem__(self, filename):

        rem_stem = re.search(r'/?([^/]+)\.xml', filename)
        if rem_stem:
            return rem_stem.group(1)
        else:
            print "Error: Not a xml file !"
            exit(-1)

    def __get_source_file_path__(self, data_base):
        file_name = data_base.get_all_data_values_from_database("source")[0][0]
        file_name = os.path.abspath(file_name)
        dir_name =  os.path.split(file_name)[0];
        rem_dir = re.search(r'(.*)tmp_xml2txt', dir_name)
        file_name = os.path.join(rem_dir.group(1), os.path.split(file_name)[1])

        return os.path.abspath(file_name)

    def __get_mins__(self, data_base):
        return data_base.get_all_data_values_from_database("min/E", float)[0]

    def __report_mins__(self, mins, stem, source):

        fp = open("../%s_energies.txt" % stem, "w")
        fp.write("%s\n" % source)
        for i in range(len(mins)):
            fp.write("%.10f\n" % (mins[i]))
        fp.close()

    def __get_ts__(self, data_base):
        energies = data_base.get_all_data_values_from_database("ts/E", float)[0]
        mins1 = data_base.get_all_data_values_from_database("ts/m0", int)[0]
        mins2 = data_base.get_all_data_values_from_database("ts/m1", int)[0]

        ts = []
        for i in range(len(energies)):
            ts.append([mins1[i], mins2[i], energies[i]])

        return ts

    def __report_ts__(self, ts, stem, source):

        fp = open("../%s_energies.txt" % stem, "w")
        fp.write("%s\n" % source)
        for i in range(len(ts)):
            fp.write("%d %d %.10f\n" % (ts[i][0], ts[i][1], ts [i][2]))
        fp.close()

    def convert_mins(self, filename):

        self.__prepare_tmp_dir__(filename)

        data_base = PALSE_xml_DB()
        data_base.load_from_directory(".")
        
        self.__report_mins__(self.__get_mins__(data_base), self.__get_stem__(filename), self.__get_source_file_path__(data_base))

        self.__clear_tmp_dir__()


    def convert_ts(self, filename):

        self.__prepare_tmp_dir__(filename)

        data_base = PALSE_xml_DB()
        data_base.load_from_directory(".")
        
        self.__report_ts__(self.__get_ts__(data_base), self.__get_stem__(filename), self.__get_source_file_path__(data_base))

        self.__clear_tmp_dir__()




## parsing the command line
 #i################################################################################

parser = OptionParser()

parser.add_option("-f", "--filename", dest="filename", help="XML file name to convert")
parser.add_option("-m", "--mode", dest="mode", help="mode of convertion: min or ts")

## Main
#i################################################################################
(options, args) = parser.parse_args()

if options.filename:
    if options.mode in "ts":
        XML_to_txt().convert_ts(options.filename)
    elif options.mode in "min":
        XML_to_txt().convert_mins(options.filename)
