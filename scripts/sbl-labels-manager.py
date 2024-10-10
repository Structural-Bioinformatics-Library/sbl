#!/usr/bin/env python3

import re  #regular expressions
import sys #misc system
import os
from optparse import OptionParser
import pdb


class SBL_labels_doc_manager:

#i################################################################################
    def __init__(self, options):

        self.options = options

        self.output_dir = self.__getenv__("SBL_DIR_DOC")
        if self.output_dir in "NULL":
            self.output_dir = "/tmp/sbl_doc"


        self.root_dir = self.__getenv__("SBL_DIR")
        if self.options.root_dir:
            self.root_dir = options.root_dir

        self.__create_ackrc_sbl_file__()
        self.re_label_group = re.compile(r"\\defgroup\s+(\S+)\s+(.+)")
        self.re_label_page = re.compile(r"\\page\s+(\S+)\s+(.+)")
        self.re_label_package = re.compile("/sbl/([^/]+)/.*sbl_start_package_user_manual{(.*)}")

#i################################################################################
    def __create_ackrc_sbl_file__(self):

        if not os.path.isfile("%s/ackrc_sbl.txt"):
            os.system("ack --create-ackrc > %s/ackrc_sbl.txt" % self.output_dir)
            fp = open("%s/ackrc_sbl.txt" % self.output_dir, "a")
            fp.write("--type-add=dox:ext:dox\n")
            fp.close()

#i################################################################################
    def __get_ack_command__(self, file_type, query, is_colored):

        if is_colored:
            return "ack -i --color --ackrc %s/ackrc_sbl.txt --type=%s %s %s" % (self.output_dir, file_type, query, self.root_dir)
        else:
            return "ack -i --nocolor --ackrc %s/ackrc_sbl.txt --type=%s %s %s" % (self.output_dir, file_type, query, self.root_dir)

#i################################################################################
    def __getenv__(self, name):
        if not(name in os.environ.keys()):
            return "NULL"
        else:
            return os.environ.get(name)

#i################################################################################

    def __query__(self, file_type, query):

        # query: simple query to locate a label
        print(self.__get_ack_command__(file_type, query, True))

        for line in os.popen(self.__get_ack_command__(file_type, query, True)).readlines():
            line = line[:-1]
            print(line)


#i################################################################################
    def __replace__(self, file_type, query, replace):

        find_exec_cmd = "find %s -name \"*.%s\" -exec perl -pi -e 's/%s/%s/' '{}' +"\
                    % (self.root_dir,  file_type, query, replace)
        print("Executing ",find_exec_cmd)
        if not self.options.dry:
            sys.exit()
            os.system(find_exec_cmd)

#i################################################################################
    def __make_reference_title_dictionary_line__(self, reference, title, command, fp):

        fill_blank = ""
        for i in range(100 - len(command + "{" + title + "}")):
            fill_blank += " "
        fp.write("%s{%s}%s%s\n" % (command, title, fill_blank, reference))

#i################################################################################
    def __make_labels_dictionary_name__(self, name, fp):

        title = "### Labels: " + name + " ###"
        fill_sharp = ""
        for i in range(len(title)):
            fill_sharp += "#"
        fp.write("%s\n" % fill_sharp)
        fp.write("%s\n" % title)
        fp.write("%s\n\n" % fill_sharp)

#i################################################################################
    def __make_dictionary_for_terminology__(self, fp):


        in_fp = open("%s/doc/SBL/sbl-terminology.dox" % self.root_dir, "r")

        self.__make_labels_dictionary_name__("terminology", fp)

        for line in in_fp:
            rem_terminology = re.search(r'\\s?u?b?section\s+([-\w]+)\s+(.*)', line)
            if rem_terminology:
                reference = "\\sbl_ref " + rem_terminology.group(1)
                title = rem_terminology.group(2)
                fill_blank = ""
                for i in range(100 - len(reference)):
                    fill_blank += " "
                fp.write("%s%s%s\n" % (reference, fill_blank, title))
        in_fp.close()

        fp.write("\n")

#i################################################################################
    def __make_dictionary_for_programs__(self, fp):


        in_fp = open("%s/doc/SBL/Doxyfile" % self.root_dir, "r")

        self.__make_labels_dictionary_name__("programs", fp)

        for line in in_fp:
            rem_program = re.search(r'ALIASES\s+\+=\s*\"(.+)=\\sbl_exe\{\s*(.+)\s*\}\s*\"', line)
            if rem_program:
                command = "\\" + rem_program.group(1)
                reference = rem_program.group(2)
                fill_blank = ""
                for i in range(100 - len(command)):
                    fill_blank += " "
                fp.write("%s%s%s\n" % (command, fill_blank, reference))
        in_fp.close()

        fp.write("\n")

#i################################################################################
    def __make_dictionary_for_groups__(self, fp):

        self.__make_labels_dictionary_name__("groups", fp)

        print(self.__get_ack_command__("dox", "\"defgroup\"", False))

        #For each doxygen file defining a group, get the label of the group and its title, then write it on the file
        for line in os.popen( self.__get_ack_command__("dox", "\"defgroup\"", False)).readlines():
            line = line[:-1]
            rem_label_group = self.re_label_group.search(line)
            if rem_label_group:
                self.__make_reference_title_dictionary_line__(rem_label_group.group(2), rem_label_group.group(1), "\\sbl_ref", fp)

        fp.write("\n")
#i################################################################################
    def __make_dictionary_for_pages__(self, fp):

        self.__make_labels_dictionary_name__("pages", fp)

        print(self.__get_ack_command__("dox", "\"page\"", False))

        #For each doxygen file containing a page, get the label of the page and its title, then write it on the file
        for line in os.popen(self.__get_ack_command__("dox", "\"page\"", False)).readlines():
            line = line[:-1]

            rem_label_page = self.re_label_page.search(line)
            if rem_label_page:
                self.__make_reference_title_dictionary_line__(rem_label_page.group(2), rem_label_page.group(1), "\\sbl_ref", fp)

        fp.write("\n")

#i################################################################################
    def __make_dictionary_for_packages__(self, fp):

        print(self.__get_ack_command__("dox", "sbl_start_package_user_manual", False))

        classified_packages = {}

        #For each doxygen file that is a User Manual, search for the name of the package and classify it following its part (Core, Applications or Models)
        for line in os.popen(self.__get_ack_command__("dox", "sbl_start_package_user_manual", False)).readlines():
            line = line[:-1]
            rem_label_package = self.re_label_package.search(line)
            if rem_label_package:
                if rem_label_package.group(1) not in classified_packages.keys():
                    classified_packages[rem_label_package.group(1)] = []
                classified_packages[rem_label_package.group(1)].append(rem_label_package.group(2))


        #For each part, write in the file all the packages of this part in the format title   reference (even if reference==title)
        for key in classified_packages.keys():
            self.__make_labels_dictionary_name__("%s packages" % key, fp)
            for value in classified_packages[key]:
                self.__make_reference_title_dictionary_line__(value, value, "\\sbl_ref_package", fp)
            fp.write("\n")

#i################################################################################
    def __make_dictionary__(self):

        fp = open("%s/sbl-dico-labels.txt" % self.output_dir, "w")

        self.__make_dictionary_for_pages__(fp)
        self.__make_dictionary_for_groups__(fp)
        self.__make_dictionary_for_terminology__(fp)
        self.__make_dictionary_for_packages__(fp)
        self.__make_dictionary_for_programs__(fp)

        fp.close()

        print("Output labels in %s/sbl-dico-labels.txt" % self.output_dir)

#i################################################################################
#i################################################################################
#i################################################################################

    def run(self):

        if self.options.query:
            if self.options.replace:
                self.__replace__(self.options.file_type, self.options.query, self.options.replace)
            else:
                self.__query__(self.options.file_type, self.options.query)

        if self.options.package_labels:
            self.__make_dictionary__()


# main
#i################################################################################
parser = OptionParser()

parser.add_option("-d", dest="root_dir", help="Root directory to run the query replace")
parser.add_option("-t", dest="file_type", default="dox", help="File type on which queries and replaces are done (default is dox)")

parser.add_option("-q", dest="query", help="String:query")
parser.add_option("-r", dest="replace", help="String:replace")

parser.add_option("-p", dest="package_labels", action="store_true", help="Recompute the dictionary of labels for packages")

parser.add_option("--dry", dest="dry", action="store_true", default=False, help="Show cmd but do not execute it")

(options, args) = parser.parse_args()

manager = SBL_labels_doc_manager(options)
manager.run()
