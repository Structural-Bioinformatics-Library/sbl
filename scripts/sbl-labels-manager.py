#!/usr/bin/python

import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import pdb

class SBL_package_doc_manager:

    def __init__(self, options):
        self.options = options
        self.output_dir = "/tmp/sbl_doc"
        self.create_ackrc_sbl_file()


#i################################################################################
    def getenv(self, name):
        if not(name in os.environ.keys()):
            return "NULL"
        else:
            return os.environ.get(name)

#i################################################################################
    def create_ackrc_sbl_file(self):

        if not os.path.isfile("%s/ackrc_sbl.txt"):
            os.system("ack --create-ackrc > %s/ackrc_sbl.txt" % self.output_dir)
            fp = open("%s/ackrc_sbl.txt" % self.output_dir, "a")
            fp.write("--type-add=dox:ext:dox\n")
            fp.close()

#i################################################################################
    def replace_label(self):

        root_dir = self.getenv("SBL_DIR")
        if self.options.dir:
            root_dir = self.options.dir

        # query - replace
        if self.options.query and self.options.replace:
            find_exec_cmd = "find %s -name \"*.%s\" -exec perl -pi -e 's/%s/%s/' '{}' +"\
                      % (root_dir,  self.options.file_type, self.options.query, self.options.replace)
            print "Executing ",find_exec_cmd
            os.system(find_exec_cmd)
            
        # query: simple query to locate a label
        if self.options.query and not self.options.replace:
            ack_cmd = "ack --nocolor -i --ackrc %s/ackrc_sbl.txt --type=%s %s %s" % (self.output_dir, self.options.file_type, self.options.query,root_dir) 
            print ack_cmd
            
            for line in os.popen(ack_cmd).readlines():
                line = line[:-1]
                print line
            
        # dico of labels for packages, groups of applications, etc
        # dump into /tmp/sbl_doc/dico-labels.txt
        
        ## \sbl_start_package_user_manual{Buried_surface_area}
        #re_pack = re.compile(r'sbl_start_package_user_manual{(.*)}')
        re_group = re.compile("\\\\defgroup\s+(\S+)\s+(.+)")
        re_page = re.compile("\\\\page\s+(\S+)\s+(.+)")
        re_pack = re.compile("/sbl/([^/]+)/.*sbl_start_package_user_manual{(.*)}")


        if self.options.package_labels:

            fp = open("%s/sbl-dico-labels.txt" % self.output_dir, "w")

            #High level:
            fp.write("#High Level Labels\n\n")

            ack_cmd = "ack --nocolor  --ackrc %s/ackrc_sbl.txt --type=dox -i \"defgroup\" %s/doc/SBL" % (self.output_dir, self.getenv("SBL_DIR"))
            print ack_cmd

            for line in os.popen(ack_cmd).readlines():
                line = line[:-1]
                rem_group = re_group.search(line)
                if rem_group:
                    fill_blank = ""
                    for i in range(50 - len(rem_group.group(2))):
                        fill_blank += " "
                    fp.write("%s%s%s\n" % (rem_group.group(2), fill_blank, rem_group.group(1)))

            ack_cmd = "ack --nocolor  --ackrc %s/ackrc_sbl.txt --type=dox -i \"page\" %s/doc/SBL" % (self.output_dir, self.getenv("SBL_DIR"))
            print ack_cmd

            for line in os.popen(ack_cmd).readlines():
                line = line[:-1]
                
                rem_page = re_page.search(line)
                if rem_page:
                    fill_blank = ""
                    for i in range(50 - len(rem_page.group(2))):
                        fill_blank += " "
                    fp.write("%s%s%s\n" % (rem_page.group(2), fill_blank, rem_page.group(1)))
            


            
            #Package level:
            fp.write("\n#Package Level Labels\n\n")

            ack_cmd = "ack --nocolor -i --ackrc %s/ackrc_sbl.txt --type=dox sbl_start_package_user_manual %s" % (self.output_dir, root_dir)
            print ack_cmd

            classified_packages = {}

            for line in os.popen(ack_cmd).readlines():
                line = line[:-1]
                #print line
                # \sbl_start_package_user_manual{ParticleAnnotator}

                # http://stackoverflow.com/questions/7491604/python-regex-capture-only-certain-text
                rem_pack = re_pack.search(line)
                if rem_pack:
                    if rem_pack.group(1) not in classified_packages.keys():
                        classified_packages[rem_pack.group(1)] = []
                    classified_packages[rem_pack.group(1)].append(rem_pack.group(2))


            for key in classified_packages.keys():
                fp.write("\n%s\n\n" % (key))
                for value in classified_packages[key]:
                    fp.write("   %s\n" % (value))
            fp.close()

            print "Output labels in %s/sbl-dico-labels.txt" % self.output_dir


#i################################################################################
    def run(self):

        self.replace_label()
        

# main
#i################################################################################
parser = OptionParser()

parser.add_option("-d", dest="dir", help="Root directory to run the query replace")
parser.add_option("-t", dest="file_type", default="dox", help="File type on which queries and replaces are done (default is dox)")

parser.add_option("-q", dest="query", help="String:query")
parser.add_option("-r", dest="replace", help="String:replace")

parser.add_option("-p", dest="package_labels", action="store_true", help="Reset the dico of package labels")
parser.add_option("-l", dest="low_level_labels", action="store_true", help="Create one file per package and list the labels referenced in the corresponding user's manual")

# parser.add_option("-c", dest="cleaning", action="store_true", help="Clean the documentation before running.")


(options, args) = parser.parse_args()

manager = SBL_package_doc_manager(options)
manager.run()
