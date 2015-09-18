#!/usr/bin/python

import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import pdb
import fnmatch

class License_header_maker:

    def make_license_header_for_file(self, license_header, source_file, is_hpp):

        lines = []
        in_file = open(license_header, "r")
        for line in in_file:
            if not is_hpp:
                line = re.sub(r'^//', "#", line)
            lines.append(line)
        in_file.close()

        out_file = open(source_file, "r")
        for line in out_file:
            if re.search(r'//\ This\ file\ is\ part\ of\ the\ STRUCTURAL\ BIOINFORMATICS\ LIBRARY\ \(SBL,\ see\ http://sbl\.inria\.fr\)', line):
                return False
            else:            
                lines.append(line)
        out_file.close()

        out_file = open(source_file, "w")
        for line in lines:
            out_file.write(line)
        out_file.close()

        print "-- %s" % source_file

        return True

    def make_license_header_for_folder(self, license_header, folder):

        matches = []
        i = 0
        for root, dirnames, filenames in os.walk(folder):
          for filename in fnmatch.filter(filenames, '*.hpp'):
              if self.make_license_header_for_file(license_header, os.path.join(root, filename), True):
                  i += 1
          for filename in fnmatch.filter(filenames, '*.py'):
              if self.make_license_header_for_file(license_header, os.path.join(root, filename), False):
                  i += 1
        
        print "Adding headers on %d files" % i

    def __getenv__(self, name):
        if not(name in os.environ.keys()):
            return "NULL"
        else:
            return os.environ.get(name)

    def __get_file_root__(self, relative_filepath):
        if os.path.isfile("/usr/include/%s" % relative_filepath):
            return "/usr/include"
        elif os.path.isfile("/usr/local/include/%s" % relative_filepath):
            return "/usr/local/include"
        elif os.path.isfile("/opt/local/include/%s" % relative_filepath):
            return "/opt/local/include"
        elif re.search(r'^CGAL/', relative_filepath) and self.__getenv__("CGAL_DIR") not in "NULL":
            return "%s/include" % (self.__getenv__("CGAL_DIR"))
        elif re.search(r'^boost/', relative_filepath) and self.__getenv__("BOOST_ROOT_DIR") not in "NULL":
            return "%s/include" % (self.__getenv__("BOOST_ROOT_DIR"))
        else:
            return "NULL"

    def __get_max_filepath_length__(self, files):

        maximum = 0
        for f in files:
            if len(f) > maximum:
                maximum = len(f)
        return maximum

    def list_licenses_of_dependencies(self, directory):

        #Look for global includes
        cmd = "grep -R '#include <.*>' %s -h --include=\"*hpp\" --include=\"*cpp\"> all_dependencies.txt;" % directory
        os.system(cmd)

        #Store global includes in a list and sort them
        fp = open("all_dependencies.txt", "r")
        include_files = []
        for line in fp:
            rem_include = re.search(r'#include <(.*)>', line)
            if rem_include:
                include_files.append(rem_include.group(1))
        fp.close()

        #Process for the different includes and turn them into path to files
        sorted_files = sorted(set(include_files))
        roots = []
        files = []
        for f in sorted_files:
            rem_sbl = re.search(r'^SBL', f)
            if not rem_sbl:
                roots.append(self.__get_file_root__(f))
                files.append(f)

        #For each found file, look for its license
        lgpls = []
        gpls = []
        bsls = []
        mpls = []
        fbsds = []
        apples = []
        other_licenses = []
        authors = {}
        max_filepath_length = self.__get_max_filepath_length__(files)
        i = 0
        for i in range(len(files)):
            if roots[i] in "NULL":
                continue
            fp = open("%s/%s" % (roots[i], files[i]), "r")
            found = False
            found_partially = False
            for line in fp:
                if found_partially:
                    if rem_bsl_2 and re.search(r'License', line):
                        bsls.append(files[i])
                        found = True
                        found_partially = False
                    if rem_bsl_3 and re.search(r'Software\ License', line):
                        bsls.append(files[i])
                        found = True
                        found_partially = False
                    if rem_mpl_2 and re.search(r'License', line):
                        mpls.append(files[i])
                        found =True
                        found_partially= False
                    if rem_mpl_3 and re.search(r'Public\ License', line):
                        mpls.append(files[i])
                        found =True
                        found_partially= False
                    continue

                rem_authors = re.search(r'Author\(s\)\s*:\s*(.*)', line)
                rem_copyrights = re.search(r'Copyright\s*(.*)', line)
                rem_lgpl = re.search(r'Lesser\ General\ Public\ License', line)
                rem_gpl = re.search(r'General\ Public\ License', line)
                rem_bsl = re.search(r'Boost\ Software\ License', line)
                rem_bsl_2 = re.search(r'Boost\ Software\ *$', line)
                rem_bsl_3 = re.search(r'Boost\ *$', line)
                rem_mpl = re.search(r'Mozilla\ Public\ License', line)
                rem_mpl_2 = re.search(r'Mozilla\ Public\ *$', line)
                rem_mpl_3 = re.search(r'Mozilla\ *$', line)
                rem_fbsd = re.search(r'FreeBSD', line)
                rem_apple = re.search(r'APPLE_LICENSE_HEADER_START', line)

                if rem_authors:
                    if files[i] not in authors.keys():
                        authors[files[i]] = [rem_authors.group(1)]
                    else:
                        authors[files[i]].append(rem_authors.group(1))
                if rem_copyrights:
                    if files[i] not in authors.keys():
                        authors[files[i]] = [rem_copyrights.group(1)]
                    else:
                        authors[files[i]].append(rem_copyrights.group(1))
                if rem_lgpl:
                    lgpls.append(files[i])
                    found = True
                elif rem_apple:
                    apples.append(files[i])
                    found = True
                elif rem_gpl:
                    gpls.append(files[i])
                    found = True
                elif rem_bsl:
                    bsls.append(files[i])
                    found = True
                elif rem_fbsd:
                    fbsds.append(files[i])
                    found = True
                elif rem_mpl:
                    mpls.append(files[i])
                    found = True
                elif rem_bsl_3 or rem_bsl_2 or rem_mpl_2 or rem_mpl_3:
                    found_partially = True
            fp.close()
            if not found:
                other_licenses.append(files[i])

        #Print for each type of license the corresponding files:
        print("LGPL:\n")
        for f in lgpls:
            str = " -- %s" % f
            for i in range(max_filepath_length + 2 - len(f)):
                str += " "
            if f in authors.keys():
                for auth in authors[f]:
                    str += "%s " % auth
            else:
                str += "no author found"
            print(str)
        print("Total: %d" % len(lgpls))

        print("\nGPL:\n")     
        for f in gpls:
            str = " -- %s" % f
            for i in range(max_filepath_length + 2 - len(f)):
                str += " "

            if f in authors.keys():
                for auth in authors[f]:
                    str+= "%s " % auth
            else:
                str += "no author found"
            print(str)
        print("Total: %d" % len(gpls))

        print("\nFree BSD:\n")
        for f in fbsds:
            str = " -- %s" % f
            for i in range(max_filepath_length + 2 - len(f)):
                str += " "

            if f in authors.keys():
                for auth in authors[f]:
                    str+= "%s " % auth
            else:
                str += "no author found"
            print(str)
        print("Total: %d" % len(fbsds))

        print("\nApple Public Source License:\n")
        for f in apples:
            str = " -- %s" % f
            for i in range(max_filepath_length + 2 - len(f)):
                str += " "

            if f in authors.keys():
                for auth in authors[f]:
                    str+= "%s " % auth
            else:
                str += "no author found"
            print(str)
        print("Total: %d" % len(apples))

        print("\nBoost Software License:\n")
        for f in bsls:
            str = " -- %s" % f
            for i in range(max_filepath_length + 2 - len(f)):
                str += " "

            if f in authors.keys():
                for auth in authors[f]:
                    str+= "%s " % auth
            else:
                str += "no author found"
            print(str)
        print("Total: %d" % len(bsls))

        print("\nMozilla Public License:\n")
        for f in mpls:
            str = " -- %s" % f
            for i in range(max_filepath_length + 2 - len(f)):
                str += " "

            if f in authors.keys():
                for auth in authors[f]:
                    str+= "%s " % auth
            else:
                str += "no author found"
            print(str)
        print("Total: %d" % len(mpls))

        print("\nNot found license:\n")
        for f in other_licenses:
            str = " -- %s" % f
            for i in range(max_filepath_length + 2 - len(f)):
                str += " "

            if f in authors.keys():
                for auth in authors[f]:
                    str+= "%s " % auth
            else:
                str += "no author found"
            print(str)
        print("Total: %d" % len(other_licenses))

# main
#i################################################################################

parser = OptionParser()
parser.add_option("-l", dest="license_header", type="string", help="Path to the license header")
parser.add_option("-d", dest="directory", type="string", help="Directory to visit recursevely for adding the headers")
parser.add_option("-L", dest="list", type="string", help="List the licenses of dependencies of files in a given directory")

(options, args) = parser.parse_args()

if options.license_header and options.directory:
    License_header_maker().make_license_header_for_folder(options.license_header, options.directory)
if options.list:
    License_header_maker().list_licenses_of_dependencies(options.list)


