# -*- coding: utf-8 -*-
# A wrapper for the SQLITE3 Data bases (Uniprot or NCBI)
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

Author(s)     : Romain Tetley <romaintetley@gmail.com> 
                Frederic Cazals <Frederic.Cazals@inria.fr>
"""
import sys
import sqlite3

##\sbl_add_package_main_class{DB_manipulator, SBL::DB_manipulators::Uniprot_wrapper,
#Undefined,
#\details Undefined.
#}
class Uniprot_wrapper:

    def __init__(self, db_path):
        self.__db_path__ = db_path
        self.__conn__ = sqlite3.connect(self.__db_path__)

    # def __del__(self):
    #     self.__conn__.close()

    def get_fasta_sequence(self, accession_code):
        cursor = self.__conn__.cursor()
        command = "SELECT fasta FROM uniprot WHERE accession = '%s'" % accession_code
        cursor.execute(command)
        result = cursor.fetchone()
        cursor.close()
        if result:
            return result[0]
        else:
            print "Problem: %s" % accession_code
            return ""

    def get_ncbi_taxid(self, accession_code):
        cursor = self.__conn__.cursor()
        command = "SELECT ncbi_taxid FROM uniprot WHERE accession = '%s'" % accession_code
        cursor.execute(command)
        result = cursor.fetchone()
        cursor.close()
        if result:
            return result[0]
        else:
            print "Problem: %s" % accession_code
            return ""

##\sbl_add_package_main_class{DB_manipulator, SBL::DB_manipulators::NCBI_wrapper,
#  Undefined,
#  \details Undefined.
#}
class NCBI_wrapper:

    def __init__(self, db_path):
        self.__db_path__ = db_path
        self.__conn__ = sqlite3.connect(self.__db_path__)

    def __del__(self):
        self.__conn__.close()

    def get_name(self, taxid): 
        cursor = self.__conn__.cursor()
        command = "SELECT name FROM ncbi_tree WHERE ncbi_taxid = %s" % taxid
        cursor.execute(command)
        result = cursor.fetchone()
        cursor.close()
        if result:
            return result[0]
        else:
            print "Problem: %s" % taxid
            return ""

    def get_rank(self, taxid):
        cursor = self.__conn__.cursor()
        command = "SELECT rank FROM ncbi_tree WHERE ncbi_taxid = %s" % taxid
        cursor.execute(command)
        result = cursor.fetchone()
        cursor.close()
        if result:
            return result[0]
        else:
            print "Problem: %s" % taxid
            return ""

    def get_parent(self, taxid):
        cursor = self.__conn__.cursor()
        command = "SELECT parent FROM ncbi_tree WHERE ncbi_taxid = %s" % taxid
        cursor.execute(command)
        result = cursor.fetchone()
        cursor.close()
        if result:
            return result[0]
        else:
            print "Problem: %s" % taxid
            return ""
