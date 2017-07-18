# A wrapper for the SQLITE3 Data bases (Uniprot or NCBI) 
import sys
import sqlite3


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
