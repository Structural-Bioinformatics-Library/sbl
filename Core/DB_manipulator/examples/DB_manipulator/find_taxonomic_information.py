#! /usr/bin/python

# Example code for the DB_manipulators package.
# Parses an input file and returns the species to the corresponding accession codes

from SBL import DB_manipulators
from DB_manipulators import *
from optparse import OptionParser



          
## Accessing environment variable
##--------------------------------------------------------------------------------
def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)    
  
parser = OptionParser()

# fetch the accession codes in a file
parser.add_option("f", "--file", dest="file_name", type="string", help="Input a file containing a list of Uniprot accession codes.")

#this script assumes the databases have been created and environment variables
#which link to them have been instantiated
uniprot_dir = getenv_or_die("UNIPROT_DIR")
ncbi_dir = getenv_or_die("NCBI_DIR")


(options, args) = parser.parse_args()

if (not options.file_name):
    sys.exit("You must provide an input file containing accession codes...")
else:
    uni = Uniprot_wrapper(uniprot_dir)
    ncbi = NCBI_wrapper(ncbi_dir)
    accesion_file = open(accession_file)
    for accession in accession_file:
        taxid = uni.get_ncbi_taxid(accession)
        name = ncbi.get_name(taxid)
        rank = ncbi.get_rank(taxid)
        print "Prot: %s, Rank: %s, Name: %s" % (accession, rank, name)
