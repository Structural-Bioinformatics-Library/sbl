#! /usr/bin/python

# A script to instantiate the SQLite3 versions of the Uniprot and Ncbi databases

import sqlite3
from xml.etree import ElementTree as ET
from optparse import OptionParser
import sys #misc system

def create_UNIPROT_db(uniprot_dir, output_path):

    #a dictionary to convert the Uniprot feature keys to acceptable inputs for the SBL annotations
    feature_key_dict = {"initiator methionine" : "IMethionine", 
                        "signal peptide" : "SPeptide",
                        "transit peptide" : "TPeptide",
                        "propeptide" : "Propeptide",
                        "chain" : "Chain",
                        "peptide" : "Peptide",
                        "topological domain" : "TDomain",
                        "transmembrane region" : "Transmembrane",
                        "intramembrane region" : "Intramembrane",
                        "domain" : "Domain",
                        "repeat" : "Repeat",
                        "calcium-binding region" : "CBinding",
                        "zinc finger region" : "ZFinger",
                        "DNA-binding region" : "DNABinding",
                        "nucleotide phosphate-binding region" : "NBinding",
                        "region of interest" : "Region",
                        "coiled-coil region" : "Coiled",
                        "short sequence motif" : "Motif",
                        "compositionally biased region" : "CBias",
                        "active site" : "ASite",
                        "metal ion-binding site" : "MBinding",
                        "binding site" : "BSite",
                        "site" : "Site",
                        "non-standard amino acid" : "NSResidue",
                        "modified residue" : "MResidue",
                        "lipid moiety-binding region" : "Lipidation",
                        "glycosylation site" : "Glycosylation",
                        "disulfide bond": "DBond",
                        "cross-link" : "CLink",
                        "sequence variant" : "SeqVariant",
                        "splice variant" : "SplVariant",
                        "mutagenesis site" : "MutaSite",
                        "unsure residue" : "UnsureRes",
                        "sequence conflict" : "SeqConflict",
                        "non-consecutive residues" : "NonAdjRes",
                        "non-terminal residue" : "NonTerRes",
                        "helix" : "Helix",
                        "turn" : "Turn",
                        "strand" : "Strand"}

    #connect to the DB
    conn = sqlite3.connect("%s/uniprot.db" % output_path)
    cursor = conn.cursor()

    #create the tables
    cursor.execute("CREATE TABLE IF NOT EXISTS uniprot (accession text PRIMARY KEY, fasta text, ncbi_taxid integer);")
    #this table is to record the features associated to a sequence (from uniprot)
    cursor.execute("CREATE TABLE IF NOT EXISTS features (feature_key text, description text, begin integer, end integer, accession text NOT NULL, FOREIGN KEY (accession) REFERENCES uniprot(accession));")

    parser = ET.iterparse("%s/uniprot_trembl.xml" % uniprot_dir)

    for event, element in parser:
        #load an entry
        if element.tag=="{http://uniprot.org/uniprot}entry":
            #we only want the NCBI id, the fasta sequence and the uniprot accession code 
            organism = element.find("{http://uniprot.org/uniprot}organism")
            accession = element.find("{http://uniprot.org/uniprot}accession").text
            if(organism.find("{http://uniprot.org/uniprot}dbReference").attrib['type'] <> 'NCBI Taxonomy'): continue
            ncbi_id = organism.find("{http://uniprot.org/uniprot}dbReference").attrib['id']
            fasta = element.find("{http://uniprot.org/uniprot}sequence").text

            #add the values in the DB
            command = "INSERT INTO uniprot VALUES ('%s', '%s', %s);" % (accession, fasta, ncbi_id)
            cursor.execute(command)

            print accession
            #add the features
            print element.findall("{http://uniprot.org/uniprot}feature")
            for feature in element.findall("{http://uniprot.org/uniprot}feature"):
                description = "NA"
                begin = 0
                end = 0

                #get the feature key
                feature_key = feature.attrib['type']

                #get the description (if any)
                if('description' in feature.attrib):
                    description = feature.attrib['description']

                #get the location
                location = feature.find("{http://uniprot.org/uniprot}location")
                if(location.find("{http://uniprot.org/uniprot}begin") <> None):
                    begin = location.find("{http://uniprot.org/uniprot}begin").attrib['position']
                    end =  location.find("{http://uniprot.org/uniprot}end").attrib['position']
                else:
                    begin = location.find("{http://uniprot.org/uniprot}position").attrib['position']
                    end = location.find("{http://uniprot.org/uniprot}position").attrib['position']

                print feature_key, begin, end, description
                #add the values in the DB
                command = "INSERT INTO features VALUES ('%s', '%s', %s, %s, '%s');" % (feature_key, description, begin, end, accession)
                cursor.execute(command)

            exit(0)

            element.clear()

    cursor.execute("CREATE UNIQUE INDEX accession_on_uniprot ON uniprot(accession);")

    conn.commit()
    conn.close()

def create_NCBI_db(ncbi_dir, output_path):

    ncbi_tree = {}

    ncbi_names_dmp = open("%s/names.dmp" % ncbi_dir)
    for line in ncbi_names_dmp:
        fields = line.strip().split("\t")
        notion = fields[6]
        taxid = fields[0]
        name = fields[2]

        if notion == "scientific name":
            if taxid not in ncbi_tree:
                ncbi_tree[taxid] = [name, "0", ""]

    ncbi_nodes_dmp = open("%s/nodes.dmp" % ncbi_dir)
    for line in ncbi_nodes_dmp:
        fields = line.strip().split("\t")
        taxid = fields[0]
        parent = fields[2]
        rank = fields[4]

        if taxid in ncbi_tree: #should always be the case...
            ncbi_tree[taxid][1] = parent
            ncbi_tree[taxid][2] = rank

    print "Inserting values in table"
    #connect to the DB
    conn = sqlite3.connect("%s/ncbi.db" % output_path)
    cursor = conn.cursor()

    #create the table
    cursor.execute("CREATE TABLE IF NOT EXISTS ncbi_tree (ncbi_taxid integer PRIMARY KEY, name text, parent integer, rank text);")

    for taxid in ncbi_tree:
        command = "INSERT INTO ncbi_tree VALUES (%s, '%s', %s, '%s');" % (taxid, ncbi_tree[taxid][0].replace("'", "''"), ncbi_tree[taxid][1], ncbi_tree[taxid][2].replace("'", "''"))
        cursor.execute(command)

    cursor.execute("CREATE UNIQUE INDEX ncbi_taxid_on_ncbi_tree ON ncbi_tree(ncbi_taxid);")
    cursor.execute("CREATE INDEX name_on_ncbi_tree ON ncbi_tree(name);")
    cursor.execute("CREATE INDEX parent_on_ncbi_tree ON ncbi_tree(parent);")
    conn.commit()
    conn.close()
        
parser = OptionParser()

# connect to the given data base
parser.add_option("-d", "--data_base_dir", dest="data_base_dir", type="string", help="Input the directory in which the DB should be created.")
# directory with NCBI dump
parser.add_option("-n", "--ncbi", dest="ncbi", type="string", help="Input the directory in which the NCBI dump can be found.")
#directory with Uniprot dump
parser.add_option("-u", "--uniprot", dest="uniprot", type="string", help="Input the directory in which the Uniprot xml dump can be found.")

(options, args) = parser.parse_args()


if (not options.data_base_dir):
    sys.exit("You must provide a output directory...")
elif (not (options.ncbi or options.uniprot)):
    sys.exit("You have to provide at least one dump (NCBI or Uniprot)...")
else:
    if options.ncbi:
        create_NCBI_db(options.ncbi, options.data_base_dir)
    if options.uniprot:
        create_UNIPROT_db(options.uniprot, options.data_base_dir)
