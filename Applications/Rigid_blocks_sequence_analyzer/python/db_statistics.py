#! /usr/bin/python

# A wrapper for the SQLITE3 Data base linking
# Uniprot accesion codes to NCBI taxid


import re
import sys
import uniprot2ncbi as u2n
import taxonomy as tax
import sequence_features as sf
import sequence_filters 
import membrane_topology as mt
from optparse import OptionParser


class Hit_info:

    def __init__(self, accession, superkingdom, kingdom, phylum, tax_class, order, family, genus, species, fasta):
        self.accession = accession
        self.taxonomy = {"superkingdom" : superkingdom, "kingdom" : kingdom, "phylum" : phylum, "class" : tax_class, "order" : order, "family" : family, "genus" : genus, "species" : species}
        self.annotated_sequence = sf.Annotated_sequence("%s_%s" % (species, accession), fasta)
        phobius = mt.Phobius_wrapper()
        phobius.run_phobius(self.annotated_sequence)

class DB_statistics:
    
    def __init__(self, db_path):

        self.db_wrapper = u2n.Data_base_wrapper(db_path)
        self.hits = []

    def initialize_hits(self, accession_codes):

        for accession in accession_codes:
            taxid = self.db_wrapper.get_taxid_from_prot(accession)
            fasta = self.db_wrapper.get_fasta_from_prot(accession)
            if not taxid:
                continue

            species = self.get_rank_name('species', taxid)

            if not(species):
                print "Problem: %s" % accession
                continue
            
            superkingdom = self.get_rank_name('superkingdom', taxid)
            kingdom = self.get_rank_name('kingdom', taxid)
            phylum = self.get_rank_name('phylum', taxid)
            tax_class = self.get_rank_name('class', taxid)
            order = self.get_rank_name('order', taxid)
            family = self.get_rank_name('family', taxid)
            genus = self.get_rank_name('genus', taxid)

            if not (species and kingdom and phylum and tax_class and order and family and genus):
                continue

            

            hit = Hit_info(accession, superkingdom, kingdom, phylum, tax_class, order, family, genus, species, fasta)
            self.hits.append(hit)

    def get_rank_name(self, rank, taxid):

        current_taxid = taxid
        while(True):
            current_rank = self.db_wrapper.get_rank(current_taxid)
            if not current_rank:
                return ""
            if current_rank == rank:
                return self.db_wrapper.get_name(current_taxid)
            if current_rank == 'superkingdom':
                return 'Unassigned'

            if current_taxid == self.db_wrapper.get_parent(current_taxid):
                return 'Unassigned'
            current_taxid = self.db_wrapper.get_parent(current_taxid)

    
    def get_filtered_hits(self, hit_filter): 

        filtered_hits = []
        for hit in self.hits:
            if(hit_filter.check_hit(hit)):
                filtered_hits.append(hit)
        return filtered_hits

    def get_rank_representatives(self, rank):

        ranks = set()
        for hit in self.hits:
            ranks.add(hit.taxonomy[rank])
        return ranks


