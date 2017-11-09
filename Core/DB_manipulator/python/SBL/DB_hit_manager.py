#! /usr/bin/python

# Grouping hits (with all their info) from HMM queries.


import re
import sys
from optparse import OptionParser
from SBL import DB_manipulators
from DB_manipulators import *
from SBL import Sequence_annotators
from Sequence_annotators import *
from joblib import Parallel, delayed
import Queue


# ALL TAX RANKS FROM NCBI, MAYBE CHANGE DESIGN
# no rank
# species
# family
# genus
# subspecies
# varietas
# species group
# subfamily
# subgenus
# order
# suborder
# subtribe
# superfamily
# tribe
# species subgroup
# class
# subclass
# forma
# infraorder
# superorder
# phylum
# infraclass
# parvorder
# superphylum
# subphylum
# superkingdom
# kingdom
# subkingdom
# superclass


class Hit_info:

    def __init__(self, accession, superkingdom, kingdom, phylum, tax_class, order, family, genus, species, annotated_sequence):
        self.accession = accession
        self.taxonomy = {"superkingdom" : superkingdom, "kingdom" : kingdom, "phylum" : phylum, "class" : tax_class, "order" : order, "family" : family, "genus" : genus, "species" : species}
        self.annotated_sequence = annotated_sequence

    def is_equal(self, other_hit):
        return self.taxonomy["species"] == other.taxonomy["species"]

class Hits_manager:

    global __annotate__

    def __annotate__(annotator, sequence, index, queue):
        annotator.annotate(sequence)
        queue.put([index, sequence], timeout=1)

    def __init__(self, accession_codes, uniprot_dir, ncbi_dir, num_cores=1, policy = True):

        self.__uniprot__ = Uniprot_wrapper("%s/uniprot.db" % uniprot_dir)
        self.__ncbi__ = NCBI_wrapper("%s/ncbi.db" % ncbi_dir)
        self.__annotator__ = Phobius_annotator()
        self.__hits__ = []
        self.__initialize_hits__(accession_codes)
        self.__cannonical_group_policy__ = policy
        self.__num_cores__ = num_cores

    def __initialize_hits__(self, accession_codes):

        for accession in accession_codes:
            taxid = self.__uniprot__.get_ncbi_taxid(accession)
            fasta = self.__uniprot__.get_fasta_sequence(accession)
            if not taxid:
                continue

            ranks = self.__get_all_ascending_ranks__(taxid)
            if self.__cannonical_group_policy__:
                if not self.__check_canonical_group__(ranks):
                    continue

            annotated_seq = Annotated_sequence("%s_%s" % (species, accession), fasta)
            if(self.__num_cores__ == 1):
                self.__annotator__.annotate(annotated_seq)

            hit = Hit_info(accession, superkingdom, kingdom, phylum, tax_class, order, family, genus, species, annotated_seq)
            self.__hits__.append(hit)

        if self.__num_cores__ > 1:
            self.__parallel_annotate__()

    def __parallel_annotate__(self):

        annotated_sequence_queue = PriorityQueue()
        sequences = [hit.annotated_sequence for hit in self.__hits__]

        Parallel(n_jobs=self.__num_cores__)(delayed(__annotate__)(self.__annotator__, self.__hits__[i].annotated_sequence, i, annotated_sequence_queue) for i in range(0, len(self.__hits__))):


    def __check_canonical_group__(self, ranks):

        return ('superkingdom' in ranks and 'kingdom' in ranks and 'phylum' in ranks and 'class' in ranks and 'order' in ranks and 'family' in ranks and 'genus' in ranks)
            

    def __get_all_ascending_ranks__(self, taxid): 
        current_taxid = taxid
        all_ranks = dict()

        #From the current rank, we wish to trace back all its ancestor taxons, up to the root of the tree of life
        while(True):
            #The current rank
            current_rank = self.__ncbi__.get_rank(current_taxid)
            #its name
            current_rank_name = self.__ncbi__.get_name(current_taxid)
            #add it to the dictionary of ranks
            if current_rank not in all_ranks:
                all_ranks[current_rank] = current_rank_name
            #Once we reach the root, return
            if current_rank == 'superkingdom' or current_taxid == self.__ncbi__.get_parent(current_taxid):
                return all_ranks
            #Get the current taxons father
            current_taxid = self.__ncbi__.get_parent(current_taxid)
        

    def __get_rank_name__(self, rank, taxid):

        current_taxid = taxid
        while(True):
            current_rank = self.__ncbi__.get_rank(current_taxid)
            if not current_rank:
                return ""
            if current_rank == rank:
                return self.__ncbi__.get_name(current_taxid)
            if current_rank == 'superkingdom':
                return 'Unassigned'
            if current_taxid == self.__ncbi__.get_parent(current_taxid):
                return 'Unassigned'
            current_taxid = self.__ncbi__.get_parent(current_taxid)

    def get_hits(self):
        return self.__hits__

    def get_filtered_hits(self, hit_filter): 

        filtered_hits = []
        for hit in self.__hits__:
            if(hit_filter.filter(hit)):
                filtered_hits.append(hit)
        return filtered_hits

    def get_rank_representatives(self, rank):

        ranks = set()
        for hit in self.__hits__:
            ranks.add(hit.taxonomy[rank])
        return ranks


class Hits_manager_no_annotations:
    
    def __init__(self, accession_codes, uniprot_dir, ncbi_dir):

        self.__uniprot__ = Uniprot_wrapper("%s/uniprot.db" % uniprot_dir)
        self.__ncbi__ = NCBI_wrapper("%s/ncbi.db" % ncbi_dir)
        self.__hits__ = []
        self.__initialize_hits__(accession_codes)

    def __initialize_hits__(self, accession_codes):

        for accession in accession_codes:
            taxid = self.__uniprot__.get_ncbi_taxid(accession)
            fasta = self.__uniprot__.get_fasta_sequence(accession)
            if not taxid:
                continue

            species = self.__get_rank_name__('species', taxid)

            if not(species):
                print "Problem: %s" % accession
                continue
            
            superkingdom = self.__get_rank_name__('superkingdom', taxid)
            kingdom = self.__get_rank_name__('kingdom', taxid)
            phylum = self.__get_rank_name__('phylum', taxid)
            tax_class = self.__get_rank_name__('class', taxid)
            order = self.__get_rank_name__('order', taxid)
            family = self.__get_rank_name__('family', taxid)
            genus = self.__get_rank_name__('genus', taxid)

            if not (species and kingdom and phylum and tax_class and order and family and genus):
                continue

            annotated_seq = Annotated_sequence("%s_%s" % (species, accession), fasta)

            hit = Hit_info(accession, superkingdom, kingdom, phylum, tax_class, order, family, genus, species, annotated_seq)
            self.__hits__.append(hit)

    def __get_rank_name__(self, rank, taxid):

        current_taxid = taxid
        while(True):
            current_rank = self.__ncbi__.get_rank(current_taxid)
            if not current_rank:
                return ""
            if current_rank == rank:
                return self.__ncbi__.get_name(current_taxid)
            if current_rank == 'superkingdom':
                return 'Unassigned'
            if current_taxid == self.__ncbi__.get_parent(current_taxid):
                return 'Unassigned'
            current_taxid = self.__ncbi__.get_parent(current_taxid)

    def get_hits(self):
        return self.__hits__

    def get_filtered_hits(self, hit_filter): 

        filtered_hits = []
        for hit in self.__hits__:
            if(hit_filter.filter(hit)):
                filtered_hits.append(hit)
        return filtered_hits

    def get_rank_representatives(self, rank):

        ranks = set()
        for hit in self.__hits__:
            ranks.add(hit.taxonomy[rank])
        return ranks

    def num_species(self):
        species = set()
        for hit in self.__hits__:
            species.add(hit.taxonomy["species"])

        return len(species)

    def compute_difference(self, other):
        my_species = self.get_rank_representatives("species")
        other_species = other.get_rank_representatives("species")
        return len(my_species.symmetric_difference(other_species))
