# -*- coding: utf-8 -*-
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
# Grouping hits (with all their info) from HMM queries.


import re
import sys
from optparse import OptionParser
from SBL import DB_manipulators
from DB_manipulators import *
from SBL import Sequence_annotators
from Sequence_annotators import *
from joblib import Parallel, delayed
import multiprocessing as mp
from multiprocessing.queues import SimpleQueue
from multiprocessing import Manager
from time import sleep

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


##\sbl_add_package_main_class{DB_manipulator, SBL::DB_hit_manager::Hit_info,
##  Undefined,
##  \details Undefined.
##}
class Hit_info:

    def __init__(self, accession, taxonomy, annotated_sequence, e_value='None'):
        self.accession = accession
        self.taxonomy = taxonomy
        self.annotated_sequence = annotated_sequence
        self.e_value = e_value

    def get_taxon_name(self, taxon):

        if taxon not in self.taxonomy:
            return "Unassigned"
        else:
            return self.taxonomy[taxon]

    def modify_sequence(self, annotated_sequence):
        self.annotated_sequence = annotated_sequence

    def is_equal(self, other_hit):

        for taxon in self.taxonomy:
            if not (taxon in other_hit.taxonomy):
                return False
            if not (self.taxonomy[taxon] == other_hit.taxonomy[taxon]):
                return False
        return True
        # return self.taxonomy["species"] == other.taxonomy["species"]

##\sbl_add_package_main_class{DB_manipulator, SBL::DB_hit_manager::Hits_manager,
##  Undefined,
##  \details Undefined.
##}
class Hits_manager:

    global __parallel_annotations_queue__
    global __annotate__

    def __annotate__(annotator, sequence, index):
        global __parallel_annotations_queue__
        annotator.annotate(sequence)
        __parallel_annotations_queue__.put([index, sequence])#, False)

    def __init__(self, accession_codes, uniprot_dir, ncbi_dir, num_cores=1, e_value_policy = True, cannonical_group_policy = False):

        #Access to the Uniprot sqlite DB
        self.__uniprot__ = Uniprot_wrapper("%s/uniprot.db" % uniprot_dir)

        #Access to the NCBI Taxonomy sqlite DB
        self.__ncbi__ = NCBI_wrapper("%s/ncbi.db" % ncbi_dir)

        #Annotator
        self.__annotator__ = Phobius_annotator()

        #Hits
        self.__hits__ = []

        #Should we keep only hits that contain the full cannonical taxonomy group in their lineage?
        self.__cannonical_group_policy__ = cannonical_group_policy

        #Do the bundled hits come with e-values? If so, accession_codes should be a dict
        self.__e_value_policy__ = e_value_policy

        #The number of cores (for parallel computing)
        self.__num_cores__ = num_cores

        #Initialize the hits
        self.__initialize_hits__(accession_codes)
    
        
    def __initialize_hits__(self, accession_codes):

        for accession in accession_codes:

            #Get the information from the uniprot DB (namely taxid and fasta sequence)
            taxid = self.__uniprot__.get_ncbi_taxid(accession)
            fasta = self.__uniprot__.get_fasta_sequence(accession)

            #if there are no taxids associated to it, skip this hit
            if not taxid:
                continue

            #Get the full lineage of the current organism (starting with the taxon associated
            #to its current taxid)
            taxonomy = self.__get_all_ascending_ranks__(taxid)

            #Couldn't find a lineage, report and skip 
            if taxonomy == None:
                print "Taxonomy error: Uniprot %s, NCBI %s" % (accession, taxid)
                continue

            #If the cannonical group policy is set to true,
            #Look for the cannonical group in the lineage
            #if not found, skip
            if (self.__cannonical_group_policy__):
                if not self.__check_canonical_group__(taxonomy):
                    continue

            #There has to be a species associated with a hit
            if not(self.__has_species__(taxonomy)):
                continue

            # initialize annotated sequence
            species = taxonomy['species']
            annotated_seq = Annotated_sequence("%s_%s" % (species, accession), fasta)

            #No parallel computation, annotate now
            if(self.__num_cores__ == 1):
                self.__annotator__.annotate(annotated_seq)

            #Initialize the hit
            hit = Hit_info(accession, taxonomy, annotated_seq)

            #Is there an e value associated to it? If so accesion_codes should be a dict
            #with key=accession and value=e-value
            if(self.__e_value_policy__):
                hit.e_value = accession_codes[accession]

            #append the hit
            self.__hits__.append(hit)

        #Parallel computing
        if self.__num_cores__ > 1:
            self.__parallel_annotate__()

    def __parallel_annotate__(self):

        #get the queue in which annotations will be added
        global __parallel_annotations_queue__

        #use a queue manager to avoid dead locks
        __parallel_annotations_queue__ = Manager().Queue()

        #launch all anotation jobs in parallel
        print "Launching parallel annotation of %s hits..." % len(self.__hits__)
        Parallel(n_jobs=self.__num_cores__, verbose=5)(delayed(__annotate__)(self.__annotator__, self.__hits__[i].annotated_sequence, i) for i in range(0, len(self.__hits__)))

        #Add a stop oracle (safer for queues)
        __parallel_annotations_queue__.put([-1, 'STOP'])#, False)

        while(True):
            index, sequence = __parallel_annotations_queue__.get()
            if(sequence == 'STOP'):
                break
            self.__hits__[index].modify_sequence(sequence)
            # self.__hits__[index].annotated_sequence = sequence
            

    def __has_species__(self, ranks):

        return 'species' in ranks
            
    def __check_canonical_group__(self, ranks):

        return ('superkingdom' in ranks and 'kingdom' in ranks and 'phylum' in ranks and 'class' in ranks and 'order' in ranks and 'family' in ranks and 'genus' in ranks and 'species' in ranks)
            

    def __get_all_ascending_ranks__(self, taxid): 
        current_taxid = taxid
        all_ranks = dict()

        #From the current rank, we wish to trace back all its ancestor taxons, up to the root of the tree of life
        while(True):
            #The current rank
            current_rank = self.__ncbi__.get_rank(current_taxid)
            if not current_rank:
                return None
            #its name
            current_rank_name = self.__ncbi__.get_name(current_taxid)
            if not current_rank_name:
                return None
            #add it to the dictionary of ranks
            if current_rank not in all_ranks:
                all_ranks[current_rank] = current_rank_name
            #Once we reach the root, return
            if current_rank == 'superkingdom' or current_taxid == self.__ncbi__.get_parent(current_taxid):
                return all_ranks
            #Get the current taxons father
            current_taxid = self.__ncbi__.get_parent(current_taxid)
            if not current_taxid:
                return None
            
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

    def add_hit(self, hit):
        self.__hits__.append(hit)
            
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


##\sbl_add_package_main_class{DB_manipulator, SBL::DB_hit_manager::Hits_manager_no_annotations,
##  Undefined,
##  \details Undefined.
##}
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

            #Get the full lineage of the current organism (starting with the taxon associated
            #to its current taxid)
            taxonomy = self.__get_all_ascending_ranks__(taxid)

            #Couldn't find a lineage, report and skip 
            if taxonomy == None:
                print "Taxonomy error: Uniprot %s, NCBI %s" % (accession, taxid)
                continue

            #There has to be a species associated with a hit
            if not(self.__has_species__(taxonomy)):
                continue

            # initialize annotated sequence
            species = taxonomy['species']
            annotated_seq = Annotated_sequence("%s_%s" % (species, accession), fasta)

            hit = Hit_info(accession, taxonomy, annotated_seq)
            self.__hits__.append(hit)

    def __has_species__(self, ranks):

        return 'species' in ranks

    def __get_all_ascending_ranks__(self, taxid): 
        current_taxid = taxid
        all_ranks = dict()

        #From the current rank, we wish to trace back all its ancestor taxons, up to the root of the tree of life
        while(True):
            #The current rank
            current_rank = self.__ncbi__.get_rank(current_taxid)
            if not current_rank:
                return None
            #its name
            current_rank_name = self.__ncbi__.get_name(current_taxid)
            if not current_rank_name:
                return None
            #add it to the dictionary of ranks
            if current_rank not in all_ranks:
                all_ranks[current_rank] = current_rank_name
            #Once we reach the root, return
            if current_rank == 'superkingdom' or current_taxid == self.__ncbi__.get_parent(current_taxid):
                return all_ranks
            #Get the current taxons father
            current_taxid = self.__ncbi__.get_parent(current_taxid)
            if not current_taxid:
                return None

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

    def get_species_set(self):
        species = set()
        for hit in self.__hits__:
            species.add(hit.taxonomy["species"])

        return species


    def compute_difference(self, other):
        my_species = self.get_rank_representatives("species")
        other_species = other.get_rank_representatives("species")
        return len(my_species.symmetric_difference(other_species))
