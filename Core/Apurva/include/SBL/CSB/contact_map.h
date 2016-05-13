// Copyright (c) 2008-2016 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed, 
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt). 
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Noel Malod-Dognin
//                 Rumen Andonov
// Contact       : sbl-contact@inria.fr
//                
//

#ifndef CONTACT_MAP
#define CONTACT_MAP


/*
 *  contact_map.h
 *  
 *
 *  Created by Noel Malod-Dognin on 11/10/10.
 *
 */

//Generate a contact map, either from a RCSB-PDB (.pdb) file or from a contact map (.hcm) file


#include<iostream>
#include<fstream>
#include<vector>
#include<math.h>
#include<string>
#include<SBL/CSB/Specialized_structure_accessor.hpp>

using namespace std;

template<class ParticleContainer>
class T_Contact_Map_T
{

public:

  typedef ParticleContainer                                     Particle_container;
  typedef typename ParticleContainer::value_type                Particle_type;
  typedef T_Contact_Map_T<ParticleContainer>                    Contact_Map_T;
  
private:
	
	//Protein info (only coming from RCSB-PDB files)
	char chain;
	vector<int> pdb_aa_number;
	vector<double> coord_x;
	vector<double> coord_y;
	vector<double> coord_z;
	
	vector<int> sse_start;
	vector<int> sse_end;
	vector<char> sse_type;
	
	//amino-acid contact map
	int nb_aa;
	int nb_aa_contact;
	vector<vector<int> > aa_contact_map;
	vector<int> degree;
	
	//SSE contact map
	int nb_sse;
	int nb_edge_sse;
	vector<vector<int> > sse_map;
	int sum_sse_edges;

public:
	T_Contact_Map_T(){};
	~T_Contact_Map_T(){};


  inline int load_particles(Particle_container particles, double d_threshold){
    
    /* char at_name[16], at_number[16], at_x[16], at_y[16], at_z[16], s_type[16], s_start[16], s_end[16]; */
    int ca_number;
    double cx,cy,cz, dij;

    vector<int> helix_start;
    vector<int> helix_end;
    vector<int> sheet_start;
    vector<int> sheet_end;
    
    typename Particle_container::iterator it;
    T_Specialized_structure_accessor<Particle_container> access(particles);
    //NOTE: I had to create a map from indices to residue_rep due to
    //not consecutive res ids starting at 1 or more
    std::map<int, int> index_to_rep;
    for(unsigned i = 0; i < particles.size(); i++){
      ca_number = access.index(i);
      index_to_rep.insert(std::make_pair(ca_number, i));
      cx = particles[i].x();
      cy = particles[i].y();
      cz = particles[i].z();
      pdb_aa_number.push_back( ca_number );
      coord_x.push_back( cx );
      coord_y.push_back( cy );
      coord_z.push_back( cz );
      
    }
    
    nb_aa = pdb_aa_number.size();

    //Only to access the SSE
    access.sse_resid_starts(std::back_inserter(sse_start));
    access.sse_resid_ends(std::back_inserter(sse_end));
    
    nb_sse = sse_start.size();
    
    nb_aa_contact = 0;
    //generating inter-amino-acid contact map
    degree.resize(nb_aa);
    fill(degree.begin(), degree.end(), 0);
    aa_contact_map.resize(nb_aa);
    for (int i(0); i<nb_aa ; ++i){
      aa_contact_map[i].resize(nb_aa);
      fill(aa_contact_map[i].begin(), aa_contact_map[i].end(), 0);
    }
    
    for (int i(0); i<nb_aa-2 ; ++i){
      for(int j(i+2); j<nb_aa; ++j){
	dij = sqrt(   (coord_x[i]-coord_x[j])*(coord_x[i]-coord_x[j])
		      + (coord_y[i]-coord_y[j])*(coord_y[i]-coord_y[j])
		      + (coord_z[i]-coord_z[j])*(coord_z[i]-coord_z[j]) );
	if(dij < d_threshold){
	  aa_contact_map[i][j] = 1;
	  aa_contact_map[j][i] = 1;
	  degree[i]+=1;
	  degree[j]+=1;
	  nb_aa_contact++;
	}
      }
    }
    
    //generating SSE contact map
    sse_map.resize(nb_sse);
    for(int i(0); i<nb_sse; ++i){
      sse_map[i].resize(nb_sse);
      fill(sse_map[i].begin(), sse_map[i].end(), 0);
    }
    
    sum_sse_edges = 0;
    for(int i(0); i<nb_sse; ++i){
      for (int j(i+1); j<nb_sse; ++j){
	for(int k( sse_start[i] ); k<= sse_end[i]; ++k){
	  for(int l( sse_start[j] ); l<= sse_end[j]; ++l){
	    if( aa_contact_map[index_to_rep[k] ][index_to_rep[l] ] == 1 ){
	      sse_map[i][j] += 1;
	      sse_map[j][i] += 1;
	      sum_sse_edges++;
	    }
	  }
	}
      }
    }
    
    nb_edge_sse = 0;
    for(int i(0); i<nb_sse; ++i){
      for (int j(i+1); j<nb_sse; ++j){
	if(sse_map[i][j] > 0){
	  nb_edge_sse++;
	}
      }
    }
    
    return(0);
  };


  /* template <class InputIterator> */
  /* inline void load_beta_sheets(InputIterator sheet_begin, InputIterator sheet_end){ */
  /*   while(sheet_begin != sheet_end){ */
  /*     sse_start.push_back( sheet_begin->initial_residue_sequence_number() ); */
  /*     sse_end.push_back( sheet_begin->terminal_residue_sequence_number() ); */
  /*     sse_type.push_back('b'); */
  /*     sheet_begin++; */
  /*   } */
  /* }; */


  /* template <class InputIterator> */
  /* inline void load_alpha_helices(InputIterator helices_begin, InputIterator helices_end){ */
  /*   while(helices_begin != helices_end){ */
  /*     sse_start.push_back(helices_begin->initial_residue_sequence_number() ); */
  /*     sse_end.push_back( helices_begin->terminal_residue_sequence_number() ); */
  /*     sse_type.push_back('H'); */
  /*     helices_begin++; */
  /*   } */
  /* }; */
  
  //there should be accessors
  inline int get_nb_aa(){	return(nb_aa);	};
  inline vector<vector<int> > & get_aa_contact_map(){	return(aa_contact_map);	};
  inline int get_nb_aa_contact(){	return(nb_aa_contact);	};
  inline int get_nb_sse(){	return(nb_sse);			};
  inline vector<vector<int> > & get_sse_contact_map(){	return(sse_map);		};
  inline int get_sum_sse_edge(){	return(sum_sse_edges);	};
  inline vector<int> & get_sse_beg(){	return(sse_start);		};
  inline vector<int> & get_sse_end(){	return(sse_end);		};
  inline vector<char> & get_sse_type(){	return(sse_type);		};
  inline vector<int> & get_degree(){	return(degree);			};
  inline int get_pdb_number(int cm_nb){	return(pdb_aa_number[cm_nb]);	};
};


#endif

