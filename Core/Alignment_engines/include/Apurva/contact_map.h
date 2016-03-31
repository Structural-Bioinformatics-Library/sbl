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

using namespace std;

template<class MolecularSystem, class ParticleContainer>
class T_Contact_Map_T
{

public:

  typedef ParticleContainer                                     Particle_container;
  typedef MolecularSystem                                        Molecular_system;
  typedef typename ParticleContainer::value_type                Particle_type;
  typedef T_Contact_Map_T<ParticleContainer, Molecular_system>  Contact_Map_T;
  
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
    
    char at_name[16], at_number[16], at_x[16], at_y[16], at_z[16], s_type[16], s_start[16], s_end[16];
    int ca_number;
    double cx,cy,cz, dij;

    vector<int> helix_start;
    vector<int> helix_end;
    vector<int> sheet_start;
    vector<int> sheet_end;
    
    typename Particle_container::iterator it;
    
    for(it = particles.begin(); it != particles.end(); it++){
      //Atoms in the container are all C alpha atoms!!!
      
      ca_number = (*it)->residue_sequence_number();
      cx = (*it)->x();
      cy = (*it)->y();
      cz = (*it)->z();
      pdb_aa_number.push_back( ca_number );
      coord_x.push_back( cx );
      coord_y.push_back( cy );
      coord_z.push_back( cz );
      
    }
    
    nb_aa = pdb_aa_number.size();
    
    //sorting sse in the sequence
    //DEPRECIATED
    // for(int i(0); i<nb_aa; ++i){
    //   for(size_t j(0); j<helix_start.size(); ++j){
    // 	if( pdb_aa_number[i] == helix_start[j]){
    // 	  sse_start.push_back( i );
    // 	  sse_end.push_back( pdb_aa_number[ i+ helix_end[j] - helix_start[j] -1] );
    // 	  sse_type.push_back('H');
    // 	}
    //   }
      
    //   for(size_t j(0); j<sheet_start.size(); ++j){
    // 	if( pdb_aa_number[i] == sheet_start[j]){
    // 	  sse_start.push_back( i );
    // 	  sse_end.push_back( pdb_aa_number[ i+ sheet_end[j] - sheet_start[j] -1] );
    // 	  sse_type.push_back('b');
    // 	}
    //   }
    // }

    //Only to access the SSE
    Molecular_system s = particles[0]->residue().chain().model().system();
    typename Molecular_system::Sheet_identifiers_iterator s_it;
    load_alpha_helices(s.helices_begin(), s.helices_end());
    for(s_it = s.sheet_identifiers_begin(); s_it != s.sheet_identifiers_end(); s_it++)
      load_beta_sheets(s.sheet_begin(*s_it), s.sheet_end(*s_it));
    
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
	    if( aa_contact_map[k][l] == 1 ){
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


  template <class InputIterator>
  inline void load_beta_sheets(InputIterator sheet_begin, InputIterator sheet_end){
    while(sheet_begin != sheet_end){
      sse_start.push_back( sheet_begin->initial_residue_sequence_number() );
      sse_end.push_back( sheet_begin->terminal_residue_sequence_number() );
      sse_type.push_back('b');
      sheet_begin++;
    }
  };


  template <class InputIterator>
  inline void load_alpha_helices(InputIterator helices_begin, InputIterator helices_end){
    while(helices_begin != helices_end){
      sse_start.push_back( helices_begin->initial_residue_sequence_number() );
      sse_end.push_back( helices_begin->terminal_residue_sequence_number() );
      sse_type.push_back('H');
      helices_begin++;
    }
  };
  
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

