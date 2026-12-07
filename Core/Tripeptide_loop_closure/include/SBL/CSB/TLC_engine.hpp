#pragma once
/*
#include <CGAL/config.h>
#include <CGAL/Algebraic_kernel_d_1.h>
#include <CGAL/Gmpq.h>
#include <vector>
#include <CGAL/Gmpq.h>
#include <SBL/CSB/Tripeptide_loop_closure.hpp>
#include <fstream>
#include <string>
#include <limits>
#include <CGAL/CORE/Expr.h>
#include <CGAL/Gmpfr.h>
#include <CGAL/Gmpfi.h>
*/
//#include <SBL/CSB/Conformation_traits_vector.hpp>
//#include <SBL/GT/Point_cloud_rigid_registration_3.hpp>

#include <iostream>
#include <sstream>
#include <iterator>
#include <algorithm>

#include <boost/filesystem.hpp>
#include <boost/program_options.hpp>

#include <SBL/CSB/TLC_utilities.hpp>

#include <SBL/CSB/TLC_options.hpp>
#include <SBL/CSB/TLC_constraints_loader.hpp>


namespace SBL
{
  namespace CSB
  {

// The class gluing pieces together
//i===============================================================================
template <class TLCTraits>
class T_Tripeptide_loop_closure_engine{
public:
  typedef TLCTraits TLC_traits;
  // typedef T_Tripeptide_loop_closure_engine<TLC_traits>          Tripeptide_loop_closure_engine;
  
  // geometric types
  typedef typename TLC_traits::NT NT;                 // high precision number type
  typedef typename TLC_traits::Point_NT Point_NT;     // associated point
  typedef typename TLC_traits::Vector_NT Vector_NT;  // and vector
  
  typedef typename TLC_traits::Point_d Point_d;      // Point_3 with double as coordinates
  typedef typename TLC_traits::Vector_d Vector_d;    // and associated vector
  
  // Protein
  typedef typename TLC_traits::Covalent_structure               Covalent_structure;
  typedef typename TLC_traits::Polypeptide_chain_representation Polypeptide_chain_representation;
  typedef typename TLC_traits::Protein_representation           Protein_representation;

  // TLC
  typedef typename TLC_traits::TLC_options                      TLC_options;
  typedef typename TLC_traits::TLC_solutions_embeddings_NTmp         TLC_solutions_embeddings_NTmp;
  typedef typename TLC_traits::TLC_solver TLC_solver;
  
  //typedef T_TLC_constraints_loader<Polypeptide_chain_representation, Point_NT>  TLC_constraints_loader;
  typedef typename TLC_traits::TLC_constraints_loader           TLC_constraints_loader;
  typedef typename TLC_constraints_loader::TLC_constraints      TLC_constraints;
  

        //! [typedefs]
protected:
  Protein_representation* m_protein = NULL;
  Polypeptide_chain_representation* m_pcrep = NULL;
  char m_chainid = ' ';
  
  // unsigned m_second_residue_index=0;//Tim:unfinished 
  
  std::vector<Point_d> m_initial_atom_positions;
  std::vector<Point_d> m_modified_atom_positions;

  TLC_options& m_options;
  std::vector<Point_NT> m_P0;
  TLC_constraints m_constraints;
 
  // std::vector<std::array<CGAL::Gmpfr,27>> m_sols_coords; //now in TLC_traits
  TLC_solutions_embeddings_NTmp m_sols_coords;
  
  unsigned m_num_atoms_dumped=0;
protected:
  void set_protein_and_pcrep();
  void grab_P0_nine_points();

  void write_atom_from_other_chain(Covalent_structure& S, Covalent_structure::Particles_iterator i, std::ofstream& pdbout);
  void write_atom_N(Covalent_structure& S, Covalent_structure::Particles_iterator i, unsigned soln, unsigned buffer_res_index, std::ofstream& pdbout);
  void write_atom_CA(Covalent_structure& S, Covalent_structure::Particles_iterator i, unsigned soln, unsigned buffer_res_index, std::ofstream& pdbout);
  void write_atom_C(Covalent_structure& S, Covalent_structure::Particles_iterator i, unsigned soln, unsigned buffer_res_index, std::ofstream& pdbout);
  
  void write_atom_inbetween(Covalent_structure& S, Covalent_structure::Particles_iterator i, unsigned soln, unsigned buffer_res_index, std::vector<Point_d>& P1, std::ofstream& pdbout);
  void write_atom_outside(Covalent_structure& S, Covalent_structure::Particles_iterator i, std::ofstream& pdbout);
      
public:
  T_Tripeptide_loop_closure_engine(Protein_representation* protein, char chainid, TLC_options& options) : 	
    m_protein(protein), m_chainid(chainid), m_options(options) {

    this->set_protein_and_pcrep();
    this->grab_P0_nine_points();
    
    TLC_constraints_loader constraints_loader(m_options.constraints_type(), m_options.precision_factor());
    constraints_loader.load_constraints(*m_pcrep, m_P0, m_options.IC_fpath(), m_options.anchors_fpath());
    m_constraints = constraints_loader.get_constraints();
  }
      
  //bool show_whole_protein(){return m_options.show_whole_protein();}
  //bool show_side_chains(){return m_options.show_side_chains();}

  TLC_constraints& constraints(){return m_constraints;}
  std::vector<Point_NT>& P0(){return m_P0;}
      
  TLC_solutions_embeddings_NTmp& solutions_embeddings() {return m_sols_coords;}
  const TLC_solutions_embeddings_NTmp& solutions_embeddings() const {return m_sols_coords;}
  
  void run(unsigned verbose, std::ostream& out);

}; // end class



//i===============================================================================
template <class Traits>
void T_Tripeptide_loop_closure_engine<Traits>::set_protein_and_pcrep(){
  
    for(typename Protein_representation::Polypeptide_chains_iterator it = m_protein->chains_begin(); it != m_protein->chains_end(); it++){
      Polypeptide_chain_representation* P =& it->second;
      // Covalent_structure S=P->get_covalent_structure();
      assert(m_chainid != ' ');
      if(P->get_chain_id() != m_chainid) continue;
      m_pcrep = P;
    }
    assert(m_pcrep != NULL);
  }


template <class Traits>
void T_Tripeptide_loop_closure_engine<Traits>::grab_P0_nine_points(){
  unsigned buffer_res_index=0; // xfc rename
  unsigned num_pts=0; // num pts collected
  
  m_P0.resize(9);
  Covalent_structure S = m_pcrep->get_covalent_structure();
  for(typename Covalent_structure::Particles_iterator i=S.particles_begin(); i != S.particles_end(); i++)
    {
      if(! S.is_embedded(*i)) continue;

      std::string resid=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());
      char ins=S.get_graph()[*i].atom->insertion_code();
      if(ins!=' ') resid+=ins;

      // find N CA C for resid
      // particles_end(false): iter on non embedded particles ??? iter different from the one in for(;;) !!!
      while(m_options.resids()[buffer_res_index]==resid && i != S.particles_end()) 
	{
	  //CGAL::Gmpfr x,y,z;
	  if(S.get_graph()[*i].atom->atom_name()=="N"){
	    m_P0[buffer_res_index*3] = Point_NT(NT(S.get_graph()[*i].atom->x()),NT(S.get_graph()[*i].atom->y()),NT(S.get_graph()[*i].atom->z())); num_pts++;
	    //double xx = S.get_graph()[*i].atom->x(), yy=S.get_graph()[*i].atom->y(), zz = S.get_graph()[*i].atom->z();
	    //std::cerr << "xyz " << num_pts << " " << xx << " " << yy << " " << zz << "\n";
	  }
	  else if(S.get_graph()[*i].atom->atom_name()=="CA"){
	    m_P0[buffer_res_index*3+1] = Point_NT(NT(S.get_graph()[*i].atom->x()),NT(S.get_graph()[*i].atom->y()),NT(S.get_graph()[*i].atom->z())); num_pts++;
	    //double xx = S.get_graph()[*i].atom->x(), yy=S.get_graph()[*i].atom->y(), zz = S.get_graph()[*i].atom->z();
	    //std::cerr << "xyz " << num_pts << " " << xx << " " << yy << " " << zz << "\n";
	  }
	  else if(S.get_graph()[*i].atom->atom_name()=="C"){
	    m_P0[buffer_res_index*3+2] = Point_NT(NT(S.get_graph()[*i].atom->x()),NT(S.get_graph()[*i].atom->y()),NT(S.get_graph()[*i].atom->z())); num_pts++;
	    //double xx = S.get_graph()[*i].atom->x(), yy=S.get_graph()[*i].atom->y(), zz = S.get_graph()[*i].atom->z();
	    //std::cerr << "xyz " << num_pts << " " << xx << " " << yy << " " << zz << "\n";
	  }
	  if (num_pts==9) break;

	  i++; 
	  assert( S.is_embedded(*i) );
	  assert(i != S.particles_end());
	  
	  std::string resid_tmp=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());
	  ins = S.get_graph()[*i].atom->insertion_code();
	  if(ins!=' ') resid_tmp += ins;
	  // moved to the next residue: update resid and the index on the aa to find
	  if(resid!=resid_tmp && buffer_res_index<2){
	    resid=resid_tmp;
	    buffer_res_index+=1;
	  }

	}//while m_resids: find N CA C of resid
      if (num_pts==9) break;//exit the for(;;) on particles
    }// for S.particles_begin()
  assert(num_pts==9); // we must have found the (N,CA,C) of the 3 residues, whence 9 points
}
 

template <class Traits>
void T_Tripeptide_loop_closure_engine<Traits>::
write_atom_from_other_chain(Covalent_structure& S, typename Covalent_structure::Particles_iterator i, std::ofstream& pdbout)
{
  std::string atomline="ATOM  ";
  for(unsigned j=0;j<5-std::to_string(S.get_graph()[*i].atom->atom_serial_number()).length();j++)
    atomline+=" ";
  atomline+=std::to_string(S.get_graph()[*i].atom->atom_serial_number());
  atomline+=" ";
  for(unsigned j=0;j<4-S.get_graph()[*i].atom->atom_name().length();j++)
    atomline+=" ";
  atomline+=S.get_graph()[*i].atom->atom_name();
  atomline+=S.get_graph()[*i].atom->alternate_location();
  atomline+=S.get_graph()[*i].atom->residue_name();
  atomline+=" ";
  atomline+=S.get_graph()[*i].atom->chain_identifier();
  for(unsigned j=0;j<4-std::to_string(S.get_graph()[*i].atom->residue_sequence_number()).length();j++)   atomline+=" ";
  atomline+=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());
  atomline+=S.get_graph()[*i].atom->insertion_code();
  atomline+="   ";
  atomline+=std::to_string(S.get_graph()[*i].atom->x()).substr(0,8);
  atomline+=std::to_string(S.get_graph()[*i].atom->y()).substr(0,8);
  atomline+=std::to_string(S.get_graph()[*i].atom->z()).substr(0,8);
  pdbout<<atomline<<std::endl;

  m_num_atoms_dumped++;
  //std::cerr << m_num_atoms_dumped << " " << atomline << "\n";//was:debug
}

template <class Traits>
void T_Tripeptide_loop_closure_engine<Traits>::
write_atom_N(Covalent_structure& S, typename Covalent_structure::Particles_iterator i, unsigned soln, unsigned buffer_res_index, std::ofstream& pdbout){

  //if(buffer_res_index==1)
  //  m_second_residue_index=m_modified_atom_positions.size();
  
  if(soln==0)
    m_initial_atom_positions.push_back(Point_d(S.get_graph()[*i].atom->x(),S.get_graph()[*i].atom->y(),S.get_graph()[*i].atom->z()));
      
  Point_d bufferpoint=Point_d(mpfr_get_d(m_sols_coords[soln][buffer_res_index*9].fr(),MPFR_RNDN),
		      mpfr_get_d(m_sols_coords[soln][buffer_res_index*9+1].fr(),MPFR_RNDN),
		      mpfr_get_d(m_sols_coords[soln][buffer_res_index*9+2].fr(),MPFR_RNDN));
  m_modified_atom_positions.push_back(bufferpoint);
  std::string atomline="ATOM  ";
  for(unsigned j=0;j<5-std::to_string(S.get_graph()[*i].atom->atom_serial_number()).length();j++)
    atomline+=" ";
  atomline+=std::to_string(S.get_graph()[*i].atom->atom_serial_number());
  atomline+=" ";
  for(unsigned j=0;j<4-S.get_graph()[*i].atom->atom_name().length();j++)
    atomline+=" ";
  atomline+=S.get_graph()[*i].atom->atom_name();
  atomline+=S.get_graph()[*i].atom->alternate_location();
  atomline+=S.get_graph()[*i].atom->residue_name();
  atomline+=" ";
  atomline+=S.get_graph()[*i].atom->chain_identifier();
  for(unsigned j=0;j<4-std::to_string(S.get_graph()[*i].atom->residue_sequence_number()).length();j++) atomline+=" ";
  atomline+=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());
  atomline+=S.get_graph()[*i].atom->insertion_code();
  atomline+="   ";
  atomline+=std::to_string(mpfr_get_d(m_sols_coords[soln][buffer_res_index*9].fr(),MPFR_RNDN)).substr(0,8);
  atomline+=std::to_string(mpfr_get_d(m_sols_coords[soln][buffer_res_index*9+1].fr(),MPFR_RNDN)).substr(0,8);
  atomline+=std::to_string(mpfr_get_d(m_sols_coords[soln][buffer_res_index*9+2].fr(),MPFR_RNDN)).substr(0,8);
  pdbout<<atomline<<std::endl;
  
  m_num_atoms_dumped++;
  //std::cerr <<  m_num_atoms_dumped << " " << atomline << "\n";//was:debug
}

template <class Traits>
void T_Tripeptide_loop_closure_engine<Traits>::
write_atom_CA(Covalent_structure& S, typename Covalent_structure::Particles_iterator i, unsigned soln, unsigned buffer_res_index, std::ofstream& pdbout){

      if(soln==0)
	m_initial_atom_positions.push_back(Point_d(S.get_graph()[*i].atom->x(),S.get_graph()[*i].atom->y(),S.get_graph()[*i].atom->z()));
      Point_d bufferpoint=Point_d(mpfr_get_d(m_sols_coords[soln][buffer_res_index*9+3].fr(),MPFR_RNDN),
			  mpfr_get_d(m_sols_coords[soln][buffer_res_index*9+4].fr(),MPFR_RNDN),
			  mpfr_get_d(m_sols_coords[soln][buffer_res_index*9+5].fr(),MPFR_RNDN));
      m_modified_atom_positions.push_back(bufferpoint);
      std::string atomline="ATOM  ";
      for(unsigned j=0;j<5-std::to_string(S.get_graph()[*i].atom->atom_serial_number()).length();j++)
	atomline+=" ";
      atomline+=std::to_string(S.get_graph()[*i].atom->atom_serial_number());
      atomline+=" ";
      for(unsigned j=0;j<4-S.get_graph()[*i].atom->atom_name().length();j++)
	atomline+=" ";
      atomline+=S.get_graph()[*i].atom->atom_name();
      atomline+=S.get_graph()[*i].atom->alternate_location();
      atomline+=S.get_graph()[*i].atom->residue_name();
      atomline+=" ";
      atomline+=S.get_graph()[*i].atom->chain_identifier();
      for(unsigned j=0;j<4-std::to_string(S.get_graph()[*i].atom->residue_sequence_number()).length();j++) atomline+=" ";
      atomline+=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());
      atomline+=S.get_graph()[*i].atom->insertion_code();
      atomline+="   ";
      atomline+=std::to_string(mpfr_get_d(m_sols_coords[soln][buffer_res_index*9+3].fr(),MPFR_RNDN)).substr(0,8);
      atomline+=std::to_string(mpfr_get_d(m_sols_coords[soln][buffer_res_index*9+4].fr(),MPFR_RNDN)).substr(0,8);
      atomline+=std::to_string(mpfr_get_d(m_sols_coords[soln][buffer_res_index*9+5].fr(),MPFR_RNDN)).substr(0,8); 
      pdbout<<atomline<<std::endl;

      m_num_atoms_dumped++;
      //std::cerr <<  m_num_atoms_dumped << " " << atomline << "\n";//was:debug
}

template <class Traits>
void T_Tripeptide_loop_closure_engine<Traits>::
write_atom_C(Covalent_structure& S, typename Covalent_structure::Particles_iterator i, unsigned soln, unsigned buffer_res_index, std::ofstream& pdbout){
      if(soln==0)
	m_initial_atom_positions.push_back(Point_d(S.get_graph()[*i].atom->x(),S.get_graph()[*i].atom->y(),S.get_graph()[*i].atom->z()));
      Point_d bufferpoint=Point_d(mpfr_get_d(m_sols_coords[soln][buffer_res_index*9+6].fr(),MPFR_RNDN),
			  mpfr_get_d(m_sols_coords[soln][buffer_res_index*9+7].fr(),MPFR_RNDN),
			  mpfr_get_d(m_sols_coords[soln][buffer_res_index*9+8].fr(),MPFR_RNDN));
      m_modified_atom_positions.push_back(bufferpoint);
      std::string atomline="ATOM  ";
      for(unsigned j=0;j<5-std::to_string(S.get_graph()[*i].atom->atom_serial_number()).length();j++)
	atomline+=" ";
      atomline+=std::to_string(S.get_graph()[*i].atom->atom_serial_number());
      atomline+=" ";
      for(unsigned j=0;j<4-S.get_graph()[*i].atom->atom_name().length();j++)
	atomline+=" ";
      atomline+=S.get_graph()[*i].atom->atom_name();
      atomline+=S.get_graph()[*i].atom->alternate_location();
      atomline+=S.get_graph()[*i].atom->residue_name();
      atomline+=" ";
      atomline+=S.get_graph()[*i].atom->chain_identifier();
      for(unsigned j=0;j<4-std::to_string(S.get_graph()[*i].atom->residue_sequence_number()).length();j++) atomline+=" ";
      atomline+=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());
      atomline+=S.get_graph()[*i].atom->insertion_code();
      atomline+="   ";
      atomline+=std::to_string(mpfr_get_d(m_sols_coords[soln][buffer_res_index*9+6].fr(),MPFR_RNDN)).substr(0,8);
      atomline+=std::to_string(mpfr_get_d(m_sols_coords[soln][buffer_res_index*9+7].fr(),MPFR_RNDN)).substr(0,8);
      atomline+=std::to_string(mpfr_get_d(m_sols_coords[soln][buffer_res_index*9+8].fr(),MPFR_RNDN)).substr(0,8);
      pdbout<<atomline<<std::endl;
      
      m_num_atoms_dumped++;
      //std::cerr << m_num_atoms_dumped << " " << atomline << "\n";//was:debug
}



template <class Traits>
void T_Tripeptide_loop_closure_engine<Traits>::
write_atom_inbetween(Covalent_structure& S, typename Covalent_structure::Particles_iterator i,  unsigned soln, unsigned buffer_res_index, std::vector<Point_d>& P1, std::ofstream& pdbout)
{
  std::string at_name = S.get_graph()[*i].atom->atom_name();
  if(!(at_name=="N" || at_name=="CA" || at_name=="C") && !m_options.show_side_chains())
    // m_p++;      return; // formerly in loop: continue;
    return;

  if(soln==0)
    m_initial_atom_positions.push_back(Point_d(S.get_graph()[*i].atom->x(),S.get_graph()[*i].atom->y(),S.get_graph()[*i].atom->z()));
  //apply transform to atoms in between residues
  Point_d bufferpoint=Point_d(S.get_graph()[*i].atom->x(),S.get_graph()[*i].atom->y(),S.get_graph()[*i].atom->z());
  Vector_NT temp=m_P0[(buffer_res_index-1)*3+1]-m_P0[(buffer_res_index-1)*3];
  Vector_d b1=Vector_d(temp.x().to_double(),temp.y().to_double(),temp.z().to_double());
  temp=m_P0[(buffer_res_index-1)*3+2]-m_P0[(buffer_res_index-1)*3+1];
  Vector_d b2=Vector_d(temp.x().to_double(),temp.y().to_double(),temp.z().to_double());
  temp=m_P0[(buffer_res_index-1)*3+3]-m_P0[(buffer_res_index-1)*3+2];
  Vector_d b3=Vector_d(temp.x().to_double(),temp.y().to_double(),temp.z().to_double());
  Vector_d bi=bufferpoint-Point_d(m_P0[(buffer_res_index-1)*3+2].x().to_double(),m_P0[(buffer_res_index-1)*3+2].y().to_double(),m_P0[(buffer_res_index-1)*3+2].z().to_double());
  Vector_d b21=P1[(buffer_res_index-1)*3+1]-P1[(buffer_res_index-1)*3];
  Vector_d b22=P1[(buffer_res_index-1)*3+2]-P1[(buffer_res_index-1)*3+1];
  Vector_d b23=P1[(buffer_res_index-1)*3+3]-P1[(buffer_res_index-1)*3+2];
  double deltaphi=MCU::get_dihedral_angle(b21,b22,b23)-MCU::get_dihedral_angle(b1,b2,b3)+MCU::get_dihedral_angle(b1,b2,bi);
  while(deltaphi<-M_PI)
    deltaphi+=2*M_PI;
  while(deltaphi>M_PI)
    deltaphi+=-2*M_PI;

  MCU::set_coordinates_n(std::sqrt(bi.squared_length()),MCU::get_bond_angle(b2,bi),deltaphi,P1[(buffer_res_index-1)*3],P1[(buffer_res_index-1)*3+1],P1[(buffer_res_index-1)*3+2],bufferpoint);
  m_modified_atom_positions.push_back(bufferpoint);
  std::string atomline="ATOM  ";
  for(unsigned j=0;j<5-std::to_string(S.get_graph()[*i].atom->atom_serial_number()).length();j++)
    atomline+=" ";
  atomline+=std::to_string(S.get_graph()[*i].atom->atom_serial_number());
  atomline+=" ";
  for(unsigned j=0;j<4-S.get_graph()[*i].atom->atom_name().length();j++)
    atomline+=" ";
  atomline+=S.get_graph()[*i].atom->atom_name();
  atomline+=S.get_graph()[*i].atom->alternate_location();
  atomline+=S.get_graph()[*i].atom->residue_name();
  atomline+=" ";
  atomline+=S.get_graph()[*i].atom->chain_identifier();
  for(unsigned j=0;j<4-std::to_string(S.get_graph()[*i].atom->residue_sequence_number()).length();j++) atomline+=" ";
  atomline+=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());
  atomline+=S.get_graph()[*i].atom->insertion_code();
  atomline+="   ";
  atomline+=std::to_string(bufferpoint.x()).substr(0,8);
  atomline+=std::to_string(bufferpoint.y()).substr(0,8);
  atomline+=std::to_string(bufferpoint.z()).substr(0,8);
  pdbout<<atomline<<std::endl;
  
  m_num_atoms_dumped++;
  // std::cerr << m_num_atoms_dumped << " " << atomline << "\n";//was:debug
}

template <class Traits>
void T_Tripeptide_loop_closure_engine<Traits>::
write_atom_outside(Covalent_structure& S, typename Covalent_structure::Particles_iterator i, std::ofstream& pdbout){
  std::string atomline="ATOM  ";
  for(unsigned j=0;j<5-std::to_string(S.get_graph()[*i].atom->atom_serial_number()).length();j++)
    atomline+=" ";
  atomline+=std::to_string(S.get_graph()[*i].atom->atom_serial_number());
  atomline+=" ";
  for(unsigned j=0;j<4-S.get_graph()[*i].atom->atom_name().length();j++)
    atomline+=" ";
  atomline+=S.get_graph()[*i].atom->atom_name();
  atomline+=S.get_graph()[*i].atom->alternate_location();
  atomline+=S.get_graph()[*i].atom->residue_name();
  atomline+=" ";
  atomline+=S.get_graph()[*i].atom->chain_identifier();
  for(unsigned j=0;j<4-std::to_string(S.get_graph()[*i].atom->residue_sequence_number()).length();j++) atomline+=" ";
  atomline+=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());
  atomline+=S.get_graph()[*i].atom->insertion_code();
  atomline+="   ";
  atomline+=std::to_string(S.get_graph()[*i].atom->x()).substr(0,8);
  atomline+=std::to_string(S.get_graph()[*i].atom->y()).substr(0,8);
  atomline+=std::to_string(S.get_graph()[*i].atom->z()).substr(0,8);
  pdbout<<atomline<<std::endl; 
  
  m_num_atoms_dumped++;
  //std::cerr << m_num_atoms_dumped << " " << atomline << "\n";//was:debug
}


template <class Traits>
void T_Tripeptide_loop_closure_engine<Traits>::run(unsigned verbose, std::ostream& out){
  std::vector<Point_d> P1(9);
  std::vector<Point_d> P0_d(9);
  
  //Computes solutions

  // m_second_residue_index=0;//Tim:unfinished

  m_sols_coords.reserve(16);
  
  TLC_solver tlc_solver;

  // m_constraints.dump(out);
  tlc_solver(m_constraints, m_sols_coords, verbose, out);
  
  std::cerr << "\nTLC: num solutions found is " << m_sols_coords.size() << "\n";
  if(m_sols_coords.size()==0){
    std::cout << " No solutions found corresponding to specification" << std::endl;
    return; 
  }

  //For all solutions write pdb
  for(unsigned i=0;i<P0_d.size();i++)	P0_d[i] = Point_d(m_P0[i][0].to_double(),m_P0[i][1].to_double(),m_P0[i][2].to_double());
  for(unsigned soln=0; soln < m_sols_coords.size();soln++)
    {
      //double rmsd=0;
      for(unsigned i=0;i<P1.size();i++)  P1[i] = Point_d(m_sols_coords[soln][i*3].to_double(), m_sols_coords[soln][i*3+1].to_double(), m_sols_coords[soln][i*3+2].to_double());

      /*
	for(unsigned i=2;i<7;i++)
	{
	rmsd+=(P0_d[i]-P1[i]).squared_length();
	//std::cout <<std::endl << P0_d[i] <<" "<< P1[i] <<" "<<  (P0_d[i]-P1[i]).squared_length()<<std::endl;
	}
	rmsd=std::sqrt(rmsd/5);
	std::cout <<std::endl << rmsd<<std::endl;*/

      unsigned buffer_res_index=0;
      unsigned num_pts=0; // num pts dumped

      //Tim: get rotations around Ca Ca axis to rotate potential rigid bodies between residues; unfinished
      /*
      double dangle1,dangle2,rotation[2];
      for(unsigned i=0;i<2;i++){
	dangle1=MCU::get_dihedral_angle(P0_d[i*3+1]-P0_d[i*3+2],P0_d[i*3+4]-P0_d[i*3+1],P0_d[i*3+3]-P0_d[i*3+4]);
	if(dangle1<0)  dangle1+=2*M_PI;
	dangle2=MCU::get_dihedral_angle(P1[i*3+1]-P1[i*3+2],P1[i*3+4]-P1[i*3+1],P1[i*3+3]-P1[i*3+4]);
	if(dangle2<0)  dangle2+=2*M_PI;
	rotation[i] = dangle2-dangle1;
	if(rotation[i]<0) rotation[i]+=2*M_PI;
      }
      */
      
      //Create outputfile of solution n
      std::string outputfolder="";
      std::string ofpath="";
      std::string odir = m_options.output_directory();
      if(m_options.pdb_fpath().rfind("/") != std::string::npos) ofpath=m_options.pdb_fpath().substr(m_options.pdb_fpath().rfind("/") + 1);
      else 	                                                ofpath=m_options.pdb_fpath();
      ofpath.replace(ofpath.end()-4,ofpath.end(),"-solution-"+std::to_string(soln+1)+".pdb");
      if(odir.size()>0 && odir.back()!='/')	odir += "/";
      ofpath = odir + m_options.output_prefix()+ofpath;
      std::ofstream pdbout (ofpath, std::ofstream::out);
      
      //get Point coordinates
      for(typename Protein_representation::Polypeptide_chains_iterator it = m_protein->chains_begin(); 	it != m_protein->chains_end(); it++)
	{
	  Polypeptide_chain_representation* P =& it->second;
	  Covalent_structure S=P->get_covalent_structure();
	  unsigned ccc=0;
	  for(typename Covalent_structure::Particles_iterator i=S.particles_begin(true); i != S.particles_end(true); i++, ccc++)
	    {
	      if(! S.is_embedded(*i)) continue;

	      // resid and insertion code
	      std::string resid=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());
	      char ins=S.get_graph()[*i].atom->insertion_code();
	      if(ins!=' ') 		resid+=ins;
	       
	      // Write ATOM lines of other chains
	      if(P->get_chain_id() != m_chainid && m_options.show_whole_protein()){
		write_atom_from_other_chain(S, i, pdbout);
		continue;
	      }

	      // Process the 3 atoms of a residue in TLC
	      while(buffer_res_index<3 && m_options.resids()[buffer_res_index]==resid)
		{
		  std::string at_name = S.get_graph()[*i].atom->atom_name();
		  if (at_name == "N") {
		    write_atom_N(S, i, soln, buffer_res_index, pdbout); num_pts++;}
		  else if(at_name == "CA") {
		    write_atom_CA(S, i, soln, buffer_res_index, pdbout); num_pts++;}
		  else if(at_name == "C") {
		    write_atom_C(S, i, soln, buffer_res_index, pdbout); num_pts++;}
		  
		  i++;
		  assert( S.is_embedded(*i) );
		  assert(i != S.particles_end());
		  
		  std::string resid_tmp=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());
		  ins=S.get_graph()[*i].atom->insertion_code();
		  if(ins!=' ')   resid_tmp += ins;
		  if(resid != resid_tmp)
		    {
		      resid = resid_tmp;
		      buffer_res_index+=1;
		    }
		}// processing one of the three residues
			  
	      // Write ATOM lines in between residues specificatied as input:ATT rigid transformation
	      // if(buffer_res_index >0 && buffer_res_index<3 && m_options.resids()[buffer_res_index]!=resid){
	      if((buffer_res_index==1 ||  buffer_res_index==2)  && m_options.resids()[buffer_res_index] != resid){

		//if(!(S.get_graph()[*i].atom->atom_name()=="N" || S.get_graph()[*i].atom->atom_name()=="CA" || S.get_graph()[*i].atom->atom_name()=="C") && !m_options.show_side_chains())
		 // {m_p++; continue; }

		std::string at_name = S.get_graph()[*i].atom->atom_name();
		if(at_name =="N" ||  at_name == "CA" || at_name =="C")
		  write_atom_inbetween(S, i, soln, buffer_res_index, P1, pdbout);
	      }
	      // Write ATOM lines outside residues specificatied as input
	      else if(m_options.show_whole_protein())
		write_atom_outside(S, i, pdbout);


	    }// for on particles


	}// for on chains
      pdbout.close();
      
      /* Tim:unfinished     
      double dist1,dist2,angle1,angle2,tangle1,tangle2;
      for(unsigned i=1;i<m_modified_atom_positions.size()-2;i++)
	{
	  dist1=(m_initial_atom_positions[i+1]-m_initial_atom_positions[i]).squared_length();
	  dist2=(m_modified_atom_positions[i+1]-m_modified_atom_positions[i]).squared_length();
	  if(std::abs(dist2-dist1)>0.00001)
	    std::cout<< std::abs(dist2-dist1) << std::endl;
	}
      for(unsigned i=1;i<m_modified_atom_positions.size()-1;i++)
	{
	  angle1=MCU::get_bond_angle(m_initial_atom_positions[i]-m_initial_atom_positions[i-1],m_initial_atom_positions[i+1]-m_initial_atom_positions[i]);
	  angle2=MCU::get_bond_angle(m_modified_atom_positions[i]-m_modified_atom_positions[i-1],m_modified_atom_positions[i+1]-m_modified_atom_positions[i]);
	  if(std::abs(angle2-angle1)>0.00001)
	    std::cout<< std::abs(angle2-angle1) << std::endl;
	}
      for(unsigned i=1;i<m_modified_atom_positions.size()-4;i++)
	{
	  if(i+1 == m_second_residue_index || i == m_second_residue_index)
	    continue;
	  tangle1=MCU::get_dihedral_angle(m_initial_atom_positions[i+1]-m_initial_atom_positions[i],m_initial_atom_positions[i+2]-m_initial_atom_positions[i+1],m_initial_atom_positions[i+3]-m_initial_atom_positions[i+2]);
	  tangle2=MCU::get_dihedral_angle(m_modified_atom_positions[i+1]-m_modified_atom_positions[i],m_modified_atom_positions[i+2]-m_modified_atom_positions[i+1],m_modified_atom_positions[i+3]-m_modified_atom_positions[i+2]);
	  if(std::abs(tangle2-tangle1)>0.00001)
	    std::cout<< std::abs(tangle2-tangle1) << std::endl;
	}
      */

      // clear atom embeddings for the current solution
      m_modified_atom_positions.clear();
    }// for solutions
  
}// run


 }// namespace CSB
}// namespace SBL
