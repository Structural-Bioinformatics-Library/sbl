#ifndef _TRIPEPTIDE_LOOP_CLOSURE_MODULE_HPP_
#define _TRIPEPTIDE_LOOP_CLOSURE_MODULE_HPP_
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
#include <SBL/CSB/Conformation_traits_vector.hpp>
#include <SBL/GT/Point_cloud_rigid_registration_3.hpp>
#include <SBL/Modules/Module_based_workflow.hpp>
#include <CGAL/Gmpfi.h>
#include <iostream>
#include <sstream>
#include <iterator>
#include <algorithm>



#include <boost/filesystem.hpp>
#include <boost/program_options.hpp>

#include <SBL/CSB/Tripeptide_loop_closure_utilities.hpp>

#include "TLC_traits.hpp"


// What is needed to run TLC
class TLC_interface{
public:
  std::string m_pdb_fpath;
  char m_chainid;
  std::vector<std::string> m_resids;
  double m_precision_factor m_pf;
  
  // Protein_representation* m_prot;
  void set_pdb_fpath(std::string fpath) {m_pdb_fpath = fpath;}

  void set_chainid(char c) { m_chainid = c;}
  
  void set_resids(std::string resids){
      std::istringstream iss(resids);
      // m_resids = std::vector<std::string> resids((std::istream_iterator<WordDelimitedBydash>(iss)),std::istream_iterator<WordDelimitedBydash>());
      m_resids = std::vector<std::string>((std::istream_iterator<WordDelimitedBydash>(iss)),std::istream_iterator<WordDelimitedBydash>());
  }

  void set_show_side_chains(bool b)   {m_show_side_chains=b;}
  void set_show_whole_protein(bool b) {m_show_whole_protein=b;}
};



class Tripeptide_loop_closure_engine
    {
        //! [typedefs]
    protected:
        std::string m_pdb_file_path;
        std::string m_prefix;
        std::string m_outputfolder;
        //bool m_data;
        //bool m_internal;
        //bool m_standard;
        std::vector<std::string> m_resids;
        char m_chainid;
        Protein_representation* m_prot = NULL;
        std::vector<Point> m_P0;
        SBL::CSB::T_Tripeptide_constraints<NT> m_Constraints;
        bool m_show_whole_protein;
        bool m_show_side_chains;
        //void set_prot(Protein_representation& prot){this->prot=&prot;}

      std::vector<std::array<CGAL::Gmpfr,27>> m_coords;

    protected:
      void write_line_atom_from_other_chain(Covalent_structure& S, Covalent_structure::Particles_iterator i, std::ofstream& pdbout);
      void write_N_CA_C(Covalent_structure& S, Covalent_structure::Particles_iterator i, unsigned soln, unsigned buffer_res_index, std::ofstream& pdbout);
      void write_atom_inbetween(Covalent_structure& S, Covalent_structure::Particles_iterator i, unsigned buffer_res_index, std::ofstream& pdbout);
      void write_atom_outside(Covalent_structure& S, Covalent_structure::Particles_iterator i, std::ofstream& pdbout);
      
    public:
      Tripeptide_loop_closure_engine();
      
        bool& show_whole_protein(){return m_show_whole_protein;}
        bool& show_side_chains(){return m_show_side_chains;}
        std::string& get_pdb_file_path(){return m_pdb_file_path;}
        std::string& get_prefix(){return m_prefix;}
        std::string& get_outputfolder(){return m_outputfolder;}
        //bool& use_data(){return m_data_or_not;}
        //bool& use_internal_file(){return m_internal_or_not;}
        //bool& use_standard_internal(){return m_standard_or_not;}
        std::vector<std::string>& get_res_ids(){return m_resids;}
        char& get_chain_id(){return m_chainid;}
        //double& get_precision_factor(){return m_precision;}
        SBL::CSB::T_Tripeptide_constraints<NT>& get_constraints(){return m_Constraints;}
        std::vector<Point>& get_P0(){return m_P0;}
      
      void run(unsigned verbose, std::ostream& out);

    }; // end class


 void set_loader_options(int argc, char *argv[])
  {



 
  }



 


void Tripeptide_loop_closure_engine::
write_line_atom_from_other_chain(Covalent_structure& S, Covalent_structure::Particles_iterator i, std::ofstream& pdbout)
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
  for(unsigned j=0;j<4-std::to_string(S.get_graph()[*i].atom->residue_sequence_number()).length();j++)
    atomline+=" ";
  atomline+=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());
  atomline+=S.get_graph()[*i].atom->insertion_code();
  atomline+="   ";
  atomline+=std::to_string(S.get_graph()[*i].atom->x()).substr(0,8);
  atomline+=std::to_string(S.get_graph()[*i].atom->y()).substr(0,8);
  atomline+=std::to_string(S.get_graph()[*i].atom->z()).substr(0,8);
  pdbout<<atomline<<std::endl;
}

void Tripeptide_loop_closure_engine::
write_N_CA_C(Covalent_structure& S, Covalent_structure::Particles_iterator i, unsigned soln, unsigned buffer_res_index, std::ofstream& pdbout){

  if(S.get_graph()[*i].atom->atom_name()=="N")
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
      for(unsigned j=0;j<4-std::to_string(S.get_graph()[*i].atom->residue_sequence_number()).length();j++)
	atomline+=" ";
      atomline+=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());
      atomline+=S.get_graph()[*i].atom->insertion_code();
      atomline+="   ";
      atomline+=std::to_string(mpfr_get_d(m_coords[soln][buffer_res_index*9].fr(),MPFR_RNDN)).substr(0,8);
      atomline+=std::to_string(mpfr_get_d(m_coords[soln][buffer_res_index*9+1].fr(),MPFR_RNDN)).substr(0,8);
      atomline+=std::to_string(mpfr_get_d(m_coords[soln][buffer_res_index*9+2].fr(),MPFR_RNDN)).substr(0,8);
      pdbout<<atomline<<std::endl;
    }
  else if(S.get_graph()[*i].atom->atom_name()=="CA")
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
      for(unsigned j=0;j<4-std::to_string(S.get_graph()[*i].atom->residue_sequence_number()).length();j++)
	atomline+=" ";
      atomline+=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());
      atomline+=S.get_graph()[*i].atom->insertion_code();
      atomline+="   ";
      atomline+=std::to_string(mpfr_get_d(m_coords[soln][buffer_res_index*9+3].fr(),MPFR_RNDN)).substr(0,8);
      atomline+=std::to_string(mpfr_get_d(m_coords[soln][buffer_res_index*9+4].fr(),MPFR_RNDN)).substr(0,8);
      atomline+=std::to_string(mpfr_get_d(m_coords[soln][buffer_res_index*9+5].fr(),MPFR_RNDN)).substr(0,8);
      pdbout<<atomline<<std::endl;
    }
  else if(S.get_graph()[*i].atom->atom_name()=="C")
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
      for(unsigned j=0;j<4-std::to_string(S.get_graph()[*i].atom->residue_sequence_number()).length();j++)
	atomline+=" ";
      atomline+=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());
      atomline+=S.get_graph()[*i].atom->insertion_code();
      atomline+="   ";
      atomline+=std::to_string(mpfr_get_d(m_coords[soln][buffer_res_index*9+6].fr(),MPFR_RNDN)).substr(0,8);
      atomline+=std::to_string(mpfr_get_d(m_coords[soln][buffer_res_index*9+7].fr(),MPFR_RNDN)).substr(0,8);
      atomline+=std::to_string(mpfr_get_d(m_coords[soln][buffer_res_index*9+8].fr(),MPFR_RNDN)).substr(0,8);
      pdbout<<atomline<<std::endl;
    }
}


void Tripeptide_loop_closure_engine::
write_atom_inbetween(Covalent_structure& S, Covalent_structure::Particles_iterator i, unsigned buffer_res_index, std::ofstream& pdbout)
{
  std::vector<Point_d> P1(9);

 Point_d bufferpoint = Point_d(S.get_graph()[*i].atom->x(),S.get_graph()[*i].atom->y(),S.get_graph()[*i].atom->z());// pt to which the tsrf is applied; from the grpah since its coords were not changed
  Vector temp=m_P0[(buffer_res_index-1)*3+1]-m_P0[(buffer_res_index-1)*3];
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
  if(deltaphi<-M_PI)
    deltaphi+=2*M_PI;
  else if (deltaphi>M_PI)
    deltaphi+=-2*M_PI;
					  
  // do the calculation
  MCU::set_coordinates_n(std::sqrt(bi.squared_length()),MCU::get_bond_angle(b2,bi),deltaphi,P1[(buffer_res_index-1)*3],P1[(buffer_res_index-1)*3+1],P1[(buffer_res_index-1)*3+2],bufferpoint);
					  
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
  for(unsigned j=0;j<4-std::to_string(S.get_graph()[*i].atom->residue_sequence_number()).length();j++)
    atomline+=" ";
  atomline+=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());
  atomline+=S.get_graph()[*i].atom->insertion_code();
  atomline+="   ";
  atomline+=std::to_string(bufferpoint.x()).substr(0,8);
  atomline+=std::to_string(bufferpoint.y()).substr(0,8);
  atomline+=std::to_string(bufferpoint.z()).substr(0,8);
  pdbout<<atomline<<std::endl;
  // p++;
}

void 	write_atom_outside(Covalent_structure& S, Covalent_structure::Particles_iterator i, std::ofstream& pdbout){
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
  for(unsigned j=0;j<4-std::to_string(S.get_graph()[*i].atom->residue_sequence_number()).length();j++)
    atomline+=" ";
  atomline+=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());
  atomline+=S.get_graph()[*i].atom->insertion_code();
  atomline+="   ";
  atomline+=std::to_string(S.get_graph()[*i].atom->x()).substr(0,8);
  atomline+=std::to_string(S.get_graph()[*i].atom->y()).substr(0,8);
  atomline+=std::to_string(S.get_graph()[*i].atom->z()).substr(0,8);
  pdbout<<atomline<<std::endl;
}

void Tripeptide_loop_closure_engine::run(unsigned verbose, protein, std::ostream& out){

  m_prot = protein;

          m_coords.reserve(16);
          get_loop_solutions get_soltns;
          std::vector<Point_d> P1(9);
          std::vector<Point_d> P0_d(9);
          Point_d bufferpoint;
          //Computes solutions
          get_soltns(m_Constraints, m_coords, verbose, out);
	  
          if(m_coords.size()==0){
	    std::cout << " No solutions found corresponding to specification" << std::endl;
	    return; 
	  }
          




	  //For all solutions write pdb
	  for(unsigned soln=0; soln < m_coords.size();soln++)
	    {

	      //std::cout <<std::endl << soln <<std::endl;
	      //double rmsd=0;
	      for(unsigned i=0;i<P1.size();i++)
		P1[i]=Point_d(m_coords[soln][i*3].to_double(), m_coords[soln][i*3+1].to_double(), m_coords[soln][i*3+2].to_double());
	      for(unsigned i=0;i<P0_d.size();i++)
		P0_d[i]=Point_d(m_P0[i][0].to_double(),m_P0[i][1].to_double(),m_P0[i][2].to_double());
	      /*
		for(unsigned i=2;i<7;i++)
		{
		rmsd+=(P0_d[i]-P1[i]).squared_length();
		//std::cout <<std::endl << P0_d[i] <<" "<< P1[i] <<" "<<  (P0_d[i]-P1[i]).squared_length()<<std::endl;
		}
		rmsd=std::sqrt(rmsd/5);
		std::cout <<std::endl << rmsd<<std::endl;*/

	      unsigned buffer_res_index=0;
	      unsigned p=0; // todo xfc check


	      //Create outputfile of solution n
	      std::string outputfolder="";
	      std::string outputname="";
	      if(m_pdb_file_path.rfind("/") != std::string::npos)
		outputname=m_pdb_file_path.substr(m_pdb_file_path.rfind("/") + 1);
	      else
		outputname=m_pdb_file_path;
	      outputname.replace(outputname.end()-4,outputname.end(),"-solution-"+std::to_string(soln+1)+".pdb");
	      if(m_outputfolder==".")
		m_outputfolder="";
	      else if(m_outputfolder.size()>0 && m_outputfolder.back()!='/')
		m_outputfolder+="/";
	      outputname=m_outputfolder+m_prefix+outputname;
	      std::ofstream pdbout (outputname, std::ofstream::out);

	      //get Point coordinates
	      for(Protein_representation::Polypeptide_chains_iterator it = m_prot->chains_begin(); it != m_prot->chains_end(); it++)
		{
		  Polypeptide_chain_representation* P =& it->second;
		  Covalent_structure S=P->get_covalent_structure();
		  
		  for(Covalent_structure::Particles_iterator i=S.particles_begin(true); i != S.particles_end(true); i++)
		    {
		      // Write ATOM lines of other chains
		      if(P->get_chain_id() != m_chainid && m_show_whole_protein)
			write_line_atom_from_other_chain(S, i, pdbout);

		      // Write ATOM lines of concerned chain
		      else if(S.is_embedded(*i))
			{
			  std::string resid=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());
			  char ins=S.get_graph()[*i].atom->insertion_code();
			  if(ins!=' ')
			    resid+=ins;

			  // Write ATOM lines in residues specificatied as input
			  while(m_resids[buffer_res_index]==resid && i != S.particles_end(false))
			    {
			      write_N_CA_C(S, i, soln, buffer_res_index, pdbout);
			      i++;
			      if(i != S.particles_end(false) && S.is_embedded(*i))
				{
				  std::string buffer=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());
				  ins=S.get_graph()[*i].atom->insertion_code();
				  if(ins!=' ')
				    buffer+=ins;
				  if(resid!=buffer)
				    {
				      resid=buffer;
				      buffer_res_index+=1;
				      continue;
				    }
				}

			    }
			  
			  // xfc todo check
			  // Write ATOM lines in between residues specificatied as input:ATT rigid transformation
			  if(buffer_res_index>0 && buffer_res_index<3 && m_resids[buffer_res_index]!=resid){
			    if(!(S.get_graph()[*i].atom->atom_name()=="N" || S.get_graph()[*i].atom->atom_name()=="CA" || S.get_graph()[*i].atom->atom_name()=="C") && !m_show_side_chains)
			      {p++; continue; }
			    write_atom_inbetween(S, i, buffer_res_index, pdbout); p++;
			  }
			  // Write ATOM lines outside residues specificatied as input
			  else if(m_show_whole_protein)
			    write_atom_outside(S, i, pdbout);

			}// S.is_embedded()
		    }// for on particles
                  pdbout.close();
		}// for on chains
	    }// for solutoins
}// run

#endif
