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

// Atom
#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>
#include <SBL/CSB/Particle_info_proteins.hpp>
// MCS
#include <SBL/CSB/Molecular_covalent_structure.hpp>
// Builder
// #include <SBL/CSB/Molecular_covalent_structure_builder_for_proteins.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder_biomolecules.hpp>
// Loader
#include <SBL/IO/Molecular_covalent_structure_loader.hpp>
// Protein
#include <SBL/CSB/Polypeptide_chain_representation.hpp>
#include <SBL/CSB/Protein_representation.hpp>
#include <SBL/IO/Protein_representation_loader.hpp>

#include <boost/filesystem.hpp>
#include <boost/program_options.hpp>
#include <SBL/CSB/Tripeptide_loop_closure_utilities.hpp>
//#include <SBL/CSB/tlc.hpp>

namespace SBL
{

  namespace Modules
  {
    class Tripeptide_loop_closure_module : public SBL::Modules::Module_base
    {
        //computes coordinates and outputs a modifed pdb file
    public:
        //! [typedefs]
        typedef SBL::CSB::T_Conformation_traits<std::vector<CGAL::Gmpfr> >    Conformation_traits;
        typedef Conformation_traits::Conformation            Conformation;
        typedef CGAL::Algebraic_kernel_d_1<CGAL::Gmpq> K;
        typedef SBL::CSB::T_Tripeptide_loop_closure<K> get_loop_solutions;
        typedef CGAL::Gmpfr NT;
        typedef CGAL::Point_3<CGAL::Cartesian<CGAL::Gmpfr>> Point;
        typedef CGAL::Point_3<CGAL::Cartesian<double>> Point_d;
        typedef CGAL::Vector_3<CGAL::Cartesian<CGAL::Gmpfr>> Vector;
        typedef CGAL::Vector_3<CGAL::Cartesian<double>> Vector_d;
        typedef SBL::GT::T_Point_cloud_rigid_registration_3<double> registration;
      

      // MCU
        typedef SBL::CSB::Molecular_coordinates_utilities MCU;

      // Atom
	  // Atom
            typedef SBL::Models::T_Atom_with_hierarchical_info_traits<>                               Particle_traits;
            typedef SBL::CSB::T_Particle_info_for_proteins<Particle_traits>                           Particle_info;
            typedef SBL::CSB::T_Particle_info_traits<Particle_info>                                   Particle_info_traits;
	  // MCS: builder and loader
	  typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info>                                                   Covalent_structure;
	  typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<Covalent_structure>                         Covalent_structure_builder;
	  typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<Covalent_structure>                         MCS_builder_proteins;
	  typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_nucleic_acids<Covalent_structure>                    MCS_builder_NA;
	  typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_biomolecules<MCS_builder_proteins, MCS_builder_NA>   MCS_builder_biomols;
	  typedef SBL::IO::T_Molecular_covalent_structure_loader<MCS_builder_biomols>                                       MCS_loader_biomols;
	  // Protein
	  typedef SBL::CSB::T_Polypeptide_chain_representation <Particle_traits, Covalent_structure, Conformation>   Polypeptide_chain_representation;
	  typedef SBL::CSB::T_Protein_representation<Polypeptide_chain_representation> Protein_representation;
	  typedef SBL::IO::T_Protein_representation_loader<Protein_representation, MCS_loader_biomols>     Protein_representation_loader; // Protein_loader_HIT;
	  // typedef SBL::IO::T_Protein_representation_loader<Protein_representation>           Protein_representation_loader;
/*
        typedef SBL::Models::T_Atom_with_hierarchical_info_traits<>                               Particle_traits;
        typedef SBL::CSB::T_Particle_info_for_proteins<Particle_traits>                           Particle_info;
        typedef SBL::CSB::T_Particle_info_traits<Particle_info>                                   Particle_info_traits;

        typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info>                           Covalent_structure;
        typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<Covalent_structure> Covalent_structure_builder;
        typedef SBL::CSB::T_Polypeptide_chain_representation <Particle_traits, Covalent_structure, Conformation>   Polypeptide_chain_representation;
        typedef SBL::CSB::T_Protein_representation<Polypeptide_chain_representation> Protein_representation;
        typedef SBL::IO::T_Protein_representation_loader<Protein_representation>           Protein_representation_loader;
*/

        typedef SBL::CSB::T_Tripeptide_loop_closure<K> get_polynomial;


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
        Protein_representation* m_prot;
        std::vector<Point> m_P0;
        SBL::CSB::T_Tripeptide_constraints<NT> m_Constraints;
        bool m_show_whole_protein;
        bool m_show_side_chains;
        //void set_prot(Protein_representation& prot){this->prot=&prot;}
    public:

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
      void run(unsigned verbose, std::ostream& out)
      {

          std::vector<std::array<CGAL::Gmpfr,27>> coords;
          coords.reserve(16);
          get_loop_solutions get_soltns;
          std::vector<Point_d> P1(9);
          std::vector<Point_d> P0_d(9);
          Point_d bufferpoint;
          //Computes solutions
          get_soltns(m_Constraints,coords,verbose,out);

          if(coords.size()==0){
              std::cout << " No solutions found corresponding to specification" << std::endl;}
          else
          {

              Protein_representation_loader loader;
              typename Protein_representation_loader::Molecular_covalent_structure_loader& prl_mcsl = loader.get_molecular_covalent_structure_loader();
              prl_mcsl.set_loaded_file_paths({m_pdb_file_path});
              prl_mcsl.set_loaded_occupancy_mode(3);
              loader.load(false, out);
              m_prot = loader.get_protein_representations()[0];
              //For all solutions write pdb
              for(unsigned soln=0;soln<coords.size();soln++)
              {

                  //std::cout <<std::endl << soln <<std::endl;
                  //double rmsd=0;
                  for(unsigned i=0;i<P1.size();i++)
                      P1[i]=Point_d(coords[soln][i*3].to_double(),coords[soln][i*3+1].to_double(),coords[soln][i*3+2].to_double());
                  for(unsigned i=0;i<P0_d.size();i++)
                      P0_d[i]=Point_d(m_P0[i][0].to_double(),m_P0[i][1].to_double(),m_P0[i][2].to_double());/*
                  for(unsigned i=2;i<7;i++)
                  {
                      rmsd+=(P0_d[i]-P1[i]).squared_length();
                      //std::cout <<std::endl << P0_d[i] <<" "<< P1[i] <<" "<<  (P0_d[i]-P1[i]).squared_length()<<std::endl;
                  }
                  rmsd=std::sqrt(rmsd/5);
                  std::cout <<std::endl << rmsd<<std::endl;*/

                  int buffer_res_index=0;
                  unsigned p=0;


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
                          if(P->get_chain_id()!=m_chainid)
                          {
                              if(!m_show_whole_protein)
                                  continue;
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
                          // Write ATOM lines of concerned chain
                          else
                          if(S.is_embedded(*i))
                          {
                              std::string resid=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());
                              char ins=S.get_graph()[*i].atom->insertion_code();
                              if(ins!=' ')
                                  resid+=ins;

                              // Write ATOM lines in residues specificatied as input
                              while(m_resids[buffer_res_index]==resid && i != S.particles_end(false))
                              {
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
                                      atomline+=std::to_string(mpfr_get_d(coords[soln][buffer_res_index*9].fr(),MPFR_RNDN)).substr(0,8);
                                      atomline+=std::to_string(mpfr_get_d(coords[soln][buffer_res_index*9+1].fr(),MPFR_RNDN)).substr(0,8);
                                      atomline+=std::to_string(mpfr_get_d(coords[soln][buffer_res_index*9+2].fr(),MPFR_RNDN)).substr(0,8);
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
                                      atomline+=std::to_string(mpfr_get_d(coords[soln][buffer_res_index*9+3].fr(),MPFR_RNDN)).substr(0,8);
                                      atomline+=std::to_string(mpfr_get_d(coords[soln][buffer_res_index*9+4].fr(),MPFR_RNDN)).substr(0,8);
                                      atomline+=std::to_string(mpfr_get_d(coords[soln][buffer_res_index*9+5].fr(),MPFR_RNDN)).substr(0,8);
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
                                      atomline+=std::to_string(mpfr_get_d(coords[soln][buffer_res_index*9+6].fr(),MPFR_RNDN)).substr(0,8);
                                      atomline+=std::to_string(mpfr_get_d(coords[soln][buffer_res_index*9+7].fr(),MPFR_RNDN)).substr(0,8);
                                      atomline+=std::to_string(mpfr_get_d(coords[soln][buffer_res_index*9+8].fr(),MPFR_RNDN)).substr(0,8);
                                      pdbout<<atomline<<std::endl;
                                  }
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
                              // Write ATOM lines in between residues specificatied as input:ATT rigid transformation
                              if(buffer_res_index>0 && buffer_res_index<3 && m_resids[buffer_res_index]!=resid)
                              {
                                  if(!(S.get_graph()[*i].atom->atom_name()=="N" || S.get_graph()[*i].atom->atom_name()=="CA" || S.get_graph()[*i].atom->atom_name()=="C") && !m_show_side_chains)
                                  {
                                      p++;
                                      continue;

                                  }

                                          bufferpoint=Point_d(S.get_graph()[*i].atom->x(),S.get_graph()[*i].atom->y(),S.get_graph()[*i].atom->z());// pt to which the tsrf is applied; from the grpah since its coords were not changed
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
                                          p++;
                              }

                              // Write ATOM lines outside residues specificatied as input
                              else if(m_show_whole_protein){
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
                          }
                      }
                  }
                  pdbout.close();
              }

          }
      }
    };
  }
}




#endif
