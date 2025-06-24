#ifndef _TRIPEPTIDE_LOOP_CLOSURE_CONSTRAINTS_HPP_
#define _TRIPEPTIDE_LOOP_CLOSURE_CONSTRAINTS_HPP_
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
//#include <SBL/Modules/Module_based_workflow.hpp>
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
//#include <SBL/CSB/Molecular_covalent_structure_builder_for_proteins.hpp>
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
// todo flesh out this class + pull back the loader

namespace SBL
{

  namespace IO
  {
  // class Tripeptide_constraints_loader_from_pdb;

  class Tripeptide_constraints_loader_from_pdb : public SBL::IO::Loader_base//Loads Constraints for tripeptide loop closure from pdb file
        {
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
	  
	  typedef SBL::CSB::T_Tripeptide_loop_closure<K> get_polynomial;

            //! [typedefs]
        protected:
          std::string m_pdb_file_path;
          std::string m_internalfilepath;
          std::string m_anchorfilepath;
          bool m_data_or_not;
          bool m_internal_or_not;
          bool m_anchor_or_not;
          bool m_standard_or_not;
          std::vector<std::string> m_resids;
          char m_chainid;
          double m_precision;
          Protein_representation m_prot;
          NT m_bond_angles[7],m_bond_length[6],m_torsion_angles[2];
          std::vector<Point> m_P0;

        public:
          std::string& get_pdb_file_path(){return m_pdb_file_path;}
          std::string& get_internal_file_path(){return m_internalfilepath;}
          std::string& get_anchor_file_path(){return m_internalfilepath;}
          bool& use_data(){return m_data_or_not;}
          bool& use_anchor_file(){return m_anchor_or_not;}
          bool& use_internal_file(){return m_internal_or_not;}
          bool& use_standard_internal(){return m_standard_or_not;}
          std::vector<std::string>& get_res_ids(){return m_resids;}
          char& get_chain_id(){return m_chainid;}
          double& get_precision_factor(){return m_precision;}
          std::vector<Point>& get_P0(){return m_P0;}

          boost::program_options::options_description add_options(void)
          {
            boost::program_options::options_description options("Constraints Loader");
            options.add_options()("filename,f", boost::program_options::value<boost::filesystem::path>(), "Input pdb file(must have .pdb suffix).")
            ("standard-internals,s", boost::program_options::bool_switch()->default_value(false),  "Use standard internal values")
            ("user-defined-internals,i", boost::program_options::value<boost::filesystem::path>(),  "specify internal values using a file")
            ("anchor-positions-file", boost::program_options::value<boost::filesystem::path>(),  "specify anchor positions using a file")
            ("data-internals", boost::program_options::bool_switch()->default_value(true),  "Use the internals found in data(all backbone atoms in the loop must be present in the file).")
            ("resids", boost::program_options::value<std::string>(), "resids(idn) concateneted with eventual insertion codes(cn) in the format id1c1-id2c2-id3c3")
            ("chainid", boost::program_options::value<char>(), "id of the chain in which the loop is found")
            ("precision-factor,p", boost::program_options::value<double>(), "Allocated space to the mantissa is multiplied by this factor")
            ("show-whole-protein", boost::program_options::bool_switch()->default_value(false),  "add all atom lines outside the concerned segment to output")
            ("show-side-chains", boost::program_options::bool_switch()->default_value(false),  "rotate gap residues in between selected residues together with their side chain and add their side chain to output");

            return options;
          }
          bool load(unsigned verbose, std::ostream& out)
          {

              if(m_resids.size()!=3){
                  std::cerr << m_resids.size() <<" provide 3 residue ids seperated by - (option -r)" << std::endl; return false;}
              //! [loading pdb]
              //Loads the covalent structure and the conformation from a PDB file.
              Protein_representation_loader loader;
              typename Protein_representation_loader::Molecular_covalent_structure_loader& prl_mcsl = loader.get_molecular_covalent_structure_loader();
              NT::set_default_precision(NT::get_default_precision()*m_precision);
              prl_mcsl.set_loaded_file_paths({m_pdb_file_path});
              prl_mcsl.set_loaded_occupancy_mode(OP_MAX); // xfc; was 3: OP_NONE
              //loader.set_loaded_chains("C");
              bool b = loader.load(verbose, std::cout);
              if(!b)
                return false;
              m_prot = *(loader.get_protein_representations()[0]);
              get_loop_solutions get_soltns;
              //! [loading]
              int buffer_res_index=0;
              //bool missing_anchor=false;
              std::vector<Point> P0(9);
              //Alocate space for constraints
              NT bond_angles[7],bond_length[6],torsion_angles[2];
              //get Point coordinates
	      unsigned num_cf=0; // num coords found
              for(Protein_representation::Polypeptide_chains_iterator it = m_prot.chains_begin(); it != m_prot.chains_end(); it++)
              {
                  Polypeptide_chain_representation* P =& it->second;
                  Covalent_structure S=P->get_covalent_structure();
                  if(P->get_chain_id()!=m_chainid) continue;
		  
		  // process the correct chain
                  for(Covalent_structure::Particles_iterator i=S.particles_begin(); i != S.particles_end(); i++)
                  {
                      if(! S.is_embedded(*i)) continue;

                          std::string resid=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());
                          char ins=S.get_graph()[*i].atom->insertion_code();
                          if(ins!=' ') resid+=ins;

			  // find N CA C for resid
                          // while(m_resids[buffer_res_index]==resid && i != S.particles_end(false)) // particles_end(false): iter on non embedded particles ??? iter different from the one in for(;;) !!!
			  while(m_resids[buffer_res_index]==resid && i != S.particles_end()) // particles_end(false): iter on non embedded particles ??? iter different from the one in for(;;) !!!
			    {
                              //CGAL::Gmpfr x,y,z;
                              if(S.get_graph()[*i].atom->atom_name()=="N"){
                                  P0[buffer_res_index*3]=Point(NT(S.get_graph()[*i].atom->x()),NT(S.get_graph()[*i].atom->y()),NT(S.get_graph()[*i].atom->z()));std::string resid=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());num_cf++;}
                              else if(S.get_graph()[*i].atom->atom_name()=="CA"){
                                  P0[buffer_res_index*3+1]=Point(NT(S.get_graph()[*i].atom->x()),NT(S.get_graph()[*i].atom->y()),NT(S.get_graph()[*i].atom->z()));std::string resid=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());num_cf++;}
                              else if(S.get_graph()[*i].atom->atom_name()=="C"){
                                  P0[buffer_res_index*3+2]=Point(NT(S.get_graph()[*i].atom->x()),NT(S.get_graph()[*i].atom->y()),NT(S.get_graph()[*i].atom->z()));std::string resid=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());num_cf++;}
                              i++;

			      if (num_cf==9) break;
			      else 			      // update resid
                              // if(i != S.particles_end(false) && S.is_embedded(*i)) // xfc
				if(i != S.particles_end() && S.is_embedded(*i)){
                                  std::string buffer=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());
				  
                                  ins = S.get_graph()[*i].atom->insertion_code();
                                  if(ins!=' ') buffer+=ins;
				  // moved to the next residue: update resid and the index on the aa to find
                                  if(resid!=buffer && buffer_res_index<2){ // xfc resume here
                                      resid=buffer;
                                      buffer_res_index+=1;
                                      continue; // does not brake the iteration since nothing after in the while() !!!
                                  }
                              }// resid updated
			    }//while m_resids: find N CA C of resid
			  if (num_cf==9) break;//exit the for(;;) on particles
                  }// for S.particles_begin()
              }// iter on chains
	      assert(num_cf==9); // we must have found the (N,CA,C) of the 3 residues
	      
              //load constraints
              if(m_data_or_not)
              {
                  for(unsigned i=0;i<6;i++)
                      m_bond_length[i]=(P0[i+2]-P0[i+1]).squared_length().sqrt();
                  for(unsigned i=0;i<7;i++)
                      m_bond_angles[i]=MCU::get_bond_angle_ordered_vectors(P0[i+1]-P0[i],P0[i+2]-P0[i+1]);
                  for(unsigned i=0;i<2;i++)
                      m_torsion_angles[i]=MCU::get_torsion_angle(P0[i*3+2]-P0[i*3+1],P0[i*3+3]-P0[i*3+2],P0[i*3+4]-P0[i*3+3]);
              }
              else if(m_standard_or_not)
              {
                  mpfr_t pi;
                  mpfr_init2(pi, CGAL::Gmpfr::get_default_precision());
                  mpfr_const_pi(pi,MPFR_RNDN);
                  NT deg2rad(pi);
                  deg2rad=deg2rad/180;
                    NT b_na = 1.45e0, b_ac = 1.52e0, b_cn = 1.33e0;
                    NT ang_nac = CGAL::Gmpfr::mul(111.6,deg2rad), ang_acn = CGAL::Gmpfr::mul(117.5,deg2rad);
                    NT ang_cna = CGAL::Gmpfr::mul(120.0,deg2rad);
                    m_bond_length[0]=b_ac;
                    m_bond_length[1]=b_cn;
                    m_bond_length[2]=b_na;
                    m_bond_length[3]=b_ac;
                    m_bond_length[4]=b_cn;
                    m_bond_length[5]=b_na;

                    m_bond_angles[0]=ang_nac;
                    m_bond_angles[1]=ang_acn;
                    m_bond_angles[2]=ang_cna;
                    m_bond_angles[3]=ang_nac;
                    m_bond_angles[4]=ang_acn;
                    m_bond_angles[5]=ang_cna;
                    m_bond_angles[6]=ang_nac;

                    m_torsion_angles[0] = M_PI;
                    m_torsion_angles[1] = M_PI;

              }

              else if(m_internal_or_not)
              {
                  std::ifstream internalsf(m_internalfilepath);
                  std::string line;
                  std::getline(internalsf, line);
                  while(line[line.find_first_not_of(' ')]=='#')
                    std::getline(internalsf, line);
                  std::istringstream iss(line);
                  std::vector<std::string> Bond_lengths_str(6);
                  for(unsigned bai=0;bai<Bond_lengths_str.size();bai++)
                      iss >> Bond_lengths_str[bai];
                  std::getline(internalsf, line);
                  while(line[line.find_first_not_of(' ')]=='#')
                    std::getline(internalsf, line);
                  std::istringstream iss2(line);
                  std::vector<std::string> Bond_angles_str(7);
                  for(unsigned bai=0;bai<Bond_angles_str.size();bai++)
                      iss2 >> Bond_angles_str[bai];
                  std::getline(internalsf, line);
                  while(line[line.find_first_not_of(' ')]=='#')
                    std::getline(internalsf, line);
                  std::istringstream iss3(line);
                  std::vector<std::string> Torsion_angles_str(2);
                  for(unsigned tai=0;tai<Torsion_angles_str.size();tai++)
                      iss3 >> Torsion_angles_str[tai];
                  for(unsigned internaln=0;internaln<6;internaln++)
                  {
                      int n1 = Bond_lengths_str[internaln].length();
                      char charPx[n1+1];
                      std::strcpy(charPx, Bond_lengths_str[internaln].c_str());
                      mpfr_set_str(m_bond_length[internaln].fr(),charPx,10,MPFR_RNDN);
                  }
                  for(unsigned internaln=0;internaln<7;internaln++)
                  {
                      int n1 = Bond_angles_str[internaln].length();
                      char charPx[n1+1];
                      std::strcpy(charPx, Bond_angles_str[internaln].c_str());
                      mpfr_set_str(m_bond_angles[internaln].fr(),charPx,10,MPFR_RNDN);
                  }
                  for(unsigned internaln=0;internaln<2;internaln++)
                  {
                      int n1 = Torsion_angles_str[internaln].length();
                      char charPx[n1+1];
                      std::strcpy(charPx, Torsion_angles_str[internaln].c_str());
                      mpfr_set_str(m_torsion_angles[internaln].fr(),charPx,10,MPFR_RNDN);
                  }

              }
              m_P0=P0;
            return true;
          }

          //const T_Tripeptide_constraints<NT>& get_constraints_const()const;
          SBL::CSB::T_Tripeptide_constraints<NT> get_constraints();

        };




        SBL::CSB::T_Tripeptide_constraints<Tripeptide_constraints_loader_from_pdb::NT> Tripeptide_constraints_loader_from_pdb::get_constraints(){
             SBL::CSB::T_Tripeptide_constraints<NT> constraints;
             if(m_anchor_or_not)
             {
                 Point N1,CA1,CA3,C3;
                 std::vector<NT> coords(3);
                 std::ifstream internalsf(m_anchorfilepath);
                 std::string line;
                 std::getline(internalsf, line);
                 while(line[line.find_first_not_of(' ')]=='#')
                   std::getline(internalsf, line);
                 std::istringstream iss(line);
                 std::vector<std::string> N1_str(3);
                 for(unsigned i=0;i<N1_str.size();i++)
                     iss >> N1_str[i];
                 for(unsigned i=0;i<3;i++)
                 {
                     int n1 = N1_str[i].length();
                     char charPx[n1+1];
                     std::strcpy(charPx, N1_str[i].c_str());
                     mpfr_set_str(coords[i].fr(),charPx,10,MPFR_RNDN);
                 }
                 N1=Point(coords[0],coords[1],coords[2]);
                 std::getline(internalsf, line);
                 while(line[line.find_first_not_of(' ')]=='#')
                   std::getline(internalsf, line);
                 std::istringstream iss2(line);
                 std::vector<std::string> CA1_str(3);
                 for(unsigned i=0;i<CA1_str.size();i++)
                     iss2 >> CA1_str[i];
                 for(unsigned i=0;i<3;i++)
                 {
                     int n1 = CA1_str[i].length();
                     char charPx[n1+1];
                     std::strcpy(charPx, CA1_str[i].c_str());
                     mpfr_set_str(coords[i].fr(),charPx,10,MPFR_RNDN);
                 }
                 CA1=Point(coords[0],coords[1],coords[2]);
                 std::getline(internalsf, line);
                 while(line[line.find_first_not_of(' ')]=='#')
                   std::getline(internalsf, line);
                 std::istringstream iss3(line);
                 std::vector<std::string> CA3_str(3);
                 for(unsigned i=0;i<CA3_str.size();i++)
                     iss3 >> CA3_str[i];
                 for(unsigned i=0;i<3;i++)
                 {
                     int n1 = CA3_str[i].length();
                     char charPx[n1+1];
                     std::strcpy(charPx, CA3_str[i].c_str());
                     mpfr_set_str(coords[i].fr(),charPx,10,MPFR_RNDN);
                 }
                 CA3=Point(coords[0],coords[1],coords[2]);
                 std::getline(internalsf, line);
                 while(line[line.find_first_not_of(' ')]=='#')
                   std::getline(internalsf, line);
                 std::istringstream iss4(line);
                 std::vector<std::string> C3_str(3);
                 for(unsigned i=0;i<C3_str.size();i++)
                     iss4 >> C3_str[i];
                 for(unsigned i=0;i<3;i++)
                 {
                     int n1 = C3_str[i].length();
                     char charPx[n1+1];
                     std::strcpy(charPx, C3_str[i].c_str());
                     mpfr_set_str(coords[i].fr(),charPx,10,MPFR_RNDN);
                 }
                 C3=Point(coords[0],coords[1],coords[2]);
                 constraints.get_anchors().set_N1(N1);
                 constraints.get_anchors().set_CA1(CA1);
                 constraints.get_anchors().set_CA3(CA3);
                 constraints.get_anchors().set_C3(C3);
             }
             else
             {
              constraints.get_anchors().set_N1(m_P0[0]);
              constraints.get_anchors().set_CA1(m_P0[1]);
              constraints.get_anchors().set_CA3(m_P0[7]);
              constraints.get_anchors().set_C3(m_P0[8]);
             }
              for(unsigned i=0;i<6;i++)
                  constraints.get_bond_length()[i]=m_bond_length[i];
                for(unsigned i=0;i<7;i++)
                  constraints.get_bond_angle()[i]=m_bond_angles[i];
                for(unsigned i=0;i<2;i++)
                  constraints.get_torsion_angle()[i]=m_torsion_angles[i];
              return constraints;
        }
  }
}

#endif
