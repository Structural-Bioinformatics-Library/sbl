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

#include "TLC_constraints_loader.hpp"

namespace SBL
{
  namespace CSB
  {

using namespace SBL::CSB;

class WordDelimitedBydash : public std::string
{};

std::istream& operator>>(std::istream& is, WordDelimitedBydash& output){
   std::getline(is, output, '-');
   return is;
}



//! [typedefs]
typedef SBL::CSB::T_Conformation_traits<std::vector<CGAL::Gmpfr> >    Conformation_traits;
typedef Conformation_traits::Conformation            Conformation;
typedef CGAL::Algebraic_kernel_d_1<CGAL::Gmpq> K;
typedef SBL::CSB::T_Tripeptide_loop_closure<K> TLC_solver; // xfc get_loop_solutions;

typedef CGAL::Gmpfr NT;
typedef std::vector<std::array<CGAL::Gmpfr,27>> TLC_solutions_embeddings;

typedef CGAL::Point_3<CGAL::Cartesian<CGAL::Gmpfr>> Point;
typedef CGAL::Point_3<CGAL::Cartesian<double>> Point_d;
typedef CGAL::Vector_3<CGAL::Cartesian<CGAL::Gmpfr>> Vector;
typedef CGAL::Vector_3<CGAL::Cartesian<double>> Vector_d;
typedef SBL::GT::T_Point_cloud_rigid_registration_3<double> registration;

// MCU
// typedef SBL::CSB::Molecular_coordinates_utilities MCU;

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

// To infer the constraints


typedef T_TLC_constraints_loader<Polypeptide_chain_representation, Point, NT> TLC_constraints_loader;

// This class collects all options that need to be set in order to run  the TLC algorithm
//i===============================================================================
// What is needed to run TLC
class TLC_interface{
public:
  std::string m_pdb_fpath = "";
  std::string m_output_prefix = "";
  std::string m_odir = "";
  
  double m_precision_factor = 0.0; 
  void set_precision_factor(double pf) {m_precision_factor = pf;}
  double get_precision_factor() const {return m_precision_factor;}
  
  // xfc todo handle the other types of constraints defining TLC: IC from data / std values / from a user provided file
  TLC_constraints_type m_constraints_type = TLC_CONSTRAINTS_DATA;
  void set_constraints_type(TLC_constraints_type ct) { m_constraints_type = ct;}
  TLC_constraints_type get_constraints_type() const {return  m_constraints_type;}
  
  // fpath for the user provided IC
  std::string m_IC_fpath = "";
  std::string& get_IC_fpath(){return m_IC_fpath;}
  
  // using anchors: specifying new coordinates for the two legs of the tripeptide
  bool m_anchor_or_not; 
  std::string m_anchors_fpath="";
  std::string& get_anchors_fpath(){return m_anchors_fpath;}
  
  void set_pdb_fpath(std::string fpath) {m_pdb_fpath = fpath;}
  std::string get_pdb_fpath() const{ return m_pdb_fpath;}

  // chain processed from the PDB file loaded
  char m_chainid = ' ';
  void set_chainid(char c) { m_chainid = c;}
  char get_chainid() const{ return m_chainid;}

  // the 3 residues defining the TLC problem
  std::vector<std::string> m_resids;
  void set_resids(std::string resids){
      std::istringstream iss(resids);
      // m_resids = std::vector<std::string> resids((std::istream_iterator<WordDelimitedBydash>(iss)),std::istream_iterator<WordDelimitedBydash>());
      m_resids = std::vector<std::string>((std::istream_iterator<WordDelimitedBydash>(iss)),std::istream_iterator<WordDelimitedBydash>());
      if(m_resids.size()!=3){
	std::cerr << m_resids.size() <<" provide 3 residue ids seperated by - (option -r)" << std::endl;
	assert(0);
      }
  }
  std::vector<std::string>& get_resids() {return m_resids;}
  const std::vector<std::string>& get_resids() const {return m_resids;}
  
  // options to dump or not regions outside TLC
  bool m_show_side_chains = false;
  void set_show_side_chains(bool b)   {m_show_side_chains=b;}
  bool show_side_chains() const{return m_show_side_chains;}
  
  bool m_show_whole_protein = false;
  void set_show_whole_protein(bool b) {m_show_whole_protein=b;}
  bool show_whole_protein() const{ return m_show_whole_protein;}

  void set_output_prefix(std::string op) {m_output_prefix = op;}
  std::string get_output_prefix() const{ return m_output_prefix;}

  std::string m_output_directory="";
  void set_output_directory(std::string od) {m_output_directory = od;}
  std::string get_output_directory() const{ return m_output_directory;}
  
  Protein_representation* m_prot = NULL;
  Polypeptide_chain_representation* m_pcrep=NULL;
  
  void set_protein_and_pcrep(Protein_representation* prot) {
    m_prot = prot;

    for(Protein_representation::Polypeptide_chains_iterator it = m_prot->chains_begin(); it != m_prot->chains_end(); it++){
      Polypeptide_chain_representation* P =& it->second;
      // Covalent_structure S=P->get_covalent_structure();
      assert(m_chainid != ' ');
      if(P->get_chain_id()!=m_chainid) continue;
      m_pcrep = P;
    }
    assert(m_pcrep != NULL);
  }
  Protein_representation* get_protein() {return m_prot;}
  Polypeptide_chain_representation* get_pcrep() {return m_pcrep;}

  bool m_verbose = false;
  void set_verbose(bool b){m_verbose=b;}
};

}
}
