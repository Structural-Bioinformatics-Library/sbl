// Copyright (c) 2008-2018 Inria Sophia Antipolis - Méditerranée (France).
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
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Edoardo Sarti  <edoardo.sarti@inria.fr>
//
//

#ifndef _SBL_SPECTRUS_UTILITIES_HPP_
#define _SBL_SPECTRUS_UTILITIES_HPP_

// https://doc.cgal.org/latest/Spatial_searching/index.html#title8
//#include <CGAL/Epick_d.h>
//#include <CGAL/point_generators_d.h>
#include <CGAL/Kd_tree.h>
//#include <CGAL/Fuzzy_sphere.h>
//#include <CGAL/Fuzzy_iso_box.h>
#include <CGAL/Search_traits_d.h>
#include <CGAL/Search_traits.h>
#include <CGAL/Fuzzy_sphere.h>
#include <iterator>

#include "Polypeptide_chain_contact_map.hpp"  // xfc move file

namespace SBL
{
  namespace CSB
  {
    class DSSP_line;
    template <class AtomType>  class T_Point_xyz_with_atom;
    template <class AtomType>  struct Construct_coord_iterator; // used for CGAL's spatial seach
    template <class PCRep> class T_Atoms_contacts_finder;
    template <class PCRep> class T_Spectrus_PCR_resid_filter;

// Class able to parse a line of the table at the end of a DSSP file
//i===============================================================================
class DSSP_line{
  private:
    bool m_is_discontinuity;
    unsigned m_res_number;
    unsigned m_res_id;
    char m_chain;
    char m_amino_acid;
    char m_ss_summary;
    char m_3_helix;
    char m_4_helix;
    char m_5_helix;
    unsigned m_bp_1;
    unsigned m_bp_2;

  public:
    DSSP_line(std::string& line){
      if (line[13] == '!' or line[14] == '*'){
        m_is_discontinuity = true;
      }
      else {
        m_is_discontinuity = false;
        m_res_number = std::stoi(line.substr(0,5));
        m_res_id = std::stoi(line.substr(5,5));
        m_chain = line[11];
        m_amino_acid = line[13];
        m_ss_summary = line[16];
        m_3_helix = line[18];
        m_4_helix = line[19];
        m_5_helix = line[20];
        m_bp_1 = std::stoi(line.substr(25,4));
        m_bp_2 = std::stoi(line.substr(29,4));
      }
    }
    bool is_discontinuity() {return m_is_discontinuity;}
    unsigned get_res_number() {return m_res_number;}
    unsigned get_res_id() {return m_res_id;}
    char get_chain() {return m_chain;}
    char get_amino_acid() {return m_amino_acid;}
    char get_ss_summary() {return m_ss_summary;}
    char get_3_helix() {return m_3_helix;}
    char get_4_helix() {return m_4_helix;}
    char get_5_helix() {return m_5_helix;}
    unsigned get_bp1() {return m_bp_1;}
    unsigned get_bp2() {return m_bp_2;}

};


// Define a custom Point type for the Kd_tree used to find neighboring residues
//i===============================================================================
template <class AtomType>
class T_Point_xyz_with_atom{
public:
  typedef AtomType Atom_type;

public:
    double vec[3];
    const Atom_type* m_atom;// Atom from the PCRep

public:
  T_Point_xyz_with_atom() { vec[0]= vec[1] = vec[2] = 0; m_atom=NULL;}

  T_Point_xyz_with_atom(double x, double y, double z, const Atom_type* p) :
    vec{x, y, z},
    m_atom(p)
  {}
    //{ vec[0]=x; vec[1]=y; vec[2]=z;  m_atom = &p;}


  double x() const { return vec[ 0 ]; }
  double y() const { return vec[ 1 ]; }
  double z() const { return vec[ 2 ]; }
  double& x() { return vec[ 0 ]; }
  double& y() { return vec[ 1 ]; }
  double& z() { return vec[ 2 ]; }
  bool operator==(const T_Point_xyz_with_atom<Atom_type>& p) const{
    return (x() == p.x()) && (y() == p.y()) && (z() == p.z())  ;
  }
  bool  operator!=(const T_Point_xyz_with_atom<Atom_type>& p) const { return ! (*this == p); }

  const Atom_type* get_atom() const {return m_atom;}
  std::string get_resname() const {return m_atom->residue_name();}
  }; //end of class

// Used in the search traits, see below
//i===============================================================================
  template <class AtomType>
  struct Construct_coord_iterator {
    typedef  const double* result_type;
    const double* operator()(const T_Point_xyz_with_atom<AtomType>& p) const
    { return static_cast<const double*>(p.vec); }
    const double* operator()(const T_Point_xyz_with_atom<AtomType>& p, int)  const
    { return static_cast<const double*>(p.vec+3); }
  };


// This class performs a range search on the atoms of a polypeptide
// chain, so as to report all neighbors of selected query points.  It
// uses the Kd_tree from CGAL The point data structure used by the
// Kd_tree is a local/custom one recording the coordinates+the Atom
// itself, the latter to be able to trace back atom from geometric
// neighbors.

// The class is parameterized by a Polypeptide_chain_representation.
// Recall that iterators on PCRep return Atoms;
// From one  atom, we get the coordindates via get_x() etc operations. Note that these coordinates
// may not be those from the PDB file if the PCRep underwent sampling/coordinate changes.
// Output: pairs of residues in contact, identified by their sequence numbers
//i===============================================================================
// const int D = 3;

template <class PCRep>
class T_Atoms_contacts_finder{
  public:

  // Recover selected types defined in the Protein_representation
  typedef PCRep Polypeptide_chain_representation;
  //typedef typename Polypeptide_chain_representation::Kernel_with_atom K;
  //typedef typename Polypeptide_chain_representation::Particle_rep Particle_rep; // private type
  typedef typename Polypeptide_chain_representation::Point_3 Point_3;
  typedef typename Polypeptide_chain_representation::Atom Atom;
  typedef typename Polypeptide_chain_representation::Point_3 Residue;

  typedef T_Point_xyz_with_atom<Atom> Point_xyz_with_atom;

  typedef std::pair<unsigned, unsigned> Pairwise_contact;//pair of resid in contact


  // Data members
private:
  double m_ncov_dist_threshold;
  Pairwise_contacts_for_polypeptide_chain m_contacts;

  private:

  // Here: we define the types needed to perform the range search
  // Adaped form CGAL 3.4 Example for a Range Query
  typedef CGAL::Dimension_tag<3> D;
  typedef CGAL::Search_traits<double, Point_xyz_with_atom, const double*, Construct_coord_iterator<Atom>, D> Search_traits;
  typedef CGAL::Kd_tree<Search_traits> Tree;
  typedef CGAL::Fuzzy_sphere<Search_traits> Fuzzy_sphere;

  // Type to parse DSSP file
  typedef std::pair<unsigned,unsigned> Res_pair;
  typedef std::set<Res_pair> H_bond_set;

public:
  // Desctructor
  // Constructor
  T_Atoms_contacts_finder(Polypeptide_chain_representation& P, double cm_dist_threshold) :
    m_ncov_dist_threshold(cm_dist_threshold)
{
  // enum PC_contact_type {CT_COV, CT_NCOV, CT_HBOND, CT_SB, CT_SS};//indexed from 0 to N-1
  std::cout << "->Atoms_contacts_finder...\n";
  collect_covalent_contacts(P);
  collect_non_covalent_contacts(P);
}


  const Pairwise_contacts_for_polypeptide_chain& get_contacts() const {return m_contacts;}

  // Functions finding the contacts, eash stored as an integer
  void collect_covalent_contacts(Polypeptide_chain_representation& P);
  void collect_non_covalent_contacts(Polypeptide_chain_representation& P);
  void collect_hbond_contacts_from_DSSP_file(std::string &DSSP_fname, char chain);

  //Functions returning the deconded contacs -- one contact ie one std::pair
  void get_decoded_non_cov_contacts();
};//end T_Atoms_contacts_finder


template <class PCRep>
void T_Atoms_contacts_finder<PCRep>::
collect_non_covalent_contacts(Polypeptide_chain_representation& P)
{
  std::list<Point_xyz_with_atom> Heavy_atoms;
  for(typename Polypeptide_chain_representation::Heavy_iterator it = P.heavy_begin(); it != P.heavy_end(); it++){
    Point_xyz_with_atom p(P.get_x(*it),  P.get_y(*it), P.get_z(*it), &(*it));
    Heavy_atoms.push_back(p);
  }

  // The tree used for searching neighbors
  Tree tree(Heavy_atoms.begin(), Heavy_atoms.end());

  typename std::list<Point_xyz_with_atom>::iterator hib = Heavy_atoms.begin(),  hie = Heavy_atoms.end();
  // unsigned nn = std::distance(hib, hie);
  for( ; hib != hie; hib++){
    Fuzzy_sphere fs(*hib, m_ncov_dist_threshold, 2.0);
    std::list<Point_xyz_with_atom> neighbors;
    tree.search(std::back_inserter(neighbors), fs);
    int irn = hib->get_atom()->residue_sequence_number();
    //std::cout << "Num atom neighbors found for residue " << irn << " : " << neighbors.size() << "\n";
    for(typename std::list<Point_xyz_with_atom>::iterator jt = neighbors.begin(); jt != neighbors.end(); jt++){
      //std::cout << "Num atom neighbors found for residue INSIDE\n";
      int jrn = jt->get_atom()->residue_sequence_number();
      if (irn != jrn){
        m_contacts.add_contact(CT_NCOV, irn, jrn);
      }
    }
  }
  std::cout << boost::format("...non_covalent_contacts %d contacts with dist threshold %.2f\n") % \
    m_contacts.get_num_contacts(CT_NCOV)  % m_ncov_dist_threshold << std::endl;
}

template <class PCRep>
void  T_Atoms_contacts_finder<PCRep>::
collect_covalent_contacts(Polypeptide_chain_representation& P){
  for(typename Polypeptide_chain_representation::Bond_iterator it = P.bonds_begin(); it != P.bonds_end(); it++){
    int rn1 = (*it).get_first_atom().residue_sequence_number();
    int rn2 = (*it).get_second_atom().residue_sequence_number();
    m_contacts.add_contact(CT_COV, rn1, rn2);
  }
  std::cout << "...covalent_contacts num contacts " <<  m_contacts.get_num_contacts(CT_COV)  << std::endl;
}

// opens DSSP_filename, which is assumed to be a valid DSSP file containing informations about the polypeptide
// chain P. Parses the file and add each H-bond identified into the contact map.
template <class PCRep>
void  T_Atoms_contacts_finder<PCRep>::
collect_hbond_contacts_from_DSSP_file(std::string &DSSP_fname, char chain){
  std::ifstream ifs(DSSP_fname);

  H_bond_set h_bond_set;
  std::map<unsigned,unsigned> res_number_to_res_id;

  // skip header until the first line of the residue table
  for (std::string line; std::getline(ifs,line) and line.find("#  RESIDUE AA STRUCTURE BP1 BP2") == std::string::npos;);

  for (std::string line ; std::getline(ifs,line);){

    // ignore comments
    if (line[0] == '#') continue;

    DSSP_line parsed_line(line);

    // ignore discontinuities
    if (parsed_line.is_discontinuity()) continue;

    // ignore other chains
    if (parsed_line.get_chain() != chain) continue;

    unsigned res_number = parsed_line.get_res_number();
    // the index used by dssp (res_number in DSSP_line) is different from the index used in
    // the pdb file (res_id in DSSP_line).
    // therefore, we keep a map from the index used by dssp to the pdb index
    res_number_to_res_id[res_number] = parsed_line.get_res_id();

    // We only want to insert each pair of residue once in the contact map. We therefore use
    // sorted pairs that we put in a map such that the pair (i,j) goes to the same adress as the pair (j,i)

    // bp1 and bp2 are the betasheets h_bonds, their values is set to 0 if there is no such h-bonds there
    if (parsed_line.get_bp1() != 0){
      Res_pair res_pair = CGAL::make_sorted_pair(parsed_line.get_bp1(),res_number);
      h_bond_set.insert(res_pair);
    }
    if (parsed_line.get_bp2() != 0){
      Res_pair res_pair = CGAL::make_sorted_pair(parsed_line.get_bp2(), res_number);
      h_bond_set.insert(res_pair);
    }
    // The 3/4/5-helix, '>' identifies a residue involved in a bond with a residue of higher index
    // '>' identifies a residue involved in a bond with a residue of lower index
    // 'X' identifies a residue invoved in two bonds : one with a residue of lower index and one with a residue of higher index
    if (parsed_line.get_3_helix() == '>'){
      h_bond_set.insert(CGAL::make_sorted_pair(res_number,res_number + 3));
    }
    if (parsed_line.get_3_helix() == '<')
      h_bond_set.insert(CGAL::make_sorted_pair(res_number,res_number - 3));

    if (parsed_line.get_3_helix() == 'X'){
      h_bond_set.insert(CGAL::make_sorted_pair(res_number,res_number + 3));
      h_bond_set.insert(CGAL::make_sorted_pair(res_number,res_number - 3));
    }

    if (parsed_line.get_4_helix() == '>')
      h_bond_set.insert(CGAL::make_sorted_pair(res_number,res_number + 4));
    if (parsed_line.get_4_helix() == '<')
      h_bond_set.insert(CGAL::make_sorted_pair(res_number,res_number - 4));
    if (parsed_line.get_4_helix() == 'X'){
      h_bond_set.insert(CGAL::make_sorted_pair(res_number,res_number + 4));
      h_bond_set.insert(CGAL::make_sorted_pair(res_number,res_number - 4));
    }

    if (parsed_line.get_5_helix() == '>')
      h_bond_set.insert(CGAL::make_sorted_pair(res_number,res_number + 5));
    if (parsed_line.get_5_helix() == '<')
      h_bond_set.insert(CGAL::make_sorted_pair(res_number,res_number - 5));
    if (parsed_line.get_5_helix() == 'X'){
      h_bond_set.insert(CGAL::make_sorted_pair(res_number,res_number + 5));
      h_bond_set.insert(CGAL::make_sorted_pair(res_number,res_number - 5));
    }

    // For each pair in h_bond_set, we translate the dssp index to the residue id
    // then we fill the CT_HBOND contact map
    for ( Res_pair res_pair : h_bond_set){
      try {
        unsigned res_id_1 = res_number_to_res_id.at(res_pair.first);
        unsigned res_id_2 = res_number_to_res_id.at(res_pair.second);
        m_contacts.add_contact(CT_HBOND, res_id_1,res_id_2);
      }
      catch (std::out_of_range const& e){}// ignore hbonds between 2 different chains
    }//for
  }// line
  std::cout << "End collect_hbond_contacts num contacts " <<  m_contacts.get_num_contacts(CT_HBOND)  << std::endl;
}

// Classe used as filter in T_Multiple_sequence_alignment_DS_filtered
//   template <class SeqName, class UnitRep, class Score, class SeqUnitIsPresentFilter = Dummy_unit_presence_filter>     class T_Multiple_sequence_alignment_DS
//i===============================================================================
template <class PCRep> 
class T_Spectrus_PCR_resid_struct_filter{
  protected:
  typedef PCRep    Polypeptide_chain_representation;
  typedef typename Polypeptide_chain_representation::Atom Atom;
  typedef T_Point_xyz_with_atom<Atom> Point_xyz_with_atom;


  // record the reside INDICES in chain_i
  typedef std::map<unsigned,Point_xyz_with_atom> Resid_to_atom;
  typedef std::map<unsigned,unsigned>            Resid_to_chain_index;
  
  std::vector< Resid_to_atom* >        m_maps_resid2atom;        // one set per chain
  std::vector< Resid_to_chain_index* > m_maps_resid2chainindex; // one set per chain
  std::vector<unsigned> m_min_resid, m_max_resid;
  std::string m_unique_chain_seq;
  
public:

  unsigned get_chain_index_of_resid(unsigned chain_i, unsigned resid){
    auto it  = m_maps_resid2chainindex[chain_i]->find(resid);
    assert(it !=  m_maps_resid2chainindex[chain_i]->end() );
    return it->second;
  }
  
  T_Spectrus_PCR_resid_struct_filter(std::vector<PCRep*>& chains) {
    m_maps_resid2atom.resize(chains.size());
    m_maps_resid2chainindex.resize(chains.size());
    
    // One set for the ids of each chain
    for(unsigned i=0; i<chains.size(); i++){
      m_maps_resid2atom[i] = new Resid_to_atom;
      m_maps_resid2chainindex[i] = new Resid_to_chain_index;
    }
    m_min_resid.reserve( chains.size() );
    m_max_resid.reserve( chains.size() );
    
    for(unsigned i=0; i< chains.size(); i++){
      auto pcr = chains[i];
      
      // Calpha_const_iterator::value_type : atoms which are CA
      typename PCRep::Calpha_const_iterator ca_itb = pcr->calphas_begin(), ca_ite = pcr->calphas_end();
      unsigned min_resid = std::numeric_limits<unsigned>::max(), max_resid = 0, 
	chain_index = 0;
      for ( ; ca_itb != ca_ite; ca_itb++){
	unsigned resid = ca_itb->residue_sequence_number();
	min_resid = std::min(resid, min_resid);
	max_resid = std::max(resid, max_resid);

	std::string resname = ca_itb->residue_name();
	Point_xyz_with_atom p(pcr->get_x(*ca_itb), pcr->get_y(*ca_itb), pcr->get_z(*ca_itb), &(*ca_itb));//coords of CA
	m_maps_resid2atom[i]->insert( std::make_pair(resid, p) );
	m_maps_resid2chainindex[i]->insert( std::make_pair(resid, chain_index++) );
      }//end chain
      // record max resid for that chain
      m_min_resid[i] = min_resid;
      m_max_resid[i] = max_resid;
      std::cout << "Spectrus_PCR_resid_struct_filter: map size " << m_maps_resid2atom[i]->size() << " and  max resid " << max_resid << "\n";
    }// end chains

    // dump_resids_in_maps();

    // Single chain mode: build the sequence
    if (m_maps_resid2atom.size() > 1) return;
    
    // resids from 1 to N: if present then letter; else -
    // NB: we do not care about the precise letter ... use A !
    m_unique_chain_seq.resize(m_max_resid[0]);
    for(unsigned i = 1; i<=m_max_resid[0]; i++){
      // todo: collect
      auto it = m_maps_resid2atom[0]->find(i);
      char c;
      if (it != m_maps_resid2atom[0]->end())
	c = 'A'; // it->second->residue_name();
      else
	c = '-';
      m_unique_chain_seq[i-1]=c;
    }
  }
  
  ~T_Spectrus_PCR_resid_struct_filter(){
    for(unsigned i=0; i<m_maps_resid2atom.size(); i++){
      delete m_maps_resid2atom[i];
      delete m_maps_resid2chainindex[i];
    }
  }

  void dump_resids_in_maps() const{
    for(unsigned i=0; i<m_maps_resid2atom.size(); i++){
      Resid_to_atom *m = m_maps_resid2atom[i];
      std::cout << "Map of index " << i << "\n";
      for(auto c = m->begin(); c != m->end(); c++){
	std::cout << c->first << " ";
       std::cout << std::endl;
      }
    }
  }

  // NB: chain_i_index_j is a sequence index in the MSA: need to be offsetted by the min_resid of the chain
  bool operator()(unsigned chain_i, unsigned chain_i_index_j){
    unsigned resid = m_min_resid[chain_i] + chain_i_index_j;
    assert(chain_i <=  m_maps_resid2atom.size());
    bool present = m_maps_resid2atom[chain_i]->find(resid) != m_maps_resid2atom[chain_i]->end();
    return present;
  }

  std::string get_my_unique_chain_seq() const {return m_unique_chain_seq;}
};



  }//end namespace GT
}//end namespace CSB

#endif
