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

#ifndef _SBL_PCREP_CONTACTS_FINDER_HPP_
#define _SBL_PCREP_CONTACTS_FINDER_HPP_

#include <boost/regex.hpp>
#include <boost/format.hpp>
#include <sstream>

// https://doc.cgal.org/latest/Spatial_searching/index.html
//#include <CGAL/Epick_d.h>
//#include <CGAL/point_generators_d.h>
#include <CGAL/Kd_tree.h>
//#include <CGAL/Fuzzy_sphere.h>
//#include <CGAL/Fuzzy_iso_box.h>
#include <CGAL/Search_traits_d.h>
#include <CGAL/Search_traits.h>
#include <CGAL/Fuzzy_sphere.h>
#include <iterator>


#include <SBL/CSB/Polypeptide_chain_contacts_map.hpp>

namespace SBL
{
  namespace CSB
  {
    class DSSP_line;
    template <class AtomType>  class T_Point_xyz_with_atom;     // used for CGAL's spatial seach
    template <class AtomType>  struct Construct_coord_iterator; // used for CGAL's spatial seach
    template <class PCRep> class T_Polypeptide_chain_contacts_finder;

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



/**
\sbl_add_package_main_class{Protein_representation,T_Polypeptide_chain_contacts_finder,
Class    to find pairwise atomic contacts withing a polypeptide chain.,

    \details 
    This class returns pairs of residues in contact\, via their sequence numbers.
    This is obtained via a range search on the atoms
    of a polypeptide chain\, so as to report all neighbors of selected
    query points.  It uses the Kd_tree from CGAL The point data
    structure used by the Kd_tree is a local/custom one recording the
    coordinates+the Atom itself\, the latter to be able to trace back
    atom from geometric neighbors. The class is parameterized by a
    Polypeptide_chain_representation.  Recall that iterators on PCRep
    return Atoms; From one atom\, we get the coordindates via get_x()
    etc operations. Note that these coordinates may not be those from
    the PDB file if the PCRep underwent sampling/coordinate changes.
    Output: pairs of residues in contact\, identified by their sequence numbers

    \tparam PCrep the polypeptide chain type handled
}
*/
template <class PCRep>
class T_Polypeptide_chain_contacts_finder{
  public:

  // Recover selected types defined in the Protein_representation
  typedef PCRep Polypeptide_chain_representation;
  //typedef typename Polypeptide_chain_representation::Kernel_with_atom K;
  //typedef typename Polypeptide_chain_representation::Particle_rep Particle_rep; // private type
  typedef typename Polypeptide_chain_representation::Point_3 Point_3;
  typedef typename Polypeptide_chain_representation::Atom Atom;
  typedef typename Polypeptide_chain_representation::Point_3 Residue;

  typedef T_Point_xyz_with_atom<Atom> Point_xyz_with_atom;

  typedef std::pair<int, int> Pairwise_contact;//pair of resid in contact


  // Data members
private:
  double m_ncov_dist_threshold;
  Pairwise_contacts_for_polypeptide_chain m_contacts;

  private:

  // Here: we define the types needed to perform the range search
  // Adaped form CGAL 3.4 Example for a Range Query
  typedef CGAL::Dimension_tag<3> D;
  typedef CGAL::Search_traits<double, Point_xyz_with_atom, const double*, Construct_coord_iterator<Atom>, D> Search_traits;
  typedef CGAL::Kd_tree<Search_traits> Kd_tree;
  typedef CGAL::Fuzzy_sphere<Search_traits> Fuzzy_sphere;

  // Type to parse DSSP file
  // Todo: check whether residue sequence numbers can be negative in DSSP...can be so in PDB files
  typedef std::pair<unsigned,unsigned> Res_pair;
  typedef std::set<Res_pair> H_bond_set;

public:
  // Desctructor
  // Constructor
  T_Polypeptide_chain_contacts_finder(const Polypeptide_chain_representation& P, double cm_dist_threshold) :
    m_ncov_dist_threshold(cm_dist_threshold)
{
  // enum PC_contact_type {CT_COV, CT_NCOV, CT_HBOND, CT_SB, CT_SS};//indexed from 0 to N-1
  std::cout << "->Polypeptide_chain_contacts_finder...\n";
  collect_covalent_contacts(P);
  collect_non_covalent_contacts(P);
}


  const Pairwise_contacts_for_polypeptide_chain& get_contacts() const {return m_contacts;}

  // Functions finding the contacts, eash stored as an integer
  void collect_covalent_contacts(const Polypeptide_chain_representation& P);
  void collect_non_covalent_contacts(const Polypeptide_chain_representation& P);
  void collect_hbond_contacts_from_DSSP_file(std::string &DSSP_fname, char chain);
  void collect_SSE_contacts_from_PDB_file(std::string pdb_fname, char chain);

  //Functions returning the deconded contacs -- one contact ie one std::pair
  void get_decoded_non_cov_contacts();
};//end T_Polypeptide_chain_contacts_finder


template <class PCRep>
void T_Polypeptide_chain_contacts_finder<PCRep>::
collect_non_covalent_contacts(const Polypeptide_chain_representation& P)
{
  std::list<Point_xyz_with_atom> Heavy_atoms;
  for(typename Polypeptide_chain_representation::Heavy_const_iterator it = P.heavy_begin(); it != P.heavy_end(); it++){
    Point_xyz_with_atom p(P.get_x(*it),  P.get_y(*it), P.get_z(*it), &(*it));
    Heavy_atoms.push_back(p);
  }

  // The tree used for searching neighbors
  Kd_tree tree(Heavy_atoms.begin(), Heavy_atoms.end());
  
  typename std::list<Point_xyz_with_atom>::iterator hib = Heavy_atoms.begin(),  hie = Heavy_atoms.end();
  for( ; hib != hie; hib++){
    Fuzzy_sphere fs(*hib, m_ncov_dist_threshold, 2.0);
    std::list<Point_xyz_with_atom> neighbors;
    tree.search(std::back_inserter(neighbors), fs);
    int resseqnum_i = hib->get_atom()->residue_sequence_number();
    //std::cout << "Num atom neighbors found for residue " << resseqnum_i << " : " << neighbors.size() << "\n";
    for(typename std::list<Point_xyz_with_atom>::iterator jt = neighbors.begin(); jt != neighbors.end(); jt++){
      //std::cout << "Num atom neighbors found for residue INSIDE\n";
      int resseqnum_j = jt->get_atom()->residue_sequence_number();
      if (resseqnum_i != resseqnum_j){
        m_contacts.add_contact(CT_NCOV, resseqnum_i, resseqnum_j);
      }
    }
  }
  std::cout << boost::format("...non_covalent_contacts contacts with distance threshold %.2f is %d\n") % \
    m_ncov_dist_threshold %    m_contacts.get_num_contacts(CT_NCOV)  ;
}

// Since we care for contacts between residues: just collect bonds and the associated residues
template <class PCRep>
void  T_Polypeptide_chain_contacts_finder<PCRep>::
collect_covalent_contacts(const Polypeptide_chain_representation& P){
  for(typename Polypeptide_chain_representation::Bond_const_iterator it = P.bonds_begin(); it != P.bonds_end(); it++){
    int rn1 = (*it).get_first_atom().residue_sequence_number();
    int rn2 = (*it).get_second_atom().residue_sequence_number();
    m_contacts.add_contact(CT_COV, rn1, rn2);
  }
  std::cout << "...covalent_contacts num contacts " <<  m_contacts.get_num_contacts(CT_COV)  << std::endl;
}
/*
  #https://www.wwpdb.org/documentation/file-format-content/format33/sect5.html
    # HELIX    1   1 LYS P   24  GLU P   38  1                                  15
    # 22 - 25        Integer        initSeqNum    Sequence number of the initial residue.
    # 32             Character      endChainID    Chain identifier for the chain containing
    # 34 - 37        Integer        endSeqNum     Sequence number of the terminal residue.
    # 39 - 40        Integer        helixClass    Helix class (see below).

        Helix_class = ["Right-handed alpha", "Right-handed omega", "Right-handed pi", "Right-handed gamma", "Right-handed 3 - 10", "Left-handed alpha", "Left-handed omega", "Left-handed gamma", "2-7 ribbon/helix", "Polyproline"]

*/
template <class PCRep>
void  T_Polypeptide_chain_contacts_finder<PCRep>::
collect_SSE_contacts_from_PDB_file(std::string pdb_fname, char chain)
{
  const boost::regex re_pdb(".pdb");
  const boost::regex re_helix("^HELIX");
  
  // todo: handle insertion codes
  // todo: pass pdb_fpath
  if (! boost::regex_search(pdb_fname, re_pdb))
    pdb_fname += ".pdb";
  std::ifstream input_file(pdb_fname);
  
  std::stringstream buffer;
  buffer << input_file.rdbuf();
  std::string file_contents = buffer.str();
  std::istringstream iss(file_contents);
  
  unsigned b, e, c;
  for (std::string line; std::getline(iss, line); ) {
    if (! boost::regex_search(line, re_helix))
      continue;

    // std::string str2 = str.substr (3,5);
    std::string chain = line.substr(31, 1);
    // unsigned b = int(line.substr(21, 4).c_str());
    std::istringstream( line.substr(21, 4) ) >> b;
    //unsigned e = int(line.substr(33, 4).c_str());
    std::istringstream( line.substr(33, 4) ) >> e;
    //unsigned c = int(line.substr(38, 2).c_str());
    std::istringstream( line.substr(38, 2) ) >> c;
    
    // hclass = Helix_class[ c ]
    // std::cout << b << " " << e << "\n" << std::flush;
    
    // alpha-helix: H-bonds between i and i+3
    for(auto i = b; i<= e-3; i++){
      m_contacts.add_contact(CT_HBOND, i, i+2);
      m_contacts.add_contact(CT_HBOND, i, i+3);
    }
  }
  std::cout << "...hbond_contacts from sse " <<  chain << " is " << m_contacts.get_num_contacts(CT_HBOND)  << std::endl;
}




// opens DSSP_filename, which is assumed to be a valid DSSP file containing informations about the polypeptide
// chain P. Parses the file and add each H-bond identified into the contact map.
template <class PCRep>
void  T_Polypeptide_chain_contacts_finder<PCRep>::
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
  std::cout << "...hbond_contacts for chain " <<  chain << " is " << m_contacts.get_num_contacts(CT_HBOND)  << std::endl;
}



  }//end namespace GT
}//end namespace CSB

#endif
