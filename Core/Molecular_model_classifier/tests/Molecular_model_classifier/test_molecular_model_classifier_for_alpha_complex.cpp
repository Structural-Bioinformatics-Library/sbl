#include <iostream>

//The particle is the default atom of ESBTL. The coordinates of the
//atom are represented using double, as defined in the EPICK kernel of
//CGAL.
#include "ABS-models/Default_atom_traits.hpp"

//Instantiation of the alpha-complex for that type of particle. Note
//that we need to instantiate the functor for constructing the
//alpha-complex.
#include "ABS-core/CSB/Alpha_complex_of_molecular_model.hpp"
#include "ABS-core/CSB/Molecular_model_classifier_for_alpha_complex.hpp"

typedef CSB::T_Alpha_complex_of_molecular_model<Default_atom_with_epick_traits> Alpha_complex;

//Serialization of the alpha-complex
#include <boost/archive/xml_oarchive.hpp>

typedef CSB::T_Molecular_model_classifier_for_alpha_complex<Alpha_complex>      Model_classifier;
typedef Alpha_complex::Triangulation_of_molecular_model                         Triangulation;

//Representation of a molecular system in ESBTL
typedef Default_atom_with_epick_traits::Molecular_system            Molecular_system;

int main(int argc, char *argv[]){

  //Input is a PDB file.
  if(argc < 2)
      return -1;
  
  //Instantiation of the parser of PDB file. Here, two molecular
  //systems will be constructed: the first one will contains all the
  //atoms of the molecule, the second one all the hetero-atoms (e.g.
  //the water molecules).
  ESBTL::PDB_line_selector                         sel;
  std::vector<Molecular_system>                    systems;
  ESBTL::All_atom_system_builder<Molecular_system> builder(systems,sel.max_nb_systems());
  ESBTL::read_a_pdb_file(argv[1], sel, builder, 
			 ESBTL::Accept_all_occupancy_policy< ESBTL::PDB::Line_format<> >()); 

  //Construct the alpha-complex from the atoms in the first molecular
  //system, with an expanded radius of 1.4 A, corresponding to the
  //Solvent Accessible Surface model.
  Triangulation T(systems[0].get_model(1).atoms_begin(), 
		  systems[0].get_model(1).atoms_end(), 1.4);
  Alpha_complex A(T);
  Model_classifier classifier(A);
  
  std::vector<Model_classifier::Particle> particles;
  classifier.get_particles(std::back_inserter(particles));

  //Serialize in an output XML file the atoms represented in the
  //alpha-complex.
  std::ofstream out("model.xml");
  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);
  *xml << boost::serialization::make_nvp("model", A);    
  delete xml;
  out.close();

  return 0;
}

