#include <iostream>

//The particle is the default atom of ESBTL. The coordinates of the
//atom are represented using double, as defined in the EPICK kernel of
//CGAL.
#include <SBL/Models/Default_atom_traits.hpp>

//Instantiation of the alpha-complex for that type of particle. Note
//that we need to instantiate the functor for constructing the
//alpha-complex.
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#include <SBL/IO/Alpha_complex_of_molecular_model_VMD_draw.hpp>
#include <SBL/IO/VMD_drawer.hpp>

typedef SBL::CSB::T_Alpha_complex_of_molecular_model
<SBL::Models::Default_atom_with_epick_traits>                                    Alpha_complex;
typedef Alpha_complex::Triangulation_of_molecular_model             Triangulation;

//Representation of a molecular system in ESBTL
typedef SBL::Models::Default_atom_with_epick_traits::Molecular_system            Molecular_system;

//Serialization of vertices of the alpha-complex
#include <boost/archive/xml_oarchive.hpp>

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
  Alpha_complex* A = new Alpha_complex(0);
  A->set_added_radius(1.4);
  for(Molecular_system::Model::Atoms_iterator it = systems[0].get_model(1).atoms_begin(); it != systems[0].get_model(1).atoms_end(); it++)
    A->insert(*it);

  //Serialize in an output XML file the atoms represented in the
  //alpha-complex.
  std::ofstream out("model.xml");
  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);
  for(Alpha_complex::Finite_vertices_iterator it = A->finite_vertices_begin(); 
      it != A->finite_vertices_end(); it++)
    *xml << boost::serialization::make_nvp("particle", *it);
        
  delete xml;
  out.close();

  std::ofstream out_vmd("model.vmd");
  SBL::IO::VMD_drawer drawer(out_vmd);
  drawer << A;
  drawer << *A->finite_facets_begin();
  drawer << *A->finite_edges_begin();
  drawer << std::make_pair(A, *A->finite_edges_begin());
  drawer << std::make_pair(A, *A->finite_facets_begin());
  drawer << *A->finite_vertices_begin();

  delete A;

  return 0;
}

