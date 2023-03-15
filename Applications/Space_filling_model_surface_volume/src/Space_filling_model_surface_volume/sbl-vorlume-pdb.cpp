//! \sbl_add_program_to_Applications{sbl-vorlume-pdb.exe, Computes the volume of a molecular complex from a PDB file, Space_filling_model_surface_volume}


#include <boost/archive/xml_oarchive.hpp>
#include <boost/serialization/set.hpp>

#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>
#include <SBL/Models/MMCIF_file_loader.h>

#include "Space_filling_model_surface_volume_traits.hpp"
#include "Space_filling_model_surface_volume_workflow.hpp"

//! [models-definition]
//! [annotators]
typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>                 Particle_traits;
typedef Particle_traits::Annotator_default                                          Particle_annotator;
//! [annotators]

typedef SBL::Models::T_MMCIF_file_loader<Particle_traits::Molecular_system>           Molecular_geometry_loader;

typedef std::vector<Particle_traits::Particle_type>                        Particles_container;

class Particles_builder
{
public:
  template <class OutputIterator>
  OutputIterator operator()(Molecular_geometry_loader& loader, OutputIterator out)const
  {
    return typename Particle_traits::Atom_with_flat_infos_builder()(loader.get_geometric_model(), out);
  }
};
//! [models-definition]


typedef T_Space_filling_model_surface_volume_traits<Particle_traits, Molecular_geometry_loader, 
						    Particle_annotator,  Particles_container,
						    Particles_builder>                            Traits;

//multiple archives used for skipping useless info on particles in the xml file
#ifdef WINDOWS_PLATFORM
typedef T_Space_filling_model_surface_volume_workflow<Traits>                                     Workflow;
#else
typedef T_Space_filling_model_surface_volume_workflow
<Traits, SBL::IO::T_Multiple_archives_serialization_xml_oarchive<Traits::Alpha_complex::Vertex> > Workflow;
#endif

struct Residue_stats
{
  int         resid;
  char        chain_id;
  std::string name;
  double      volume;
  double      area;
  friend bool operator<(const Residue_stats& r1, const Residue_stats& r2)
  {
    if(r1.chain_id == r2.chain_id)
      return r1.resid < r2.resid;
    else
      return r1.chain_id < r2.chain_id;
  }
  friend class access;
  
  template <class Archive>
  void serialize(Archive& ar, const unsigned int& i)
  {
    ar & boost::serialization::make_nvp("residue_sequence_number", resid);
    ar & boost::serialization::make_nvp("residue_name", name);
    std::ostringstream oss;
    oss << chain_id;
    std::string str = oss.str();
    ar & boost::serialization::make_nvp("chain_identifier", str);
    ar & boost::serialization::make_nvp("volume", volume);
    ar & boost::serialization::make_nvp("area", area);
  }
};

template<class Archive, class VolumeEngine>
void print_volumes_for_residue(Archive& ar, VolumeEngine& volume)
{
  std::set<Residue_stats> residues;
  for(typename VolumeEngine::Alpha_complex_3::Finite_vertices_iterator it = volume.get_alpha_complex().finite_vertices_begin(); it != volume.get_alpha_complex().finite_vertices_end(); it++)
    {
      Residue_stats stats;
      stats.resid = it->get_particle().residue_sequence_number();
      stats.chain_id = it->get_particle().chain_identifier();
      if(residues.find(stats) == residues.end())
	{
	  stats.name = it->get_particle().residue_name();
	  stats.volume = CGAL::to_double(volume.volume(it));
	  stats.area = CGAL::to_double(volume.area(it));
	  residues.insert(stats);
	}
      else
	{
	  stats = *residues.find(stats);
	  stats.volume += CGAL::to_double(volume.volume(it));
	  stats.area += CGAL::to_double(volume.area(it));
	  residues.erase(stats);
	  residues.insert(stats);
	}
    }

  ar & boost::serialization::make_nvp("residues", residues);
}

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-vorlume-pdb", "This program takes as input a PDB file.");
  workflow.start(argc, argv);

  Workflow::Surface_volume_module& module = workflow.get_volume_module();
  std::string f_name = workflow.get_output_prefix() + "_residues_volume.xml";
  std::ofstream out_xml(f_name.c_str());
  out_xml << std::fixed;
  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out_xml);

  if(module.get_surface_volume().exact != NULL)
    print_volumes_for_residue(*xml, *module.get_surface_volume().exact);
  else
    print_volumes_for_residue(*xml, *module.get_surface_volume().inexact);

  
  delete xml;
  out_xml.close();
  
  return 0;
}

