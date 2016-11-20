#include <iostream>
#include <sstream>
#include <iterator>
#include <algorithm>

#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder.hpp>
#include <SBL/IO/Molecular_covalent_structure_loader.hpp>

//Custom information attached to a particle in the covalent structure
struct Particle_info
{
  int         res_id;
  std::string res_name;
  std::string atom_name;
  char        chain_id;
  Particle_info()
  {
  }
  bool operator<(const Particle_info& info)const
  {
    if(this->chain_id < info.chain_id)
      return true;
    if(this->chain_id > info.chain_id)
      return false;
    if(this->res_id < info.res_id)
      return true;
    if(this->res_id > info.res_id)
      return false;
    return this->atom_name < info.atom_name;
  }
  friend std::ostream& operator<<(std::ostream& out, const Particle_info& info)
  {
    out << info.atom_name;
    return out;
  }
};
namespace SBL { namespace CSB {
    template <>
    class T_Particle_info_builder<Particle_info>
    {
    public:
      Particle_info operator()(char chain_id, int res_id, const std::string& res_name, const std::string& atom_name)const
      {
	Particle_info info;
	info.chain_id = chain_id;
	info.res_id = res_id;
	info.res_name = res_name;
	info.atom_name = atom_name;
	return info;
      }
    };
  }}


typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info> Covalent_structure;
typedef SBL::CSB::T_Molecular_covalent_structure_builder<Covalent_structure> Covalent_structure_builder;
typedef SBL::IO::T_Molecular_covalent_structure_loader<Covalent_structure, Covalent_structure_builder> Covalent_structure_loader;

int main(int argc, char *argv[])
{
  if(argc < 2)
    return -1;
  
  //Loads the covalent structure from a PDB file.
  Covalent_structure_loader loader;
  loader.add_input_file_name(argv[1]);
  if(argc > 2)
    loader.set_coarse_level(atoi(argv[2]));
  loader.load(true, std::cout);

  Covalent_structure S = loader.get_covalent_structure(0);
  std::ofstream out("structure.dot");
  S.print(out);
  out.close();
  return 0;
}
