#include <iostream>
#include <sstream>
#include <iterator>
#include <algorithm>

// #include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>
// #include <SBL/CSB/Particle_info_for_proteins.hpp>
// #include <SBL/CSB/Molecular_covalent_structure.hpp>
// #include <SBL/CSB/Molecular_covalent_structure_builder_for_proteins.hpp>
// #include <SBL/IO/Protein_representation_loader.hpp>
// #include <SBL/CSB/Molecular_primitive_internal_coordinates.hpp>
// #include <SBL/CSB/Polypeptide_chain_representation.hpp>
// #include <SBL/CSB/Protein_representation.hpp>

// #include <SBL/CSB/Conformation_traits_vector.hpp>

#include <SBL/CSB/Molecular_cartesian_coordinates.hpp>
#include <SBL/CSB/Protein_representation_instantiations.hpp>

#include <SBL/IO/Conformation_loader.h>
#include <SBL/Models/Unit_system_traits_for_potential_energy.hpp>
#include <SBL/Models/Unit_system_traits_AKMA.hpp>
#include <SBL/Models/Unit_system_traits_none_AKMA.hpp>


#include <SBL/CSB/Molecular_potential_energy.hpp>
#include <SBL/CSB/Molecular_potential_energy_gradient.hpp>
#include <SBL/IO/Potential_energy_parameters.hpp>
#include <CGAL/Interval_nt.h>

#include <SBL/CSB/Molecular_potential_energy_structure_parameters_traits_default.hpp>
#include <SBL/CSB/Molecular_potential_energy_structure_parameters_traits_optimal.hpp>
namespace SBL
{
  namespace CSB
  {

  //List of classes
  class Internal_cartesian_file_converter;

  class Internal_cartesian_file_converter : public SBL::IO::Loader_base
  {
  public:

    typedef SBL::CSB::Protein_representation_HIT                                   Protein_representation;
    typedef SBL::CSB::Protein_loader_HIT                                           Protein_loader;

    /*
    typedef typename Protein_representation::Conformation_type                     Conformation;
    typedef typename Protein_representation::Polypeptide_chain                     Polypeptide_chain;
    typedef typename Polypeptide_chain::Residue Residue;
    typedef typename Polypeptide_chain::Particle_traits                            Particle_traits;
    typedef typename Polypeptide_chain::Molecular_covalent_structure               Covalent_structure;
    typedef typename Particle_traits::Particle_type                                           Atom;
    typedef typename Protein_representation::Molecular_system                     Molecular_system;
    typedef typename Molecular_system::Secondary_structure_element                            SSE;
    typedef typename Molecular_system::Model                                                  Molecular_model;
    typedef typename Covalent_structure::Particles_iterator                                   Particles_iterator;
*/
    typedef typename Protein_representation::Molecular_system                     Molecular_system;
typedef typename Protein_representation::Polypeptide_chain                     Polypeptide_chain;
typedef typename Protein_representation::Conformation_type                     Conformation;

typedef typename Molecular_system::Residue                                                Residue;
typedef typename Molecular_system::Secondary_structure_element                            SSE;
typedef typename Molecular_system::Model                                                  Molecular_model;

//typedef typename Polypeptide_chain::Residue Residue;
typedef typename Polypeptide_chain::Particle_traits                            Particle_traits;
typedef typename Polypeptide_chain::Molecular_covalent_structure               Covalent_structure;

typedef typename Covalent_structure::Particles_iterator                                   Particles_iterator;

typedef typename Particle_traits::Particle_type                                           Atom;

    // Coordinates
    typedef SBL::CSB::T_Molecular_primitive_internal_coordinates<Conformation, Covalent_structure>  Internal_coordinates;
    typedef SBL::CSB::T_Molecular_cartesian_coordinates<Conformation, Covalent_structure>           Cartesian_coordinates;

    // Potential energy unit system
    typedef double                                                                                    FT;
    typedef SBL::Models::T_Unit_system_traits_AKMA<FT>                                                UST_base;
    typedef SBL::Models::T_Unit_system_traits_for_potential_energy<UST_base>                          Unit_system_traits;

    //Parameters definition
    typedef SBL::IO::T_Potential_energy_parameters<Covalent_structure,Unit_system_traits, FT>         Potential_energy_parameters_loader;

  private:
    std::string m_o_pdb_file_name = "";
    std::string m_o_bond_lengths_file_name = "";
    std::string m_o_bond_angles_file_name = "";
    std::string m_o_dihedral_angles_file_name = "";
    std::string m_o_force_field_file = "";


  public:
      boost::program_options::options_description add_options(void) override;

      inline bool load(unsigned verbose = false, std::ostream& out = std::cout) override;

      inline bool check_options(std::string& message) const override;

  };



  boost::program_options::options_description
  Internal_cartesian_file_converter::
  add_options(void)
  {
    boost::program_options::options_description options("Conformations loader");
    options.add_options()
      ("pdb-file",
       boost::program_options::value<std::string>(&m_o_pdb_file_name),
       "File listing the covalent graph structure and the position of atoms for the CC to IC conversion.")
      ("bond-lengths-file",
       boost::program_options::value<std::string>(&m_o_bond_lengths_file_name)->default_value(""),
       "File containing space separated atom ids for each Bond and it's value.")
    ("bond-angles-file",
     boost::program_options::value<std::string>(&m_o_bond_angles_file_name)->default_value(""),
     "File containing space separated atom ids for each bond angles and it's value.")
    ("dihedral-angles-file",
     boost::program_options::value<std::string>(&m_o_dihedral_angles_file_name)->default_value(""),
     "File containing space separated atom ids for each dihedral angle and it's value.")
    ("force-field-file",
    boost::program_options::value<std::string>(&m_o_force_field_file)->default_value(""),
    "xml file containing the equilirium bond length and angles.");

    return options;
  }


  bool
  Internal_cartesian_file_converter::
  check_options(std::string& message) const
  {
      std::ostringstream oss;
      oss << "Error: ";

      if(this->m_o_pdb_file_name == "")
        {
          oss << " You have to provide a pdb file using pdb-file";
          message = oss.str();
          return false;
        }

      return true;
  }

  bool
  Internal_cartesian_file_converter::
  load(unsigned verbose, std::ostream& out)
  {
    //Loads the covalent structure and the conformation from a PDB file.
    Protein_loader loader;
    typename Protein_loader::Molecular_covalent_structure_loader& prl_mcsl = loader.get_molecular_covalent_structure_loader();
    prl_mcsl.set_loaded_file_paths({m_o_pdb_file_name});
    prl_mcsl.set_loaded_occupancy_mode(3);

    bool b = loader.load(false, out);
    if (!b) { return false; }

    Protein_representation& prot = *(loader.get_protein_representations()[0]);

    boost::filesystem::path path(m_o_pdb_file_name);
    std::string pdbtag=path.stem().string();
    if(m_o_dihedral_angles_file_name=="")
    {
        //Compute the internal coordinates
       Internal_coordinates ic;
       std::ofstream bond_output(this->get_output_prefix()+pdbtag+"_bonds.txt");
       std::ofstream bond_angle_output(this->get_output_prefix()+pdbtag+"_bond_angles.txt");
       std::ofstream dihedral_angle_output(this->get_output_prefix()+pdbtag+"_dihedral_angles.txt");
       Covalent_structure::Bond_rep canonized_bond;
       Covalent_structure::Bond_angle_rep canonized_bond_angle;
       Covalent_structure::Torsion_angle_rep canonized_dihedral_angle;
       //For all chains
        for(Protein_representation::Polypeptide_chains_iterator chain_it=prot.chains_begin();chain_it!=prot.chains_end();chain_it++)
        {
            //Identify chain id
            Polypeptide_chain& P = (*chain_it).second;
            bond_output << "#Chain " <<P.get_chain_id()<< std::endl;
            bond_output << "#Atom ids bond length(Angstrom)" << std::endl;
            bond_angle_output << "#Chain " <<P.get_chain_id()<< std::endl;
            bond_angle_output << "#Atom ids bond angle(radii)" << std::endl;
            dihedral_angle_output << "#Chain " <<P.get_chain_id()<< std::endl;
            dihedral_angle_output << "#Atom ids dihedral angle(radii)" << std::endl;
            //output all bond atom ids and length
            // Correct map TODO fix in covalent builder
            // Covalent_structure::Particle_rep p;
            Covalent_structure S=P.get_covalent_structure();
            for(Covalent_structure::Bonds_iterator b_it = S.bonds_begin(); b_it != S.bonds_end(); b_it++)
            {
                canonized_bond=S.get_canonical_rep((*b_it));
                bond_output << S.get_graph()[canonized_bond.m_source].atom->atom_serial_number() << " "
                            << S.get_graph()[canonized_bond.m_target].atom->atom_serial_number() << " "
                            << ic.get_distance(P.get_conformation(),S,canonized_bond.m_source,canonized_bond.m_target)
                            << std::endl;
            }
            //output all bond angle atom ids and value
            for(Covalent_structure::Bond_angles_iterator ba_it = S.bond_angles_begin(); ba_it != S.bond_angles_end(); ba_it++)
            {
                canonized_bond_angle=S.get_canonical_rep((*ba_it));
                bond_angle_output << S.get_graph()[canonized_bond_angle.get_head().m_source].atom->atom_serial_number() << " "
                            << S.get_graph()[canonized_bond_angle.get_head().m_target].atom->atom_serial_number() << " "
                            << S.get_graph()[canonized_bond_angle.get_tail().get_head().m_target].atom->atom_serial_number() << " "
                            << ic.get_bond_angle(P.get_conformation(),S,canonized_bond_angle)
                            << std::endl;
            }
            //output all dihedral angle atom ids and value
            for(Covalent_structure::Dihedral_angles_iterator d_it = S.dihedral_angles_begin(); d_it != S.dihedral_angles_end(); d_it++)
            {
                canonized_dihedral_angle=S.get_canonical_rep((*d_it));
                dihedral_angle_output << S.get_graph()[canonized_dihedral_angle.get_head().m_source].atom->atom_serial_number() << " "
                                      << S.get_graph()[canonized_dihedral_angle.get_head().m_target].atom->atom_serial_number() << " "
                                      << S.get_graph()[canonized_dihedral_angle.get_tail().get_head().m_target].atom->atom_serial_number() << " "
                                      << S.get_graph()[canonized_dihedral_angle.get_tail().get_tail().get_head().m_target].atom->atom_serial_number() << " "
                                      << ic.get_torsion_angle(P.get_conformation(),S,canonized_dihedral_angle)
                                      << std::endl;
            }
        }
        bond_output.close();
        bond_angle_output.close();
        dihedral_angle_output.close();
        return true;
    }
    if(prot.get_number_of_chains()==1)
    {
        Polypeptide_chain P=prot.get_the_unique_chain();
        Covalent_structure S=P.get_covalent_structure();
        if(P.get_number_of_components()>1)
        {
            out << "Error: ";
            out << "Internal to cartesian conversion impossible with more than one connected component";
            return false;
        }
        Covalent_structure::Particle_rep p1,p2,p3,p4;//particles retrieved from input IC files

        unsigned nbonds=0,nbangles=0,ndangles=0,nindependent_dangles=0;//Found in covalent graph from pdb
        unsigned nbonds_specified=0,nbangles_specified=0,ndangles_specified=0;//Found in IC specification
        std::map<Covalent_structure::Bond_rep, double> bond_distances;
        for(Covalent_structure::Bonds_iterator it = S.bonds_begin(); it != S.bonds_end(); it++)
        {
          nbonds+=1;
          bond_distances[S.get_canonical_rep(*it)];
        }

        std::map<Covalent_structure::Bond_angle_rep, double> bond_angles;
        for(Covalent_structure::Bond_angles_iterator it = S.bond_angles_begin(); it != S.bond_angles_end(); it++)
        {
            nbangles+=1;
          bond_angles[S.get_canonical_rep(*it)];
        }
        std::set<Covalent_structure::Bond_rep> independent_dihedral_angles;
        std::map<Covalent_structure::Torsion_angle_rep, double> dihedral_angles;
        for(Covalent_structure::Dihedral_angles_iterator it = S.dihedral_angles_begin(); it != S.dihedral_angles_end(); it++)
        {
            ndangles+=1;
            if(independent_dihedral_angles.find(S.get_canonical_rep((*it).get_tail().get_head()))== independent_dihedral_angles.end()){
                independent_dihedral_angles.insert(S.get_canonical_rep((*it).get_tail().get_head()));
                nindependent_dangles+=1;
            }
            dihedral_angles[S.get_canonical_rep(*it)];
        }
        std::map<unsigned, Covalent_structure::Particle_rep> atom_id_to_particle_map;
        for(Covalent_structure::Particles_iterator it = S.particles_begin(); it != S.particles_end(); it++)
        {
            atom_id_to_particle_map[S.get_graph()[(*it)].atom->atom_serial_number()]=(*it);
        }
        Potential_energy_parameters_loader parameters_loader;
        //load potential energy parameters if used
        if(this->m_o_bond_lengths_file_name=="" || this->m_o_bond_angles_file_name=="")
            {
            //! [Loading force field parameters]
            parameters_loader.set_file_name(m_o_force_field_file);
            parameters_loader.set_is_nanometer(true);//Amber metric scale in nanometer
            parameters_loader.set_is_degree(false);//Amber angles in radian
            parameters_loader.set_is_kilojoule(true);//Amber constants are for joule, not calories
            parameters_loader.set_is_coulomb(true);
            parameters_loader.set_ignore_1_3_interactions(true);
            parameters_loader.load(true);

            if (!parameters_loader.load(true))
                return false;
        }
        // Define bond lengths from equilibrium
        if(this->m_o_bond_lengths_file_name == "")
        {
            for(std::map<Covalent_structure::Bond_rep, double>::iterator it=bond_distances.begin();it!=bond_distances.end();it++)
                bond_distances[it->first]=parameters_loader.get_equilibrium_bond_length(S, it->first).value();
        }
        // Define bond lengths from IC file
        else
        {

            Covalent_structure::Bond_rep b;
            double length;
            std::ifstream bin(m_o_bond_lengths_file_name);
            std::string line;
            while (std::getline(bin, line))
              {
                if(line[0]!='#')
                {

                    nbonds_specified+=1;
                    std::istringstream iss(line);
                    iss >> p1 >> p2 >> length;
                    assert(atom_id_to_particle_map.find(p1)!=atom_id_to_particle_map.end());
                    p1=atom_id_to_particle_map[p1];
                    assert(atom_id_to_particle_map.find(p2)!=atom_id_to_particle_map.end());
                    p2=atom_id_to_particle_map[p2];
                    b=boost::edge(p1,p2,S.get_graph()).first;
                    b=S.get_canonical_rep(b);
                    assert(bond_distances.find(b)!=bond_distances.end());
                    bond_distances[b]=length;
                }

              }
            bin.close();
        }
        // Define bond angles from equilibrium
        if(this->m_o_bond_angles_file_name == "")
        {
            for(std::map<Covalent_structure::Bond_angle_rep, double>::iterator it=bond_angles.begin();it!=bond_angles.end();it++)
                bond_angles[it->first]=parameters_loader.get_equilibrium_bond_angle(S, it->first).value();
        }
        // Define bond angles from IC file otherwise
        else
        {
            Covalent_structure::Bond_angle_rep ba;
            double angle;
            std::ifstream ba_in(m_o_bond_angles_file_name);
            std::string line;
            while (std::getline(ba_in, line))
              {
                if(line[0]!='#')
                {
                    nbonds_specified+=1;
                    std::istringstream iss(line);
                    iss >> p1 >> p2  >> p3 >> angle;
                    assert(atom_id_to_particle_map.find(p1)!=atom_id_to_particle_map.end());
                    p1=atom_id_to_particle_map[p1];
                    assert(atom_id_to_particle_map.find(p2)!=atom_id_to_particle_map.end());
                    p2=atom_id_to_particle_map[p2];
                    assert(atom_id_to_particle_map.find(p3)!=atom_id_to_particle_map.end());
                    p3=atom_id_to_particle_map[p3];
                    ba.get_head()=boost::edge(p1,p2,S.get_graph()).first;
                    ba.get_tail().get_head()=boost::edge(p2,p3,S.get_graph()).first;
                    ba=S.get_canonical_rep(ba);
                    assert(bond_angles.find(ba)!=bond_angles.end());
                    bond_angles[ba]=angle;
                }

              }
            ba_in.close();
        }
        // Define dihedral angles from IC file
        Covalent_structure::Dihedral_angles_iterator it = S.dihedral_angles_begin();
        Covalent_structure::Torsion_angle_rep da=(*it);
        double angle;
        std::ifstream da_in(m_o_dihedral_angles_file_name);
        std::string line;
        while (std::getline(da_in, line))
          {
            if(line[0]!='#')
            {
                std::istringstream iss(line);
                iss >> p1 >> p2  >> p3  >> p4  >> angle;
                assert(atom_id_to_particle_map.find(p1)!=atom_id_to_particle_map.end());
                p1=atom_id_to_particle_map[p1];
                assert(atom_id_to_particle_map.find(p2)!=atom_id_to_particle_map.end());
                p2=atom_id_to_particle_map[p2];
                assert(atom_id_to_particle_map.find(p3)!=atom_id_to_particle_map.end());
                p3=atom_id_to_particle_map[p3];
                assert(atom_id_to_particle_map.find(p4)!=atom_id_to_particle_map.end());
                p4=atom_id_to_particle_map[p4];
                da.get_head()=boost::edge(p1,p2,S.get_graph()).first;
                da.get_tail().get_head()=boost::edge(p2,p3,S.get_graph()).first;
                da.get_tail().get_tail().get_head()=boost::edge(p3,p4,S.get_graph()).first;
                da=S.get_canonical_rep(da);
                assert(dihedral_angles.find(da)!=dihedral_angles.end());
                dihedral_angles[da]=angle;
            }

          }
        da_in.close();
        // Convert to cartesian
        Cartesian_coordinates cc;
        Conformation C = cc(S, bond_distances, bond_angles, dihedral_angles);
        std::ofstream Cartesian_coordinates(this->get_output_prefix()+pdbtag+"_cartesian.txt");
        Cartesian_coordinates << "#Atom id x y z" << std::endl;
        std::vector<std::pair<unsigned,std::array<double,3>>> id_pos_pairs;
        for(Covalent_structure::Particles_iterator it=S.particles_begin();it!=S.particles_end();it++)
        {
            id_pos_pairs.push_back(std::pair<unsigned,std::array<double,3>>(S.get_graph()[*it].atom->atom_serial_number(),std::array<double,3>{C[S.get_particle_linearPosition(*it)*3],C[S.get_particle_linearPosition(*it)*3+1],C[S.get_particle_linearPosition(*it)*3+2]}));
        }
        std::sort(id_pos_pairs.begin(),id_pos_pairs.end());
        for(unsigned i=0;i<C.size()/3;i++)
        {
            Cartesian_coordinates <<  id_pos_pairs[i].first << " ";
            for(unsigned j=0;j<3;j++)
                Cartesian_coordinates << id_pos_pairs[i].second[j] <<" ";
            Cartesian_coordinates << std::endl;
        }
        return true;
    }
    return false;// TODO disulfide bonds
  }
  }
}
