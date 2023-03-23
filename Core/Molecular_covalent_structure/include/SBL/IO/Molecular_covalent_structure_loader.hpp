#pragma once

namespace SBL {
  namespace IO {

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder>
    unsigned T_Molecular_covalent_structure_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder>::s_coarse_level = 0;

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder>
    double T_Molecular_covalent_structure_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder>::s_max_bond_distance = 3;

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder>
    bool T_Molecular_covalent_structure_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder>::s_allow_incomplete_chains = false;

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder>
    bool T_Molecular_covalent_structure_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder>::s_without_disulfide_bonds = false;

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder>
    boost::program_options::options_description
    T_Molecular_covalent_structure_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder>::
    add_options(void)const
    {
      auto base_options = Base::add_options();

      boost::program_options::options_description options("Covalent structures loader");
      options.add_options()
	("coarse-level",
	 boost::program_options::value<unsigned>(&Self::s_coarse_level)->default_value(0),
	 "coarse level (0 : none, 1 : heavy atoms, 2 : residues)")
	("max-bond-distance",
	 boost::program_options::value<double>(&Self::s_max_bond_distance)->default_value(3),
	 "Maximal bond distance between C of a residue and N of the next residue (3 Angstrom by default)")
	("no-ss-bonds",
	 boost::program_options::value<bool>(&Self::s_without_disulfide_bonds)->default_value(false)->implicit_value(true),
	 "does not perform disulfide bonds calculations")
	("allow-incomplete-chains",
 boost::program_options::value<bool>(&Self::s_allow_incomplete_chains)->default_value(false)->implicit_value(true),
	 "Allows to load residues even if there are missing ones");

      base_options.add(options);

      return base_options;
    }

    //XRT: discuss this with Tom
    // template <class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ESBTLMolecularSystem>
    // const std::string&
    // T_Molecular_covalent_structure_loader<MolecularCovalentStructure, MolecularCovalentStructureBuilder, ESBTLMolecularSystem>::
    // get_input_file_name(void)const
    // {
    //   return this->s_pdb_file_names[0];
    // }

    //XRT: discuss this with Tom
    // template <class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ESBTLMolecularSystem>
    // const std::string&
    // T_Molecular_covalent_structure_loader<MolecularCovalentStructure, MolecularCovalentStructureBuilder, ESBTLMolecularSystem>::
    // get_input_file_name(unsigned i)const
    // {
    //   assert(i < this->s_pdb_file_names.size());
    //   return this->s_pdb_file_names[i];
    // }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder>
    void
    T_Molecular_covalent_structure_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder>::
    add_input_file_name(const std::string& file_name)
    {
      Self::s_pdb_file_names.push_back(file_name);
    }


    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder>
    void
    T_Molecular_covalent_structure_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder>::
    set_coarse_level(unsigned coarse_level)
    {
      Self::s_coarse_level = coarse_level;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder>
    void
    T_Molecular_covalent_structure_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder>::
    set_max_bond_distance(double max_bond_distance)
    {
      Self::s_max_bond_distance = max_bond_distance;
    }


    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder>
    void
    T_Molecular_covalent_structure_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder>::
    set_loaded_water(bool with_water)
    {
      Self::s_is_loaded_water = with_water;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder>
    void
    T_Molecular_covalent_structure_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder>::
    set_loaded_hetatoms(bool with_hetatoms)
    {
      Self::s_is_loaded_hetatoms = with_hetatoms;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder>
    void
    T_Molecular_covalent_structure_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder>::
    set_allow_incomplete_chains(bool with_incomplete_chains)
    {
      Self::s_allow_incomplete_chains = with_incomplete_chains;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder>
    void
    T_Molecular_covalent_structure_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder>::
    set_without_disulfide_bonds(bool without_ss)
    {
      Self::s_without_disulfide_bonds = without_ss;
    }
    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder>
    void
    T_Molecular_covalent_structure_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder>::
    set_occupancy_factor(unsigned i)
    {
      Self::s_occupancy_mode = i;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder>
    void
    T_Molecular_covalent_structure_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder>::
    set_loaded_chains(const std::string& chains)
    {
      if(Self::s_loaded_chains.empty())
	Self::s_loaded_chains.push_back(chains);
      else
	Self::s_loaded_chains[0] = chains;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder>
    void
    T_Molecular_covalent_structure_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder>::
    set_loaded_chains(unsigned i, const std::string& chains)
    {
      while(Self::s_loaded_chains.size() < i)
	Self::s_loaded_chains.push_back("");

      if(Self::s_loaded_chains.size() == i)
	Self::s_loaded_chains.push_back(chains);
      else
	Self::s_loaded_chains[i] = chains;
    }


    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder>
    unsigned
    T_Molecular_covalent_structure_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder>::
    get_number_of_loaded_covalent_structures(void)const
    {
      return this->m_structures.size();
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder>
    const MolecularCovalentStructure&
    T_Molecular_covalent_structure_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder>::
    get_covalent_structure(unsigned i)const
    {
      assert(i < this->get_number_of_loaded_covalent_structures());
      return this->m_structures[i];
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder>
    MolecularCovalentStructure&
    T_Molecular_covalent_structure_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder>::
    get_covalent_structure(unsigned i)
    {
      assert(i < this->get_number_of_loaded_covalent_structures());
      return this->m_structures[i];
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder>
    int
    T_Molecular_covalent_structure_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder>::
    make_covalent_structure_conformation_mapping(const typename Molecular_system::Model& model, MolecularCovalentStructure& structure)
    {
      //First initializes all mapping to -1:
      for(unsigned i = 0; i < structure.get_number_of_particles(); i++)
	structure.set_particle_position(i, -1);

      //Second, for each particle in the model, find the corresponding
      //vertex, and set it to its index in the model, i.e its order of
      //appearence in the PDB file. We need to sort the atoms by their
      //atomic_serial_number :
      std::map<int, const typename Molecular_system::Atom*> index_to_atom;
      for(typename Molecular_system::Model::Atoms_const_iterator it = model.atoms_begin();  it != model.atoms_end(); it++)
	{
	  index_to_atom.insert(std::make_pair(it->atom_serial_number(), &*it));
	}

      int i = 0;
      for(typename std::map<int, const typename Molecular_system::Atom*> ::const_iterator it = index_to_atom.begin(); it != index_to_atom.end(); it++, i++)
	{
	  //Find the atom in the structure.
	  std::pair<bool, typename MolecularCovalentStructure::Particle_rep> p = this->m_info_finder(structure, it->second->residue().chain().chain_identifier(), it->second->residue().residue_sequence_number(), it->second->residue().insertion_code(), it->second->atom_name());
	  //Set its index.
	  if(p.first)
	    {
	      structure.set_particle_position(p.second, i);
	    }
	}
      if(Self::s_without_disulfide_bonds)
	return i;

      //Finally add disulfide bonds
      Disulfide_bonds_finder finder;
      finder.add_residues(model.residues_begin(), model.residues_end());
      finder.find_disulfide_bonds();
      this->m_tot_number_of_ss_bonds.push_back(finder.get_disulfide_bonds().size());
      this->m_number_of_ss_bonds.push_back(0);

      for(unsigned i = 0; i < finder.get_disulfide_bonds().size(); i++)
	{
	  const  typename Disulfide_bonds_finder::Disulfide_bond& bond = finder.get_disulfide_bonds()[i];
	  std::pair<bool, typename MolecularCovalentStructure::Particle_rep> p1 = this->m_info_finder(structure, bond.cys_one.chain, bond.cys_one.resid, bond.cys_one.inscode, "SG");
	  std::pair<bool, typename MolecularCovalentStructure::Particle_rep> p2 = this->m_info_finder(structure, bond.cys_two.chain, bond.cys_two.resid, bond.cys_two.inscode, "SG");

	  if(p1.first && p2.first)
	    {
	      structure.add_bond(p1.second, p2.second);
	      this->m_number_of_ss_bonds.back()++;
	    }
	}

      return i;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder>
    void
    T_Molecular_covalent_structure_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder>::
    add_water(typename Molecular_system::Model& model, MolecularCovalentStructure& structure, const MolecularCovalentStructureBuilder& builder, int index)
    {
      for(typename Molecular_system::Model::Residues_iterator it = model.residues_begin(); it != model.residues_end(); it++)
	{
	  if(it->residue_name().compare("HOH") == 0)
	    {
	      typename MolecularCovalentStructure::Particle_rep o = builder.add_water(*it, structure);
	      structure.set_particle_position(o, index);
	      index++;
	    }
	}

    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder>
    std::string
    T_Molecular_covalent_structure_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder>::
    get_output_prefix_from_pdb(const std::string& file_name)const
    {
      boost::filesystem::path path(file_name);
      std::ostringstream prefix_oss;
      prefix_oss << "_cs_pdb_files_"  << path.stem().string() << "_";
      return prefix_oss.str();
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder>
    std::string
    T_Molecular_covalent_structure_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder>::
    get_output_prefix(void)const
    {
      std::ostringstream prefix_oss;

      // names of pdb files
      for(unsigned i = 0; i < Self::s_pdb_file_names.size(); i++) prefix_oss << this->get_output_prefix_from_pdb(Self::s_pdb_file_names[i]);
      // xfc: adding chains spec in output prefix
      for(unsigned i = 0; i < Self::s_loaded_chains.size(); i++)  prefix_oss << "_chains_" << Self::s_loaded_chains[i];

      if(Self::s_occupancy_mode != 2)	prefix_oss << "_p_" << Self::s_occupancy_mode << "_";

      return prefix_oss.str();
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder>
    std::string
    T_Molecular_covalent_structure_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder>::
    get_name(void)const
    {
      return "SBL::IO::T_Molecular_covalent_structure_loader";
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder>
    bool
    T_Molecular_covalent_structure_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder>::
    check_options(const std::string& file_name, std::string& message)const
    {
      std::ostringstream oss;
      oss << "Error: ";
      if(file_name.compare("") == 0)
	{
	  oss << " You have to provide a input file name.";
	  message = oss.str();
	  return false;
	}
      else
	{
	  std::ifstream in(file_name.c_str());
	  if(!in.is_open())
	    {
	      oss << "Cannot open " << file_name << " .";
	      message = oss.str();
	      return false;
	    }
	  in.close();
	}

      if(Self::s_occupancy_mode > 5)
	{
	  oss << " You have to specify a valid occupancy mode.";
	  message = oss.str();
	  return false;
	}

      return true;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder>
    bool
    T_Molecular_covalent_structure_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder>::
    check_options(std::string& message)const
    {
      for(unsigned i = 0; i < Self::s_pdb_file_names.size(); i++)
	if(!this->check_options(Self::s_pdb_file_names[i], message))
	  return false;

      std::ostringstream oss;
      oss << "Error: ";

      return true;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder>
    bool
    T_Molecular_covalent_structure_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder>::
    load_covalent_structure_from_pdb(const std::string& pdb_file_name)
    {
      
      this->m_systems.push_back(std::vector<Molecular_system>());
      PDB_line_selector_one_system selector(Is_loaded_atom(Self::s_is_loaded_water, true, false, (Self::s_loaded_chains.size() >= this->m_systems.size()) ? Self::s_loaded_chains[this->m_systems.size() - 1] : ""));
      All_atom_system_builder system_builder(this->m_systems.back(), selector.max_nb_systems());
      ESBTL::Line_reader_with_info<PDBLineFormat, PDB_line_selector_one_system, All_atom_system_builder> reader(selector,system_builder);
      bool reading_ok = false;
      switch((Occ_pol)Self::s_occupancy_mode)
	{
	case OP_FORBIDDEN:
	  reading_ok = reader.template read<ESBTL::ASCII>(pdb_file_name,
							  No_occupancy_policy(),
							  ' ');
	  break;
	case OP_ALL:
	  reading_ok = reader.template read<ESBTL::ASCII>(pdb_file_name,
							  Accept_all_occupancy_policy(),
							  ' ');
	  break;
	case OP_NONE:
	  reading_ok = reader.template read<ESBTL::ASCII>(pdb_file_name,
							  Accept_none_occupancy_policy(),
							  ' ');
	  break;
	case OP_MAX:
	  reading_ok = reader.template read<ESBTL::ASCII>(pdb_file_name,
							  Max_occupancy_policy(),
							  ' ');
	  break;
	case OP_MIN:
	  reading_ok = reader.template read<ESBTL::ASCII>(pdb_file_name,
							  Min_occupancy_policy(),
							  ' ');
	  break;
	case OP_LIST:
	  reading_ok = false;
	  break;
	}
      if(reading_ok)
	{
	  std::vector<std::pair<char, int> > missing_residues;
	  this->gather_missing_residues(this->m_systems.back()[0].get_model(1), std::back_inserter(missing_residues));
	  if(!missing_residues.empty())
	    {
	      std::cerr << "There are " << missing_residues.size() << " missing residues (chain id, res id):";
	      for(std::size_t i = 0; i < missing_residues.size(); i++)
		std::cerr << " (" << missing_residues[i].first << ", " << missing_residues[i].second << ")";
	      std::cerr << std::endl;
	    }
	  if(!Self::s_allow_incomplete_chains && !missing_residues.empty())
	    {
	      return false;
	    }
	  this->m_number_of_loaded_atoms.push_back(this->m_systems.back()[0].get_model(1).number_of_atoms());
	  this->m_number_of_loaded_residues.push_back(this->m_systems.back()[0].get_model(1).number_of_residues());
	  this->m_structures.push_back(MolecularCovalentStructure());
	  MolecularCovalentStructureBuilder builder(Self::s_coarse_level, Self::s_max_bond_distance);
	  builder(this->m_systems.back()[0].get_model(1), this->m_structures.back());

	  int index = this->make_covalent_structure_conformation_mapping(this->m_systems.back()[0].get_model(1), this->m_structures.back());

	  this->add_water(this->m_systems.back()[0].get_model(1), this->m_structures.back(), builder, index);
	}
      return reading_ok;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder>
    bool
    T_Molecular_covalent_structure_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder>::
    load(unsigned verbose, std::ostream& out)
    {
      Base::load(verse, out);

      std::string message;
      if(!this->check_options(message))
      {
        std::cerr << message << std::endl;
        return false;
      }
      for(unsigned i = 0; i < Self::s_pdb_file_names.size(); i++)
	if(!this->load_covalent_structure_from_pdb(Self::s_pdb_file_names[i]))
	  {
	    std::cerr << "Problem while parsing file " << Self::s_pdb_file_names[i] << std::endl;
	    return false;
	  }
      if(verbose)
	{
	  out << "Covalent Structure File Loader statistics: " << std::endl;
	  this->statistics(out);
	}

      return true;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder>
    void
    T_Molecular_covalent_structure_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder>::
    statistics(std::ostream& out)
    {
      out << "Number of loaded covalent structures: " << this->get_number_of_loaded_covalent_structures() << std::endl;
      out << "Details for each covalent structure :" << std::endl;

      for(unsigned i = 0; i < this->get_number_of_loaded_covalent_structures(); i++)
	{
	  out << "-- structure " << (i+1) << ":" << std::endl;
      	  out << "-- -- Number of loaded chains: " << this->m_systems[i][0].get_model(1).number_of_chains() << std::endl;
      	  out << "-- -- Number of loaded atoms: " << this->m_number_of_loaded_atoms[i] << std::endl;
	  out << "-- -- Number of loaded residues: " << this->m_number_of_loaded_residues[i] << std::endl;
      	  out << "-- -- Number of particles: " << this->get_covalent_structure(i).get_number_of_particles() << std::endl;
      	  out << "-- -- Number of embedded particles: " << this->get_covalent_structure(i).get_number_of_embedded_particles() << std::endl;
      	  out << "-- -- Number of bonds: " << this->get_covalent_structure(i).get_number_of_bonds() << std::endl;
      	  out << "-- -- Number of embedded bonds: " << this->get_covalent_structure(i).get_number_of_embedded_bonds() << std::endl;
	  if(!Self::s_without_disulfide_bonds)
	    {
	      out << "-- -- Number of built disulfide bonds: " << this-> m_number_of_ss_bonds[i] << " / " << this->m_tot_number_of_ss_bonds[i] << std::endl;

	    }
	}

    }


  template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder>
  template <class OutputIterator>
  OutputIterator
  T_Molecular_covalent_structure_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder>::
  gather_missing_residues(const typename Molecular_system::Model& model, OutputIterator out)const
  {
    for(typename Molecular_system::Model::Chains_const_iterator it = model.chains_begin(); it != model.chains_end(); it++)
      {
	int last_resid = -1;
	for(typename Molecular_system::Model::Chain::Residues_const_iterator jt = it->residues_begin(); jt != it->residues_end(); jt++)
	  {
	    if(jt->residue_name().compare("HOH") == 0)
	      continue;

	    int resid = jt->residue_sequence_number();
	    if(last_resid >= 0)
	      for(int id = last_resid + 1; id < jt->residue_sequence_number(); id++)
		{
		  *out = std::make_pair(it->chain_identifier(), id);
		}
	    last_resid = resid;
	  }
      }

    return out;
  }

  } // namespace IO
} // namespace SBL
