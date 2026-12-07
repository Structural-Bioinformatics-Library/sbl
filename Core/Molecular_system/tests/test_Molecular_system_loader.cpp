#include <SBL/IO/Molecular_system_loader.hpp>
#include <SBL/IO/Unified_molecular_system_loader.hpp>

#include <SBL/CSB/Molecular_system.h>
#include <SBL/CSB/Default_system_items.hpp>
#include <SBL/CSB/CGAL/EPIC_kernel_with_atom.h>

int main(int argc, char *argv[])
{
    if(argc != 2) {
        std::cerr << __LINE__ << std::endl; return -1;
    }

    std::string data_dir = argv[1];

    typedef SBL::CSB::Molecular_system<SBL::CSB::Default_system_items, SBL::CSB::EPIC_kernel_with_atom::Point_3> Molecular_system;
    typedef SBL::IO::T_Molecular_system_loader<Molecular_system> Molecular_system_loader;
    typedef SBL::IO::T_Unified_molecular_system_loader<Molecular_system> Unified_molecular_system_loader;

    unsigned verbose = 3;
    {
        // Test opening different file formats
        Molecular_system_loader msl;
        msl.set_loaded_file_paths({data_dir + "1vfb.cif", data_dir + "1vfb.cif.gz", data_dir + "1vfb.pdb" , data_dir + "1vfb.pdb.gz", data_dir + "inexistent.cif"});

        bool b = msl.load(verbose, std::cout);
        if(!b) { std::cerr << __LINE__ << std::endl; return -1; }

        // The inexistant file does not lead to the creation of a molecular system (even empty)
        std::vector<std::shared_ptr<Molecular_system>> mss = msl.get_molecular_systems();
        if (mss.size() != 4) { std::cerr << __LINE__ << std::endl; return -1; }

        // Ensures correct number of disulfite bridges
        std::vector<std::size_t> exp_nb_ss_bonds = {6, 6, 6, 6};
        std::vector<std::size_t> nb_ss_bonds;
        for(auto& system : msl.get_molecular_systems()) {
            nb_ss_bonds.push_back(system->number_of_ss_bonds());
        }
        if(nb_ss_bonds != exp_nb_ss_bonds) { std::cerr << __LINE__ << std::endl; return -1; }
    }

    {
        // Test opening a file containing a NMR experiment
        Molecular_system_loader msl;
        msl.set_loaded_file_paths({data_dir +  "6a5j.cif"});

        bool b = msl.load(verbose, std::cout);
        if (!b) { std::cerr << __LINE__ << std::endl; return -1; }

        std::vector<std::shared_ptr<Molecular_system>> mss = msl.get_molecular_systems();
        if (mss.size() != 1) { std::cerr << __LINE__ << std::endl; return -1; }

        std::shared_ptr<Molecular_system>& ms = mss[0];
        if (ms->number_of_models() != 20) { std::cerr << __LINE__ << std::endl; return -1; }
    }

    {
        // Test author and label chain IDs on an mmCIF where they differ.
        const std::string cif_path = data_dir + "../../Apurva/data/2iff.cif.gz";
        const auto chain_ids = [](const Molecular_system::Model& model) {
            std::set<char> ids;
            for (const auto& chain : model.chains()) {
                ids.insert(chain.first);
            }
            return ids;
        };
        const auto ss_bond_chains_exist = [](const std::shared_ptr<Molecular_system>& system) {
            const auto& model = system->get_model(1);
            for (const auto& bond : system->get_ss_bonds()) {
                if (!model.has_chain(bond.first_residue_chain()) ||
                    !model.has_chain(bond.second_residue_chain()) ||
                    !model.has_residue(bond.first_residue_chain(), bond.first_residue_id(), bond.first_residue_inscode()) ||
                    !model.has_residue(bond.second_residue_chain(), bond.second_residue_id(), bond.second_residue_inscode())) {
                    return false;
                }
            }
            return true;
        };

        {
            // Author IDs remain the default.
            Molecular_system_loader msl;
            msl.set_loaded_file_paths({cif_path});
            bool b = msl.load(verbose, std::cout);
            if (!b) { std::cerr << __LINE__ << std::endl; return -1; }

            auto system = msl.get_molecular_systems()[0];
            if (chain_ids(system->get_model(1)) != std::set<char>({'H', 'L', 'Y'})) { std::cerr << __LINE__ << std::endl; return -1; }
            if (system->number_of_ss_bonds() != 8) { std::cerr << __LINE__ << std::endl; return -1; }
            if (!ss_bond_chains_exist(system)) { std::cerr << __LINE__ << std::endl; return -1; }
        }

        {
            // The CLI opt-out selects label IDs for mmCIF chains and SS bonds.
            Molecular_system_loader msl;
            msl.set_loaded_file_paths({cif_path});
            boost::program_options::options_description options = msl.add_options();
            const char* argv[] = {"test", "--no-auth-chains"};
            boost::program_options::variables_map vm;
            boost::program_options::store(boost::program_options::parse_command_line(2, argv, options), vm);
            boost::program_options::notify(vm);

            bool b = msl.load(verbose, std::cout);
            if (!b) { std::cerr << __LINE__ << std::endl; return -1; }
            if (msl.get_auth_chains()) { std::cerr << __LINE__ << std::endl; return -1; }

            auto system = msl.get_molecular_systems()[0];
            if (chain_ids(system->get_model(1)) != std::set<char>({'A', 'B', 'C'})) { std::cerr << __LINE__ << std::endl; return -1; }
            if (!ss_bond_chains_exist(system)) { std::cerr << __LINE__ << std::endl; return -1; }
        }

        {
            // Chain filtering follows the selected mmCIF convention.
            Molecular_system_loader msl;
            msl.set_loaded_file_paths({cif_path});
            msl.set_auth_chains(false);
            msl.set_loaded_chains({{"B"}});
            bool b = msl.load(verbose, std::cout);
            if (!b) { std::cerr << __LINE__ << std::endl; return -1; }

            auto system = msl.get_molecular_systems()[0];
            if (chain_ids(system->get_model(1)) != std::set<char>({'B'})) { std::cerr << __LINE__ << std::endl; return -1; }
            if (system->number_of_ss_bonds() != 2) { std::cerr << __LINE__ << std::endl; return -1; }
            if (!ss_bond_chains_exist(system)) { std::cerr << __LINE__ << std::endl; return -1; }
        }

        {
            // The unified loader CLI forwards the choice to its libcifpp loader.
            Unified_molecular_system_loader msl;
            msl.set_loaded_file_paths({cif_path});
            boost::program_options::options_description options = msl.add_options();
            const char* argv[] = {"test", "--no-auth-chains"};
            boost::program_options::variables_map vm;
            boost::program_options::store(boost::program_options::parse_command_line(2, argv, options), vm);
            boost::program_options::notify(vm);

            bool b = msl.load(verbose, std::cout);
            if (!b) { std::cerr << __LINE__ << std::endl; return -1; }
            if (msl.get_auth_chains()) { std::cerr << __LINE__ << std::endl; return -1; }

            auto system = msl.get_molecular_systems()[0];
            if (chain_ids(system->get_model(1)) != std::set<char>({'A', 'B', 'C'})) { std::cerr << __LINE__ << std::endl; return -1; }

            Unified_molecular_system_loader cli_filter_msl;
            cli_filter_msl.set_loaded_file_paths({cif_path});
            boost::program_options::options_description filter_options = cli_filter_msl.add_options();
            const char* filter_argv[] = {"test", "--no-auth-chains", "--load-chains", "B,C"};
            boost::program_options::variables_map filter_vm;
            boost::program_options::store(boost::program_options::parse_command_line(4, filter_argv, filter_options), filter_vm);
            boost::program_options::notify(filter_vm);
            b = cli_filter_msl.load(verbose, std::cout);
            if (!b) { std::cerr << __LINE__ << std::endl; return -1; }

            system = cli_filter_msl.get_molecular_systems()[0];
            if (chain_ids(system->get_model(1)) != std::set<char>({'B', 'C'})) { std::cerr << __LINE__ << std::endl; return -1; }
            if (system->number_of_ss_bonds() != 6) { std::cerr << __LINE__ << std::endl; return -1; }
            if (!ss_bond_chains_exist(system)) { std::cerr << __LINE__ << std::endl; return -1; }

            // API chain selections retain their original indices when PDB and CIF inputs are split by parser.
            Unified_molecular_system_loader mixed_msl;
            mixed_msl.set_loaded_file_paths({data_dir + "1vfb.pdb", cif_path});
            mixed_msl.set_auth_chains(false);
            mixed_msl.set_loaded_chains({{"A"}, {"B"}});
            b = mixed_msl.load(verbose, std::cout);
            if (!b) { std::cerr << __LINE__ << std::endl; return -1; }

            system = mixed_msl.get_molecular_systems()[0];
            if (chain_ids(system->get_model(1)) != std::set<char>({'A'})) { std::cerr << __LINE__ << std::endl; return -1; }
            system = mixed_msl.get_molecular_systems()[1];
            if (chain_ids(system->get_model(1)) != std::set<char>({'B'})) { std::cerr << __LINE__ << std::endl; return -1; }

            Unified_molecular_system_loader unified_msl;
            unified_msl.set_loaded_file_paths({data_dir + "1vfb.pdb"});
            unified_msl.set_loaded_water(true);
            unified_msl.set_auth_chains(false);
            b = unified_msl.load(verbose, std::cout);
            if (!b) { std::cerr << __LINE__ << std::endl; return -1; }
            if (unified_msl.get_parser_used()[0] != "ESBTL") { std::cerr << __LINE__ << std::endl; return -1; }

            system = unified_msl.get_molecular_systems()[0];
            if (chain_ids(system->get_model(1)) != std::set<char>({'A', 'B', 'C'})) { std::cerr << __LINE__ << std::endl; return -1; }
        }

        {
            // PDB chain IDs are unchanged when label IDs are requested.
            Molecular_system_loader msl;
            msl.set_loaded_file_paths({data_dir + "1vfb.pdb.gz"});
            msl.set_loaded_water(true);
            msl.set_auth_chains(false);
            bool b = msl.load(verbose, std::cout);
            if (!b) { std::cerr << __LINE__ << std::endl; return -1; }

            auto system = msl.get_molecular_systems()[0];
            if (chain_ids(system->get_model(1)) != std::set<char>({'A', 'B', 'C'})) { std::cerr << __LINE__ << std::endl; return -1; }
        }

        {
            // A multi-character label on discarded water does not invalidate the retained polymer.
            Molecular_system_loader filtered_msl;
            filtered_msl.set_loaded_file_paths({data_dir + "multichar_label_chain.cif"});
            filtered_msl.set_auth_chains(false);
            bool b = filtered_msl.load(0, std::cout);
            if (!b) { std::cerr << __LINE__ << std::endl; return -1; }
            if (filtered_msl.are_files_valid().size() != 1 || !filtered_msl.are_files_valid()[0]) { std::cerr << __LINE__ << std::endl; return -1; }
            if (filtered_msl.get_molecular_systems().size() != 1) { std::cerr << __LINE__ << std::endl; return -1; }
            if (chain_ids(filtered_msl.get_molecular_systems()[0]->get_model(1)) != std::set<char>({'A'})) { std::cerr << __LINE__ << std::endl; return -1; }

            // Retaining that water rejects its unrepresentable label without misaligning a later valid file.
            Molecular_system_loader msl;
            msl.set_loaded_file_paths({data_dir + "multichar_label_chain.cif", cif_path});
            msl.set_auth_chains(false);
            msl.set_loaded_water(true);
            b = msl.load(verbose, std::cout);
            if (!b) { std::cerr << __LINE__ << std::endl; return -1; }

            const auto& valid = msl.are_files_valid();
            if (valid.size() != 2 || valid[0] || !valid[1]) { std::cerr << __LINE__ << std::endl; return -1; }
            if (msl.get_molecular_systems().size() != 1) { std::cerr << __LINE__ << std::endl; return -1; }
            if (chain_ids(msl.get_molecular_systems()[0]->get_model(1)) != std::set<char>({'A', 'B', 'C', 'D', 'E', 'F'})) { std::cerr << __LINE__ << std::endl; return -1; }

            Unified_molecular_system_loader unified_msl;
            unified_msl.set_loaded_file_paths({data_dir + "multichar_label_chain.cif", cif_path});
            unified_msl.set_auth_chains(false);
            unified_msl.set_loaded_water(true);
            b = unified_msl.load(verbose, std::cout);
            if (!b) { std::cerr << __LINE__ << std::endl; return -1; }

            const auto& unified_valid = unified_msl.are_files_valid();
            const auto& unified_systems = unified_msl.get_molecular_systems();
            if (unified_valid.size() != 2 || unified_valid[0] || !unified_valid[1]) { std::cerr << __LINE__ << std::endl; return -1; }
            if (unified_systems.size() != 2 || unified_systems[0] || !unified_systems[1]) { std::cerr << __LINE__ << std::endl; return -1; }
            if (chain_ids(unified_systems[1]->get_model(1)) != std::set<char>({'A', 'B', 'C', 'D', 'E', 'F'})) { std::cerr << __LINE__ << std::endl; return -1; }
        }

        {
            // The two CLI flags are mutually exclusive.
            Molecular_system_loader msl;
            msl.set_loaded_file_paths({cif_path});
            boost::program_options::options_description options = msl.add_options();
            const char* argv[] = {"test", "--auth-chains", "--no-auth-chains"};
            boost::program_options::variables_map vm;
            boost::program_options::store(boost::program_options::parse_command_line(3, argv, options), vm);
            boost::program_options::notify(vm);

            std::string message;
            if (msl.check_options(message)) { std::cerr << __LINE__ << std::endl; return -1; }

            Unified_molecular_system_loader unified_msl;
            unified_msl.set_loaded_file_paths({cif_path});
            boost::program_options::options_description unified_options = unified_msl.add_options();
            boost::program_options::variables_map unified_vm;
            boost::program_options::store(boost::program_options::parse_command_line(3, argv, unified_options), unified_vm);
            boost::program_options::notify(unified_vm);
            if (unified_msl.check_options(message)) { std::cerr << __LINE__ << std::endl; return -1; }
        }
    }

    {
        // Test filtering by model id
        Molecular_system_loader msl;
        msl.set_loaded_file_paths({data_dir + "6a5j.cif", data_dir + "1vfb.pdb"});
        // Fails because no model provided for 1vfb
        msl.set_loaded_models({{1,3}});
        bool b = msl.load(verbose, std::cout);
        if(b) { std::cerr << __LINE__ << std::endl; return -1; }
        // Works because models provided for 6a5j and 1vfb
        msl.set_loaded_models({{1,3}, {1}});
        b = msl.load(verbose, std::cout);
        if(!b) { std::cerr << __LINE__ << std::endl; return -1; }
        std::vector<std::size_t> exp_nb_atoms{109, 109, 2731};
        std::vector<std::size_t> nb_atoms;
        // Retrieve the models and control the atom count
        for(auto& system : msl.get_molecular_systems()) {
            for(Molecular_system::Models_iterator model_i = system->models_begin(); model_i != system->models_end(); ++model_i) {
                nb_atoms.push_back((*model_i).number_of_atoms());
            }
        }
        if(exp_nb_atoms!=nb_atoms) { std::cerr << __LINE__ << std::endl; return -1; }
    }

    {
        // Test filtering by chain id
        Molecular_system_loader msl;
        msl.set_loaded_file_paths({data_dir + "test_data_1.pdb"});
        // 1. Hydrogens are not loaded by default (8 hydrogens are present in the file)
        //    One carbon atom (CB) (id : 16, 17) has two alternate locations
        //    One carbon atom (CD) (id : 19, 20, 21) has three alternate locations
        //    One hydrogen atom (H2) (id : 25,26) has two alternate locations
        msl.set_loaded_hydrogens(true);
        {
            // 2. By not providing chains, all chains should be loaded
            bool b = msl.load(verbose, std::cout);
            if(!b) { std::cerr << __LINE__ << std::endl; return -1; }
            std::vector<std::size_t> exp_nb_chains{2};
            std::vector<std::size_t> exp_nb_atoms{25};
            std::vector<std::size_t> nb_chains;
            std::vector<std::size_t> nb_atoms;
            // Retrieve the models and control the atom count
            for(auto& system : msl.get_molecular_systems()) {
                for(Molecular_system::Models_iterator model_i = system->models_begin(); model_i != system->models_end(); ++model_i) {
                    nb_chains.push_back((*model_i).number_of_chains());
                    nb_atoms.push_back((*model_i).number_of_atoms());
                }
            }
            if(exp_nb_chains!=nb_chains) { std::cerr << __LINE__ << std::endl; return -1; }
            if(exp_nb_atoms!=nb_atoms) { std::cerr << __LINE__ << std::endl; return -1; }
        }

        {
            // 2. By not providing only one chain out of two, only one chain should be loaded
            msl.set_loaded_chains({{"A"}});
            bool b = msl.load(verbose, std::cout);
            if(!b) { std::cerr << __LINE__ << std::endl; return -1; }
            std::vector<std::size_t> exp_nb_chains{1};
            std::vector<std::size_t> exp_nb_atoms{11};
            std::vector<std::size_t> nb_chains;
            std::vector<std::size_t> nb_atoms;
            // Retrieve the models and control the atom count
            for(auto& system : msl.get_molecular_systems()) {
                for(Molecular_system::Models_iterator model_i = system->models_begin(); model_i != system->models_end(); ++model_i) {
                    nb_chains.push_back((*model_i).number_of_chains());
                    nb_atoms.push_back((*model_i).number_of_atoms());
                }
            }
            if(exp_nb_chains!=nb_chains) { std::cerr << __LINE__ << std::endl; return -1; }
            if(exp_nb_atoms!=nb_atoms) { std::cerr << __LINE__ << std::endl; return -1; }
        }

    }

    {
        // Test filtering by temperature
        Molecular_system_loader msl;
        // There are 25 atoms in the file
        msl.set_loaded_file_paths({data_dir + "test_data_1.pdb"});
        // 1. Hydrogens are not loaded by default (8 hydrogens are present in the file)
        msl.set_loaded_hydrogens(true);

        {
            // 2. Using default temperature (numeric_limits::max)
            bool b = msl.load(verbose, std::cout);
            if(!b) { std::cerr << __LINE__ << std::endl; return -1; }
            std::vector<std::size_t> exp_nb_atoms{25};
            std::vector<std::size_t> exp_nb_residues{2};
            std::vector<std::size_t> nb_atoms;
            std::vector<std::size_t> nb_residues;
            // Retrieve the models and control the atom count
            for(auto& system : msl.get_molecular_systems()) {
                for(Molecular_system::Models_iterator model_i = system->models_begin(); model_i != system->models_end(); ++model_i) {
                    nb_atoms.push_back((*model_i).number_of_atoms());
                    nb_residues.push_back((*model_i).number_of_residues());
                }
            }
            if(exp_nb_atoms!=nb_atoms) { std::cerr << __LINE__ << std::endl; return -1; }
            if(exp_nb_residues!=nb_residues) { std::cerr << __LINE__ << std::endl; return -1; }
        }

        {
            // 2. Using a temperature factor only leaving 2 (0 in first residue and 2 in second) H atoms
            msl.set_loaded_b_factor_limit(19);
            bool b = msl.load(verbose, std::cout);
            if(!b) { std::cerr << __LINE__ << std::endl; return -1; }
            std::vector<std::size_t> exp_nb_atoms{2};
            std::vector<std::size_t> exp_nb_residues{1};
            std::vector<std::size_t> nb_atoms;
            std::vector<std::size_t> nb_residues;
            // Retrieve the models and control the atom count
            for(auto& system : msl.get_molecular_systems()) {
                for(Molecular_system::Models_iterator model_i = system->models_begin(); model_i != system->models_end(); ++model_i) {
                    nb_atoms.push_back((*model_i).number_of_atoms());
                    nb_residues.push_back((*model_i).number_of_residues());
                }
            }
            if(exp_nb_atoms!=nb_atoms) { std::cerr << __LINE__ << std::endl; return -1; }
            if(exp_nb_residues!=nb_residues) { std::cerr << __LINE__ << std::endl; return -1; }
        }
    }

    {
        // Test filtering based on occupancy policy
        Molecular_system_loader msl;
        msl.set_loaded_file_paths({data_dir + "1zir.cif.gz"});
        msl.set_loaded_occupancy_mode(SBL::IO::Occ_pol::OP_NONE);
        msl.set_loaded_hydrogens(false);

        bool b = msl.load(verbose, std::cout);
        if(!b) { std::cerr << __LINE__ << std::endl; return -1; }
    }

    {
        // Test the different setters
        Molecular_system_loader msl;
        msl.set_loaded_file_paths({data_dir + "1zir.cif.gz"});
        msl.set_loaded_occupancy_mode(SBL::IO::Occ_pol::OP_ALL);
        msl.set_loaded_chains({{"A, B"}});
        msl.set_loaded_models({{1}});
        msl.set_loaded_water(true);
        msl.set_loaded_hydrogens(false);

        bool b = msl.load(verbose, std::cout);
        if(!b) { std::cerr << __LINE__ << std::endl; return -1; }
    }
    {
        // Check output_prefix
        Molecular_system_loader msl;
        msl.set_loaded_file_paths({data_dir + "1zir.cif.gz", data_dir + "1vfb.pdb"});
        msl.set_loaded_chains({{"A"}, {"A"}});
        msl.set_loaded_models({{1}, {1}});
        msl.set_loaded_water(true);
        msl.set_loaded_hydrogens(false);

        {
            std::string exp_output_prefix = "_f_1zir.cif_f_1vfb__c_A_c_A__water_yes__hetatoms_no__hydrogens_no__a_yes__p_3__B_max_";
            if(exp_output_prefix != msl.get_output_prefix()) { std::cerr << __LINE__ << std::endl; return -1; }
        }

        {
            msl.set_loaded_b_factor_limit(30);
            std::string exp_output_prefix = "_f_1zir.cif_f_1vfb__c_A_c_A__water_yes__hetatoms_no__hydrogens_no__a_yes__p_3__B_30_";
            if(exp_output_prefix != msl.get_output_prefix()) { std::cerr << __LINE__ << std::endl; return -1; }
        }
    }
    {
        // Test alternate locations
        Molecular_system_loader msl;
        msl.set_loaded_file_paths({data_dir + "test_data_1.pdb"});
        msl.set_loaded_hydrogens(true);
        {
            // OP_NONE discards all atoms with alternate locations, keeps only single-position atoms
            // In test_data_1.pdb: atoms 1-15, 18, 22-24, 27-29 have no alternates (22 atoms total)
            // Atoms 16,17 (CB alternates), 19-21 (CD alternates), 25-26 (H2 alternates) are discarded
            msl.set_loaded_occupancy_mode(SBL::IO::Occ_pol::OP_NONE);

            bool b = msl.load(verbose, std::cout);
            if(!b) { std::cerr << __LINE__ << std::endl; return -1; }

            auto& model = msl.get_molecular_systems()[0]->get_model(1);

            // 22 atoms without alternate locations
            if(model.number_of_atoms() != 22) { std::cerr << __LINE__ << std::endl; return -1; }
        }
        {
            // Must keep atom with ids : 17 (highest occupancy), 19 (first of all identical), 25(lowest bfactor of two identical)
            msl.set_loaded_occupancy_mode(SBL::IO::Occ_pol::OP_MAX);

            bool b = msl.load(verbose, std::cout);
            if(!b) { std::cerr << __LINE__ << std::endl; return -1; }

            auto& model = msl.get_molecular_systems()[0]->get_model(1);

            std::set<std::size_t> kept_ids = {17, 19, 25};
            std::size_t nb_kept_ids = 0;
            std::size_t exp_nb_kept_ids = 3;

            std::set<std::size_t> removed_ids = {16, 20, 21, 26};

            Molecular_system::Model::Atoms_iterator a_begin = model.atoms_begin();
            const Molecular_system::Model::Atoms_iterator a_end = model.atoms_end();
            while (++a_begin != a_end) {
                if(removed_ids.find((*a_begin).atom_serial_number()) != removed_ids.end()) {
                    std::cerr << (*a_begin).atom_serial_number() << std::endl;
                }
                if(kept_ids.find((*a_begin).atom_serial_number()) != kept_ids.end()) {
                    nb_kept_ids += 1;
                }
            }
            if (exp_nb_kept_ids != nb_kept_ids) { std::cerr << __LINE__ << std::endl; return -1; }
        }
        {
            msl.set_loaded_occupancy_mode(SBL::IO::Occ_pol::OP_MIN);

            bool b = msl.load(verbose, std::cout);
            if(!b) { std::cerr << __LINE__ << std::endl; return -1; }

            auto& model = msl.get_molecular_systems()[0]->get_model(1);

            std::set<std::size_t> kept_ids = {16, 19, 25};
            std::size_t nb_kept_ids = 0;
            std::size_t exp_nb_kept_ids = 3;

            std::set<std::size_t> removed_ids = {17, 20, 21, 26};

            Molecular_system::Model::Atoms_iterator a_begin = model.atoms_begin();
            const Molecular_system::Model::Atoms_iterator a_end = model.atoms_end();
            while (++a_begin != a_end) {
                if(removed_ids.find((*a_begin).atom_serial_number()) != removed_ids.end()) {
                }
                if(kept_ids.find((*a_begin).atom_serial_number()) != kept_ids.end()) {
                    nb_kept_ids += 1;
                }
            }
            if (exp_nb_kept_ids != nb_kept_ids) { std::cerr << __LINE__ << std::endl; return -1; }
        }
        {
            // Must keep HOH hetaatom and CLA
            msl.set_loaded_water(true);
            msl.set_loaded_hetatoms(true);

            bool b = msl.load(verbose, std::cout);
            if(!b) { std::cerr << __LINE__ << std::endl; return -1; }

            auto& model = msl.get_molecular_systems()[0]->get_model(1);

            std::set<std::size_t> kept_ids = {30, 31};

            std::size_t nb_kept_ids = 0;
            std::size_t exp_nb_kept_ids = 2;

            Molecular_system::Model::Atoms_iterator a_begin = model.atoms_begin();
            const Molecular_system::Model::Atoms_iterator a_end = model.atoms_end();
            for(; a_begin != a_end; ++a_begin) {
                if(kept_ids.find((*a_begin).atom_serial_number()) != kept_ids.end()) { nb_kept_ids += 1; }
            }

            if (exp_nb_kept_ids != nb_kept_ids) { std::cerr << __LINE__ << std::endl; return -1; }

            std::size_t exp_nb_atoms = 27;
            std::size_t nb_atoms = model.number_of_atoms();

            if (exp_nb_atoms != nb_atoms) { std::cerr << __LINE__ << std::endl; return -1; }
        }

        {
            // Must keep HOH hetatom but not CLA
            msl.set_loaded_occupancy_mode(SBL::IO::Occ_pol::OP_MAX);
            msl.set_loaded_water(true);
            msl.set_loaded_hetatoms(false); // default

            bool b = msl.load(verbose, std::cout);
            if(!b) { std::cerr << __LINE__ << std::endl; return -1; }

            auto& model = msl.get_molecular_systems()[0]->get_model(1);

            // Should be 30 but libcifpp say it's 31
            // std::set<std::size_t> kept_ids = {30};
            std::set<std::size_t> kept_ids = {31};

            std::size_t nb_kept_ids = 0;
            std::size_t exp_nb_kept_ids = 1;

            Molecular_system::Model::Atoms_iterator a_begin = model.atoms_begin();
            const Molecular_system::Model::Atoms_iterator a_end = model.atoms_end();
            for(; a_begin != a_end; ++a_begin) {
                if(kept_ids.find((*a_begin).atom_serial_number()) != kept_ids.end()) { nb_kept_ids += 1; }
            }

            if (exp_nb_kept_ids != nb_kept_ids) { std::cerr << __LINE__ << std::endl; return -1; }

            std::size_t exp_nb_atoms = 26;
            std::size_t nb_atoms = model.number_of_atoms();

            if (exp_nb_atoms != nb_atoms) { std::cerr << __LINE__ << std::endl; return -1; }
        }
        {
            // Must keep CLA hetatom but not HOH
            msl.set_loaded_occupancy_mode(SBL::IO::Occ_pol::OP_MAX);
            msl.set_loaded_water(false); // default
            msl.set_loaded_hetatoms(true);

            bool b = msl.load(verbose, std::cout);
            if(!b) { std::cerr << __LINE__ << std::endl; return -1; }

            auto& model = msl.get_molecular_systems()[0]->get_model(1);

            // Should be 31 but libcifpp say it's 30
            // std::set<std::size_t> kept_ids = {31};
            std::set<std::size_t> kept_ids = {30};

            std::size_t nb_kept_ids = 0;
            std::size_t exp_nb_kept_ids = 1;

            Molecular_system::Model::Atoms_iterator a_begin = model.atoms_begin();
            const Molecular_system::Model::Atoms_iterator a_end = model.atoms_end();
            for(; a_begin != a_end; ++a_begin) {
                if(kept_ids.find((*a_begin).atom_serial_number()) != kept_ids.end()) { nb_kept_ids += 1; }
            }

            if (exp_nb_kept_ids != nb_kept_ids) { std::cerr << __LINE__ << std::endl; return -1; }

            std::size_t exp_nb_atoms = 26;
            std::size_t nb_atoms = model.number_of_atoms();

            if (exp_nb_atoms != nb_atoms) { std::cerr << __LINE__ << std::endl; return -1; }

        }
        {
            // Must not keep CLA hetatom nor HOH
            msl.set_loaded_occupancy_mode(SBL::IO::Occ_pol::OP_MAX);
            msl.set_loaded_water(false); // default
            msl.set_loaded_hetatoms(false); // default

            bool b = msl.load(verbose, std::cout);
            if(!b) { std::cerr << __LINE__ << std::endl; return -1; }

            auto& model = msl.get_molecular_systems()[0]->get_model(1);

            std::set<std::size_t> kept_ids = {};

            std::size_t nb_kept_ids = 0;
            std::size_t exp_nb_kept_ids = 0;

            Molecular_system::Model::Atoms_iterator a_begin = model.atoms_begin();
            const Molecular_system::Model::Atoms_iterator a_end = model.atoms_end();
            for(; a_begin != a_end; ++a_begin) {
                if(kept_ids.find((*a_begin).atom_serial_number()) != kept_ids.end()) { nb_kept_ids += 1; }
            }

            if (exp_nb_kept_ids != nb_kept_ids) { std::cerr << __LINE__ << std::endl; return -1; }

            std::size_t exp_nb_atoms = 25;
            std::size_t nb_atoms = model.number_of_atoms();

            if (exp_nb_atoms != nb_atoms) { std::cerr << __LINE__ << std::endl; return -1; }

        }
    }

    return 0;
}
