// The biomols builder, which handles both proteins and NA
#include <SBL/CSB/Molecular_covalent_structure_builder_biomolecules.hpp>
// The loader parameterized by the builder
#include <SBL/IO/Molecular_covalent_structure_loader.hpp>

#include <boost/graph/graphviz.hpp>
#include <fstream>

typedef SBL::IO::T_Molecular_covalent_structure_loader<SBL::CSB::Default_molecular_covalent_structure_builder> Molecular_covalent_structure_loader;
//typedef SBL::IO::T_Molecular_covalent_structure_loader<SBL::CSB::Default_molecular_covalent_structure_builder> Molecular_covalent_structure_loader;
unsigned verbose = 3;

int test_ala5(std::string data_dir)  {
    // Test opening a simple and repetitive pdb file with very small header

    std::string sysname = "ala5";

    Molecular_covalent_structure_loader mcsl;
    mcsl.set_loaded_file_paths({data_dir + sysname + ".pdb"});
    mcsl.set_loaded_hydrogens(true);
    mcsl.set_loaded_water(true);
    mcsl.set_coarse_level(0);

    bool b = mcsl.load(verbose, std::cout);

    if(!b) { std::cerr << "Exiting at source file line " << __LINE__  << std::endl; return -1; }

    if (mcsl.get_molecular_covalent_structures().size() != 1) { return -1;}

    auto& mcs = mcsl.get_molecular_covalent_structures()[0];

    std::size_t exp_nb_connected_components =1;        std::vector<Molecular_covalent_structure_loader::Molecular_covalent_structure_builder::Molecular_covalent_structure::Particle_rep> ps;
    mcs.get_molecules(std::back_inserter(ps));
    std::size_t nb_connected_components = ps.size();

    std::ofstream fout;
    fout.open(sysname + ".dot");
    mcs.print(fout);
    fout.close();

    if (nb_connected_components != exp_nb_connected_components) { std::cerr << "Exiting at source file line " << __LINE__  << std::endl; return -1; }
    return 1;
    /*
    typename Molecular_covalent_structure_loader::Molecular_covalent_structure_builder::Molecular_covalent_structure mcs_X;
    mcs.get_chain('X', mcs_X);
    std::size_t exp_nb_embedded_particles_X = 53;
    std::size_t nb_embedded_particles_X = mcs_X.get_number_of_embedded_particles();

    //We do not check embedded particles since terminal H not handled, see
    //   "Atom name/serail number not handled " in Molecular_covalent_structure_loader.hpp
    if (nb_embedded_particles_X != exp_nb_embedded_particles_X) { 
      std::cerr << nb_embedded_particles_X << " " << exp_nb_embedded_particles_X << "\n";
      std::cerr << "Exiting at source file line " << __LINE__  << std::endl; return -1; 
    }
    */
  }

int test_1vfb(std::string data_dir)
  {

	std::cout << "\nHO HO HO start! test_Molecular_covalent_structure_loader.cpp instantiates mscl \n" << std::endl;

    Molecular_covalent_structure_loader mcsl;
    mcsl.set_loaded_file_paths({data_dir + "1vfb.cif.gz"});
    mcsl.set_loaded_hydrogens(true);
    mcsl.set_loaded_water(false);
    mcsl.set_coarse_level(0);
    {
 
      std::cerr << "opening " + data_dir + "1vfb.cif.gz" << std::endl;

      bool b = mcsl.load(verbose, std::cout);

      if (!b) { return -1; }

      auto& mcs = mcsl.get_molecular_covalent_structures()[0];

      std::size_t exp_nb_connected_components = 3;
      std::vector<Molecular_covalent_structure_loader::Molecular_covalent_structure_builder::Molecular_covalent_structure::Particle_rep> ps;
      mcs.get_molecules(std::back_inserter(ps));
      std::size_t nb_connected_components = ps.size();

      if (nb_connected_components != exp_nb_connected_components) { std::cerr << "Exiting at source file line " << __LINE__  << std::endl; return -1; }

      typename Molecular_covalent_structure_loader::Molecular_covalent_structure_builder::Molecular_covalent_structure mcs_A;
      mcs.get_chain('A', mcs_A);
      std::size_t exp_nb_embedded_particles_A = 1020;
      std::size_t nb_embedded_particles_A = mcs_A.get_number_of_embedded_particles();
      if (nb_embedded_particles_A != exp_nb_embedded_particles_A) { 
      std::cerr << "Mismatch num particles embedded and expected in chain A " << nb_embedded_particles_A << " " << exp_nb_embedded_particles_A << "\n";
      std::cerr << "Exiting at source file line " << __LINE__  << std::endl; return -1; }

      typename Molecular_covalent_structure_loader::Molecular_covalent_structure_builder::Molecular_covalent_structure mcs_B;
      mcs.get_chain('B', mcs_B);
      std::size_t exp_nb_embedded_particles_B = 1123;
      std::size_t nb_embedded_particles_B = mcs_B.get_number_of_embedded_particles();
      if (nb_embedded_particles_B != exp_nb_embedded_particles_B) { 
      std::cerr << "Mismatch num particles embedded and expected in chain B " << nb_embedded_particles_B << " " << exp_nb_embedded_particles_B << "\n";
      std::cerr << "Exiting at source file line " << __LINE__  << std::endl; return -1; }

      typename Molecular_covalent_structure_loader::Molecular_covalent_structure_builder::Molecular_covalent_structure mcs_C;
      mcs.get_chain('C', mcs_C);
      std::size_t exp_nb_embedded_particles_C = 1265;
      std::size_t nb_embedded_particles_C = mcs_C.get_number_of_embedded_particles();
      if (nb_embedded_particles_C != exp_nb_embedded_particles_C) { 
      std::cerr <<  "Mismatch num particles embedded and expected in chain C " << nb_embedded_particles_C << " " << exp_nb_embedded_particles_C << "\n";
      std::cerr << "Exiting at source file line " << __LINE__  << std::endl; return -1; }

      std::size_t nb_embedded_particles = mcs.get_number_of_embedded_particles();
      std::size_t exp_nb_embedded_particles = nb_embedded_particles_A + nb_embedded_particles_B + nb_embedded_particles_C;
      if (nb_embedded_particles != exp_nb_embedded_particles) { std::cerr << "Exiting at source file line " << __LINE__  << std::endl; return -1; }

      auto n = typename Molecular_covalent_structure_loader::Molecular_covalent_structure_builder::Molecular_covalent_structure::Particle_info_traits::Finder()(mcs, 'B', 99, "N");

      if (n.first == false) { std::cerr << "Exiting at source file line " << __LINE__  << std::endl; return -1; }
    }

    {
      // Check whether water molecules are added as additional components to the Molecular_covaelent_structure
      // To load water molecules, loaded_hetatoms must be set to true
      // There are 48 water molecules, therefore 48 + 3(chain A,B,C) = 51 connected components are expected
      mcsl.set_loaded_water(true);
      mcsl.set_loaded_hetatoms(true);

      bool b = mcsl.load(verbose, std::cout);

      if (!b) { return -1; }

      auto& mcs = mcsl.get_molecular_covalent_structures()[0];

      std::size_t exp_nb_connected_components = 51;        std::vector<Molecular_covalent_structure_loader::Molecular_covalent_structure_builder::Molecular_covalent_structure::Particle_rep> ps;
      mcs.get_molecules(std::back_inserter(ps));
      std::size_t nb_connected_components = ps.size();

      if (nb_connected_components != exp_nb_connected_components) { std::cerr << "Exiting at source file line " << __LINE__  << std::endl; return -1; }
    }
    return 1;
  }


int test_data2(std::string data_dir)
  {
    // In this toy example, 4 particles are redudants under the default occupancy policy, leading to 32 particle to embeded
    // Also, the proline is the last residue but does not have the attributes of a last residue, namely no OXT, and nitrogen has no hydrogen attached
    // Moreover, the file was built mixing aminoacids from different proteins, in such a way that the ASP and PRO are not one after the other but geometrically distant from one another.
    // It is an interesting case on that regard, since the seqnum (residue numbering originally from the pdb) indicate a possible deletion, and seqid (residue numbering ignoring insertions) is absent.
    // The reconstruction of seqid by the libcifpp loader is ignorant of geometry, and therefore assumes a deletion leading to seqids of : 1 and 2
    // Ultimately, the aminoacids ids are not contiguous requiring to allow for incomplete chains to build a molecular covalent structure
    Molecular_covalent_structure_loader mcsl;
    mcsl.set_loaded_file_paths({data_dir + "test_data_2.pdb"});
    mcsl.set_loaded_hydrogens(true);
    mcsl.set_loaded_water(false);
    mcsl.set_coarse_level(0);

    {
      // In this case, set_allow_incomplete_chains defaults to false.
      // The Molecular_covalent_structure cannot be built
      bool b = mcsl.load(verbose, std::cout);

      if (!b) { return -1; }

      std::size_t exp_nb_molecular_covalent_structures = 0;
      std::size_t nb_molecular_covalent_structures = mcsl.get_molecular_covalent_structures().size();
      if (nb_molecular_covalent_structures != exp_nb_molecular_covalent_structures) { std::cerr << "Exiting at source file line " << __LINE__  << std::endl; return -1; }
    }

    {
      // In this case, set_allow_incomplete_chains is manually set to false..
      // Despite a missing aminoacid (according to the residues sequence numbers (1->3)), the Molecular_covalent_structure will be built, but there won't be any connection between those. Leading to an additional connected component in the Molecular_covalent_structure.
      mcsl.set_allow_incomplete_chains(true);

      bool b = mcsl.load(verbose, std::cout);

      if (!b) { return -1; }

      std::size_t exp_nb_molecular_covalent_structures = 1;
      std::size_t nb_molecular_covalent_structures = mcsl.get_molecular_covalent_structures().size();

      if (nb_molecular_covalent_structures != exp_nb_molecular_covalent_structures) { std::cerr << "Exiting at source file line " << __LINE__  << std::endl; return -1; }

      auto& mcs = mcsl.get_molecular_covalent_structures()[0];

      std::size_t exp_nb_connected_components = 3;
      std::vector<Molecular_covalent_structure_loader::Molecular_covalent_structure_builder::Molecular_covalent_structure::Particle_rep> ps;
      mcs.get_molecules(std::back_inserter(ps));
      std::size_t nb_connected_components = ps.size();

      if (nb_connected_components != exp_nb_connected_components) { std::cerr << "Exiting at source file line " << __LINE__  << std::endl; return -1; }

      // The PRO presents 17 bonds
      // The GLN presents 19 bonds
      // The ASP presents 16 bonds
      // The first chain (ASP-PRO) counts 17 + 16 - 2 (covalent bond between residues), i.e. 31 bonds
      // The second chain count 19 bonds
      // Last residues are constructed with OXT by default, leading to ignoring the bond between the oxygen and hydrogen on the terminal C. Removing 2 from the previous count.
      // Finally, one bond is to remove because ASP and PRO are not connected
      // TODO : Strickly speaking, it is not clear that removing a single bond is the correct way to procede, it could be expected that the OH group was reconstructed and the NH2 aswell.
      // Leading to a total of 47 bonds.
      std::size_t exp_nb_bonds = 47;
      std::size_t nb_bonds = mcs.get_number_of_bonds();

      if (nb_bonds != exp_nb_bonds) { std::cerr << "Exiting at source file line " << __LINE__  << std::endl; return -1; }
    }
    return 1;
  }

int  test_1bbi(std::string data_dir)
  {
    // 1bbi (altered: see below) contains residues with cycles and disulfide bridges
    // 1 HIS (x1), 5 PRO (x1), 2 PHE (x1), 2 TYR (x1) and 0 TRP (x2), leading to 10 cycles
    // For a total of 1037 connected particles, without cycles, one can expect 1036 bonds
    // Actually, there are variation in number of bonds because of cycles, cycles in AA (10) and created by disulfide bridges (total of (-1x8) : (+1x8) for new bonds and (-2x8) for previous bonds to hydrogens) = 1036 + 10 + (8 - 16) = 1046 - 8 = 1038 bonds
    // One such SSBOND (no 7 of original file) is clearly a mistake of reporting, the distance is too large for such a bond to occur, and forcefully connect serveral SS bonds together. It was manually removed from the file.
    // Another bond (no 8 of originial file) was removed so that it could be unveiled by the additional search.
    Molecular_covalent_structure_loader mcsl;
    mcsl.set_loaded_file_paths({data_dir + "1bbi.pdb"});
    mcsl.set_loaded_hydrogens(true);
    mcsl.set_loaded_water(false);
    mcsl.set_coarse_level(0);
    {
      // In this first case no geometrical search is realized (allowing to indentify the 7 ssbonds declared in the file)
      // A total of 1038 + 2 = 1040 bonds should be identified
      bool b = mcsl.load(verbose, std::cout);

      if (!b) { return -1; }

      auto& mcs = mcsl.get_molecular_covalent_structures()[0];

      std::size_t exp_nb_connected_components = 1; std::vector<Molecular_covalent_structure_loader::Molecular_covalent_structure_builder::Molecular_covalent_structure::Particle_rep> ps;
      mcs.get_molecules(std::back_inserter(ps));
      std::size_t nb_connected_components = ps.size();

      if (nb_connected_components != exp_nb_connected_components) { std::cerr << "Exiting at source file line " << __LINE__  << std::endl; return -1; }

      std::size_t exp_nb_bonds = 1040;
      std::size_t nb_bonds = mcs.get_number_of_bonds();

      if (nb_bonds != exp_nb_bonds) { std::cerr << "Exiting at source file line " << __LINE__  << std::endl; return -1; }
    }
    {
      // In this second case, a geometrical search is achieved to retrieve the seventh SS bond.
      // All 7 bonds can be found by geometrical search, 6 being redudant with those present in the file. Therefore, 1 additional bond should be identified, leading to an expected number of bonds at 1039.
      mcsl.set_ss_bond_search(true);

      bool b = mcsl.load(verbose, std::cout);

      if (!b) { return -1; }

      auto& mcs = mcsl.get_molecular_covalent_structures()[0];

      std::size_t exp_nb_connected_components = 1; std::vector<Molecular_covalent_structure_loader::Molecular_covalent_structure_builder::Molecular_covalent_structure::Particle_rep> ps;
      mcs.get_molecules(std::back_inserter(ps));
      std::size_t nb_connected_components = ps.size();

      if (nb_connected_components != exp_nb_connected_components) { std::cerr << "Exiting at source file line " << __LINE__  << std::endl; return -1; }

      std::size_t exp_nb_bonds = 1039;
      std::size_t nb_bonds = mcs.get_number_of_bonds();

      if (nb_bonds != exp_nb_bonds) { std::cerr << "Exiting at source file line " << __LINE__  << std::endl; return -1; }
    }
    return 1;
  }

 
int test_2wfu(std::string data_dir)
  {
    // 2wfu has two chains (A and B), and 3 disulfide bridges (2 between A and B, and 1 in A)

    Molecular_covalent_structure_loader mcsl;
    mcsl.set_loaded_file_paths({data_dir + "2wfu.cif.gz"});
    mcsl.set_loaded_hydrogens(true);
    mcsl.set_loaded_water(false);
    mcsl.set_coarse_level(0);
    {
      bool b = mcsl.load(verbose, std::cout);

      if (!b) { return -1; }


	  std::cout << "\nHO HO HO test_xx.cpp mscl -> mcsl.get_molecular_covalent_structures \n" << std::endl;

      auto& mcs = mcsl.get_molecular_covalent_structures()[0];

      typename Molecular_covalent_structure_loader::Molecular_covalent_structure_builder::Molecular_covalent_structure mcs_A;
      mcs.get_chain('A', mcs_A);
      unsigned nb_particles_A = mcs_A.get_number_of_particles();
      unsigned nb_bonds_A = mcs_A.get_number_of_bonds();

      typename Molecular_covalent_structure_loader::Molecular_covalent_structure_builder::Molecular_covalent_structure mcs_B;
      mcs.get_chain('B', mcs_B);
      unsigned nb_particles_B = mcs_B.get_number_of_particles();
      unsigned nb_bonds_B = mcs_B.get_number_of_bonds();

      std::size_t exp_nb_particles = mcs.get_number_of_particles();
      std::size_t nb_particles = nb_particles_A + nb_particles_B;
      if (nb_particles != exp_nb_particles) { std::cerr << "Exiting at source file line " << __LINE__  << std::endl; return -1; }

      // The sum of number of bonds is supposed to be lower than the total number of bonds by the number of disulfide bonds connecting the chains A and B (2 for 2fwu)
      std::size_t exp_nb_bonds = mcs.get_number_of_bonds() - 2;
      std::size_t nb_bonds = nb_bonds_A + nb_bonds_B;
      if (nb_bonds != exp_nb_bonds) { std::cerr << "Exiting at source file line " << __LINE__  << std::endl; return -1; }

      unsigned nb_embedded_particles_mcs_A = mcs_A.get_number_of_embedded_particles();
      std::size_t exp_nb_embedded_particles_mcs_A = 161;
      if (nb_embedded_particles_mcs_A != exp_nb_embedded_particles_mcs_A) { std::cerr << "Exiting at source file line " << __LINE__  << std::endl; return -1; }

      unsigned nb_embedded_particles_mcs_B = mcs_B.get_number_of_embedded_particles();
      std::size_t exp_nb_embedded_particles_mcs_B = 173;
      if (nb_embedded_particles_mcs_B != exp_nb_embedded_particles_mcs_B) { std::cerr << "Exiting at source file line " << __LINE__  << std::endl; return -1; }
    }
    return 1;
  }


int test_bmrb_rna(std::string data_dir)
  {
    // CHR feb2024 test file derived from 5i9f containing just nucleic acid strand

    std::cout << "\n==> test_Molecular_covalent_structure_loader.cpp instantiates mscl \n" << std::endl;

    std::string sysname = "bmrb_rna";

    Molecular_covalent_structure_loader mcsl;
    std::cout << data_dir << sysname << ".pdb" << std::endl;
    mcsl.set_loaded_file_paths({data_dir + sysname + ".pdb"});
    mcsl.set_loaded_hydrogens(true);
    mcsl.set_loaded_water(false);
    mcsl.set_coarse_level(0);
    {
 
      std::cerr << "opening " << data_dir << sysname << ".pdb" << std::endl;

      bool b = mcsl.load(verbose, std::cout);

      if (!b) { return -1; }

      auto& mcs = mcsl.get_molecular_covalent_structures()[0];

      typename Molecular_covalent_structure_loader::Molecular_covalent_structure_builder::Molecular_covalent_structure mcsc;
      mcs.get_chain('N', mcsc);
      int nb_particles_F = mcsc.get_number_of_particles();
      int nb_bonds_F = mcsc.get_number_of_bonds();

      // CHR
      std::cerr << "nb particles " << nb_particles_F << std::endl;

      auto g0 = &mcsc.get_graph();
      std::cout << &g0 << std::endl;

      //mcsc.print(std::cout);
      std::ofstream fout;
      fout.open(sysname + ".dot");
      mcsc.print(fout);
      fout.close();

    }
    return 1;
  }


int test_bmrb_dna(std::string data_dir)
  {
    // CHR feb2024 test file derived from 5i9f containing just nucleic acid strand

    std::cout << "\n==> test_Molecular_covalent_structure_loader.cpp instantiates mscl \n" << std::endl;

    std::string sysname = "bmrb_dna";

    Molecular_covalent_structure_loader mcsl;
    std::cout << data_dir << sysname << ".pdb" << std::endl;
    mcsl.set_loaded_file_paths({data_dir + sysname + ".pdb"});
    mcsl.set_loaded_hydrogens(true);
    mcsl.set_loaded_water(false);
    mcsl.set_coarse_level(0);
    {

      std::cerr << "opening " << data_dir << sysname << ".pdb" << std::endl;

      bool b = mcsl.load(verbose, std::cout);

      if (!b) { return -1; }

      auto& mcs = mcsl.get_molecular_covalent_structures()[0];

      typename Molecular_covalent_structure_loader::Molecular_covalent_structure_builder::Molecular_covalent_structure mcsc;
      mcs.get_chain('N', mcsc);
      int nb_particles_F = mcsc.get_number_of_particles();
      int nb_bonds_F = mcsc.get_number_of_bonds();

      // CHR
      std::cerr << "nb particles " << nb_particles_F << std::endl;

      auto g0 = &mcsc.get_graph();
      std::cout << &g0 << std::endl;

      //mcsc.print(std::cout);
      std::ofstream fout;
      fout.open(sysname + ".dot");
      mcsc.print(fout);
      fout.close();

    }
    return 1;
  }


int test_5i9f_rna(std::string data_dir)
  {
    // CHR feb2024 test file derived from 5i9f containing just nucleic acid strand

    std::cout << "\n==> test_Molecular_covalent_structure_loader.cpp instantiates mscl \n" << std::endl;

    std::string sysname = "5i9f_rna";

    Molecular_covalent_structure_loader mcsl;
    mcsl.set_loaded_file_paths({data_dir + sysname + ".pdb"});
    mcsl.set_loaded_hydrogens(true);
    mcsl.set_loaded_water(false);
    mcsl.set_coarse_level(0);
    {
 
      std::cerr << "opening " + data_dir + sysname + ".pdb" << std::endl;

      bool b = mcsl.load(verbose, std::cout);

      if (!b) { return -1; }

      auto& mcs = mcsl.get_molecular_covalent_structures()[0];

      typename Molecular_covalent_structure_loader::Molecular_covalent_structure_builder::Molecular_covalent_structure mcs_F;
      mcs.get_chain('F', mcs_F);
      int nb_particles_F = mcs_F.get_number_of_particles();
      int nb_bonds_F = mcs_F.get_number_of_bonds();

      std::cerr << "nb particles " << nb_particles_F << std::endl;

      auto g0 = &mcs_F.get_graph();
      std::cout << &g0 << std::endl;

      // print to stdout
      //mcs_F.print(std::cout);
      std::ofstream fout;
      fout.open(sysname + ".dot");
      mcs_F.print(fout);
      fout.close();

    }
    return 1;
  }


// next
int main(int argc, char *argv[]) {

  if(argc != 2) {
    return -1;
  }

  std::string data_dir = argv[1];
  if (data_dir.back() != '/') 
        data_dir += '/';
  
  //test_ala5(data_dir);
  //test_1vfb(data_dir);
  //test_data2(data_dir);
  //test_1bbi(data_dir);
  //test_bmrb_rna(data_dir);
  //test_bmrb_dna(data_dir);
  test_5i9f_rna(data_dir);

  return 0;
}
