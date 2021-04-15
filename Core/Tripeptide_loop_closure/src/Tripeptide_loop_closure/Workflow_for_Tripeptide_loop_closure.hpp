#define CGAL_USE_MPFI
#define CMAKE_BUILD_TYPE Release
#include <CGAL/config.h>
#include <CGAL/Algebraic_kernel_d_1.h>
#include <CGAL/Gmpq.h>
#include <vector>
#include <CGAL/Gmpq.h>
#include <SBL/CSB/Tripeptide_loop_closure.hpp>
#include <fstream>
#include <string>
#include <limits>
#include <CGAL/CORE/Expr.h>
#include <CGAL/Gmpfr.h>
#include <SBL/Models/Conformation_traits_vector.hpp>
#include <SBL/GT/Point_cloud_rigid_registration_3.hpp>
#include <SBL/Modules/Module_based_workflow.hpp>
#include <CGAL/Gmpfi.h>
#include <iostream>
#include <sstream>
#include <iterator>
#include <algorithm>

//! [includes]
#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>
#include <SBL/CSB/Particle_info_for_proteins.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder_for_proteins.hpp>
#include <SBL/IO/Protein_representation_loader.hpp>
#include <SBL/CSB/Polypeptide_chain_representation.hpp>
#include <SBL/CSB/Protein_representation.hpp>
#include <boost/filesystem.hpp>
#include <boost/program_options.hpp>
//! [includes]
namespace boost_po = boost::program_options;
class WordDelimitedBydash : public std::string
{};
std::istream& operator>>(std::istream& is, WordDelimitedBydash& output)
{
   std::getline(is, output, '-');
   return is;
}
struct Traits
{
    //! [typedefs]
    typedef SBL::Models::T_Conformation_traits<std::vector<CGAL::Gmpfr> >    Conformation_traits;
    typedef Conformation_traits::Conformation            Conformation;
    typedef CGAL::Algebraic_kernel_d_1<CGAL::Gmpq> K;
    typedef SBL::CSB::T_Tripeptide_loop_closure<K> get_loop_solutions;
    typedef CGAL::Gmpfr NT;
    typedef CGAL::Point_3<CGAL::Cartesian<CGAL::Gmpfr>> Point;
    typedef CGAL::Point_3<CGAL::Cartesian<double>> Point_d;
    typedef CGAL::Vector_3<CGAL::Cartesian<CGAL::Gmpfr>> Vector;
    typedef CGAL::Vector_3<CGAL::Cartesian<double>> Vector_d;
    typedef SBL::GT::T_Point_cloud_rigid_registration_3<double> registration;
    typedef SBL::Models::T_Atom_with_hierarchical_info_traits<>                               Particle_traits;
    typedef Particle_traits::Molecular_system                                        Molecular_system;
    typedef SBL::CSB::T_Particle_info_for_proteins<Particle_traits>                           Particle_info;
    typedef SBL::CSB::T_Particle_info_traits<Particle_info>                                   Particle_info_traits;

    typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info>                           Covalent_structure;
    typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<Covalent_structure> Covalent_structure_builder;
    typedef SBL::CSB::T_Polypeptide_chain_representation <Particle_traits, Covalent_structure, Conformation>   Polypeptide_chain_representation;

    typedef SBL::CSB::T_Protein_representation<Polypeptide_chain_representation> Protein_representation;

    typedef SBL::IO::T_Protein_representation_loader
    <Protein_representation, Covalent_structure_builder>           Protein_representation_loader;
    typedef SBL::CSB::T_Tripeptide_loop_closure<K> get_polynomial;
    //! [typedefs]
    double signs(double a, double b)
     {
      if (b>=0.)
        return std::abs(a);
      else
        return std::abs(-a);
     }
    static double get_dihedral_angle(Vector_d u,Vector_d v,Vector_d w)
    {
        Vector_d uv,vw;
        double squared_cosine;
        uv=CGAL::cross_product(u,v);
        vw=CGAL::cross_product(v,w);
        squared_cosine=CGAL::sign(uv*vw)*std::pow(uv*vw,2)/((uv*uv)*(vw*vw));
        CGAL::Sign sign = CGAL::sign(squared_cosine);
        double double_angle_cosine = 2*CGAL::abs(squared_cosine) - 1;
        double angle = SBL::GT::Trigonometric_interval_kernel::Get_arc_cosinus()(double_angle_cosine)/2;
        if(sign == CGAL::NEGATIVE)
            angle = CGAL_PI - angle;
        double dummy= w.x()*(-u.y()*v.z()+v.y()*u.z())+w.y()*(-v.x()*u.z()+u.x()*v.z())+w.z()*(-u.x()*v.y()+v.x()*u.y());
        return -CGAL::sign(dummy)*angle;
    }
    static double get_bond_angle(Vector_d u,Vector_d v)
    {
        double sscosine,bangle;
        sscosine=u*v;
        sscosine=-CGAL::sign(sscosine)*sscosine*sscosine/((u*u)*(v*v));
        CGAL::Sign sign = CGAL::sign(sscosine);
        double double_angle_cosine = 2*CGAL::abs(sscosine) - 1;
        bangle = SBL::GT::Trigonometric_interval_kernel::Get_arc_cosinus()(double_angle_cosine)/2;
        if(sign == CGAL::NEGATIVE)
          bangle = pi_local - bangle;
        return bangle;
    }
    static CGAL::Gmpfr get_bond_angle(Vector u,Vector v)
    {
        CGAL::Gmpfr Pi,two,one;
        mpfr_const_pi(Pi.fr(),MPFR_RNDN);
        mpfr_set_str(two.fr(),"2",10,MPFR_RNDN);
        mpfr_set_str(one.fr(),"1",10,MPFR_RNDN);
        CGAL::Gmpfr sscosine,bangle;
        sscosine=u*v;
        sscosine=-CGAL::sign(sscosine)*sscosine*sscosine/((u*u)*(v*v));
        CGAL::Sign sign = CGAL::sign(sscosine);
        CGAL::Gmpfr double_angle_cosine = two*CGAL::abs(sscosine) - one;
        bangle = SBL::GT::Trigonometric_interval_kernel::Get_arc_cosinus()(double_angle_cosine)/2;
        if(sign == CGAL::NEGATIVE)
          bangle = Pi - bangle;
        return bangle;
    }




    static void set_coordinates_n(double r,double theta,double psi,Point_d P1,Point_d P2,Point_d P3,Point_d& P5)
    {

      double BClength = std::sqrt((P3-P2).squared_length());
      double ABlength = std::sqrt((P2-P1).squared_length());

      double D21 = -r*SBL::GT::Trigonometric_interval_kernel::Get_cosine()(-theta);
      double D22 = r*SBL::GT::Trigonometric_interval_kernel::Get_sinus()(theta)*SBL::GT::Trigonometric_interval_kernel::Get_cosine()(psi);
      double D23 = r*SBL::GT::Trigonometric_interval_kernel::Get_sinus()(theta)*SBL::GT::Trigonometric_interval_kernel::Get_sinus()(psi);


      double AB1 = (P2.x()-P1.x())/ABlength;
      double AB2 = (P2.y()-P1.y())/ABlength;
      double AB3 = (P2.z()-P1.z())/ABlength;
      double BC1 = (P3.x()-P2.x())/BClength;
      double BC2 = (P3.y()-P2.y())/BClength;
      double BC3 = (P3.z()-P2.z())/BClength;

      double N1 = AB2*BC3 - BC2*AB3;
      double N2 = BC1*AB3 - AB1*BC3;
      double N3 = AB1*BC2 - BC1*AB2;
      double DN = CGAL::sqrt(N1*N1 + N2*N2 + N3*N3);
      N1 /= DN; N2 /= DN; N3 /= DN;
      double M11 = BC1;
      double M21 = BC2;
      double M31 = BC3;
      double M12 = N2*BC3 - BC2*N3;
      double M22 = BC1*N3 - N1*BC3;
      double M32 = N1*BC2 - BC1*N2;
      double M13 = N1;
      double M23 = N2;
      double M33 = N3;
      double D1 = M11*D21 + M12*D22 + M13*D23;
      double D2 = M21*D21 + M22*D22 + M23*D23;
      double D3 = M31*D21 + M32*D22 + M33*D23;

      P5 =Point_d(P3.x()+D1,P3.y()+D2,P3.z()+D3);
    }
};
class Constraints_loader : public SBL::IO::Loader_base//Loads Constraints for tripeptide loop closure from pdb file
{
public:
  std::string pdb_file_path;
  std::string internalfilepath;
  bool data;
  bool internal;
  bool standard;
  std::string resids;
  char chainid;
  double precision;
  Traits::Protein_representation prot;
  Traits::NT bond_angles[7],bond_length[6],torsion_angles[2];
  std::vector<Traits::Point> P0;

  boost::program_options::options_description add_options(void)const
  {
    boost::program_options::options_description options("Constraints Loader");
    options.add_options()("filename,f", boost_po::value<boost::filesystem::path>(), "Input pdb file(must have .pdb suffix).")
    ("standard internals,s", boost::program_options::bool_switch()->default_value(false),  "Use standard internal values")
    ("internal values file,i", boost::program_options::value<boost::filesystem::path>(),  "specify internal values using a file")
    ("data internals", boost::program_options::bool_switch()->default_value(true),  "Use the internals found in data(all backbone atoms in the loop must be present in the file).")
    ("resids", boost::program_options::value<std::string>(), "resids(idn) concateneted with eventual insertion codes(cn) in the format id1c1-id2c2-id3c3")
    ("chainid", boost::program_options::value<char>(), "id of the chain in which the loop is found")
    ("precision factor,p", boost::program_options::value<double>(), "Allocated space to the mantissa is multiplied by this factor");
    return options;
  }
  bool load(unsigned verbose, std::ostream& out)
  {
      std::istringstream iss(resids);
      std::vector<std::string> resids((std::istream_iterator<WordDelimitedBydash>(iss)),std::istream_iterator<WordDelimitedBydash>());
      if(resids.size()!=3){
          std::cerr << resids.size() <<" provide 3 residue ids seperated by - (option -r)" << std::endl; return false;}

      //! [loading pdb]
      //Loads the covalent structure and the conformation from a PDB file.
      Traits::Protein_representation_loader loader;
      loader.add_input_pdb_file(pdb_file_path);
      loader.set_allow_incomplete_chains(true);
      loader.set_occupancy_factor(3);
      //loader.set_loaded_chains("C");
      bool b = loader.load(verbose, std::cout);
      if(!b)
        return false;
      prot = loader.get_protein(0);
      Traits::get_loop_solutions get_soltns;
      //! [loading]
      int buffer_res_index=0;
      bool missing_anchor=false;
      std::vector<Traits::Point> P0(9);
      //Alocate space for constraints
      Traits::NT bond_angles[7],bond_length[6],torsion_angles[2];
      //get Point coordinates
      for(Traits::Protein_representation::Polypeptide_chains_iterator it = prot.chains_begin(); it != prot.chains_end(); it++)
      {
          Traits::Polypeptide_chain_representation* P =& it->second;
          Traits::Covalent_structure S=P->get_covalent_structure();
          if(P->get_chain_id()==chainid)
          for(Traits::Covalent_structure::Particles_iterator i=S.particles_begin(); i != S.particles_end(); i++)
          {
              if(S.is_embedded(*i))
              {
                  std::string resid=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());
                  char ins=S.get_graph()[*i].atom->insertion_code();
                  if(ins!=' ')
                      resid+=ins;
                  while(resids[buffer_res_index]==resid && i != S.particles_end(false))
                  {
                      //CGAL::Gmpfr x,y,z;
                      if(S.get_graph()[*i].atom->atom_name()=="N")
                      {
                          P0[buffer_res_index*3]=Traits::Point(Traits::NT(S.get_graph()[*i].atom->x()),Traits::NT(S.get_graph()[*i].atom->y()),Traits::NT(S.get_graph()[*i].atom->z()));std::string resid=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());
                      }
                      else if(S.get_graph()[*i].atom->atom_name()=="CA")
                      {
                          P0[buffer_res_index*3+1]=Traits::Point(Traits::NT(S.get_graph()[*i].atom->x()),Traits::NT(S.get_graph()[*i].atom->y()),Traits::NT(S.get_graph()[*i].atom->z()));std::string resid=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());
                      }
                      else if(S.get_graph()[*i].atom->atom_name()=="C")
                      {
                          P0[buffer_res_index*3+2]=Traits::Point(Traits::NT(S.get_graph()[*i].atom->x()),Traits::NT(S.get_graph()[*i].atom->y()),Traits::NT(S.get_graph()[*i].atom->z()));std::string resid=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());
                      }

                      i++;
                      if(i != S.particles_end(false) && S.is_embedded(*i))
                      {
                          std::string buffer=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());
                          ins=S.get_graph()[*i].atom->insertion_code();
                          if(ins!=' ')
                              buffer+=ins;
                          if(resid!=buffer)
                          {
                              resid=buffer;
                              buffer_res_index+=1;
                              continue;
                          }
                      }
                  }
              }
          }
      }
      //load constraints
      if(data)
      {
          for(unsigned i=0;i<6;i++)
          {
              bond_length[i]=(P0[i+2]-P0[i+1]).squared_length().sqrt();
          }
          for(unsigned i=0;i<7;i++)
          {
              bond_angles[i]=Traits::get_bond_angle(P0[i+1]-P0[i],P0[i+2]-P0[i+1]);
          }
          for(unsigned i=0;i<2;i++)
          {
              torsion_angles[i]=SBL::CSB::Angle_computation_GMPFR::get_torsion_angle(P0[i*3+2]-P0[i*3+1],P0[i*3+3]-P0[i*3+2],P0[i*3+4]-P0[i*3+3]);
          }
      }
      else if(standard)
      {
          mpfr_t pi;
          mpfr_init2(pi, CGAL::Gmpfr::get_default_precision());
          mpfr_const_pi(pi,MPFR_RNDN);
          Traits::NT deg2rad(pi);
          deg2rad=deg2rad/360;
            Traits::NT b_na = 1.45e0, b_ac = 1.52e0, b_cn = 1.33e0;
            Traits::NT ang_nac = CGAL::Gmpfr::mul(111.6,deg2rad), ang_acn = CGAL::Gmpfr::mul(117.5,deg2rad);
            Traits::NT ang_cna = CGAL::Gmpfr::mul(120.0,deg2rad);
            bond_length[0]=b_ac;
            bond_length[1]=b_cn;
            bond_length[2]=b_na;
            bond_length[3]=b_ac;
            bond_length[4]=b_cn;
            bond_length[5]=b_na;

            bond_angles[0]=ang_nac;
            bond_angles[1]=ang_acn;
            bond_angles[2]=ang_cna;
            bond_angles[3]=ang_nac;
            bond_angles[4]=ang_acn;
            bond_angles[5]=ang_cna;
            bond_angles[6]=ang_nac;

            torsion_angles[0] = pi;
            torsion_angles[1] = pi;

      }

      else if(internal)
      {
          std::ifstream internalsf(internalfilepath);
          std::string line;
          std::getline(internalsf, line);
          std::istringstream iss(line);
          std::vector<std::string> Bond_lengths_str(6);
          for(unsigned bai=0;bai<Bond_lengths_str.size();bai++)
              iss >> Bond_lengths_str[bai];
          std::getline(internalsf, line);
          std::istringstream iss2(line);
          std::vector<std::string> Bond_angles_str(7);
          for(unsigned bai=0;bai<Bond_angles_str.size();bai++)
              iss >> Bond_angles_str[bai];
          std::getline(internalsf, line);
          std::istringstream iss3(line);
          std::vector<std::string> Torsion_angles_str(2);
          for(unsigned bai=0;bai<Torsion_angles_str.size();bai++)
              iss >> Torsion_angles_str[bai];
          for(unsigned internaln=0;internaln<6;internaln++)
          {
              int n1 = Bond_lengths_str[internaln].length();
              char charPx[n1+1];
              std::strcpy(charPx, Bond_lengths_str[internaln].c_str());
              mpfr_set_str(bond_length[internaln].fr(),charPx,10,MPFR_RNDN);
          }
          for(unsigned internaln=0;internaln<7;internaln++)
          {
              int n1 = Bond_angles_str[internaln].length();
              char charPx[n1+1];
              std::strcpy(charPx, Bond_angles_str[internaln].c_str());
              mpfr_set_str(bond_angles[internaln].fr(),charPx,10,MPFR_RNDN);
          }
          for(unsigned internaln=0;internaln<2;internaln++)
          {
              int n1 = Torsion_angles_str[internaln].length();
              char charPx[n1+1];
              std::strcpy(charPx, Torsion_angles_str[internaln].c_str());
              mpfr_set_str(torsion_angles[internaln].fr(),charPx,10,MPFR_RNDN);
          }

      }
      for(unsigned i=0;i<7;i++)
      {
          this->bond_angles[i]=bond_angles[i];
      }
      for(unsigned i=0;i<6;i++)
      {
          this->bond_length[i]=bond_length[i];
      }
      for(unsigned i=0;i<2;i++)
      {
          this->torsion_angles[i]=torsion_angles[i];
      }
      this->P0=P0;
    return true;
  }
};
class Tripeptide_loop_closure_module : public SBL::Modules::Module_base
{
    //computes coordinates and outputs a modifed pdb file
public:
    std::string pdb_file_path;
    std::string internalfilepath;
    std::string prefix;
    std::string outputfolder;
    bool data;
    bool internal;
    bool standard;
    std::string resids;
    char chainid;
    Traits::Protein_representation* prot;
    Traits::NT bond_angles[7],bond_length[6],torsion_angles[2];
    std::vector<Traits::Point> P0;
    //void set_prot(Traits::Protein_representation& prot){this->prot=&prot;}
  void run(unsigned verbose, std::ostream& out)
  {

      std::istringstream iss(resids);
      std::vector<std::string> resids((std::istream_iterator<WordDelimitedBydash>(iss)),std::istream_iterator<WordDelimitedBydash>());
      std::vector<std::array<CGAL::Gmpfr,27>> coords;
      coords.reserve(16);
      Traits::get_loop_solutions get_soltns;
      Traits::Point N1, CA1, CA3,C3,N2,N3,CA2,C1,C2;
      std::vector<Traits::Point_d> P1(9);
      Traits::Point_d bufferpoint;
      N1=P0[0];
      CA1=P0[1];
      C1=P0[2];
      N2=P0[3];
      CA2=P0[4];
      C2=P0[5];
      N3=P0[6];
      CA3=P0[7];
      C3=P0[8];
      //Computes solutions
      get_soltns(N1,CA1,CA3,C3,bond_length,bond_angles,torsion_angles,coords,verbose,out);
      if(coords.size()==0){
          std::cout << " No solutions found corresponding to specification" << std::endl;}
      else
      {

          Traits::Protein_representation_loader loader;
          loader.add_input_pdb_file(pdb_file_path);
          loader.set_allow_incomplete_chains(true);
          loader.set_occupancy_factor(3);
          loader.load(false);
          prot = &(loader.get_protein(0));
          //For all solutions write pdb
          for(unsigned soln=0;soln<coords.size();soln++)
          {
              for(unsigned i=0;i<P1.size();i++)
                  P1[i]=Traits::Point_d(coords[soln][i*3].to_double(),coords[soln][i*3+1].to_double(),coords[soln][i*3+2].to_double());
              int buffer_res_index=0;
              unsigned p=0;


              //Create outputfile of solution n
              std::string outputfolder="";
              std::string outputname=pdb_file_path;
              outputname.replace(outputname.end()-4,outputname.end(),"-solution-"+std::to_string(soln+1)+".pdb");
              outputname=outputfolder+prefix+outputname;
              std::ofstream pdbout (outputname, std::ofstream::out);

              //get Point coordinates
              for(Traits::Protein_representation::Polypeptide_chains_iterator it = prot->chains_begin(); it != prot->chains_end(); it++)
              {
                  Traits::Polypeptide_chain_representation* P =& it->second;
                  Traits::Covalent_structure S=P->get_covalent_structure();
                  for(Traits::Covalent_structure::Particles_iterator i=S.particles_begin(true); i != S.particles_end(true); i++)
                  {
                      // Write ATOM lines of other chains
                      if(!(P->get_chain_id()==chainid))
                      {
                          std::string atomline="ATOM  ";
                          for(unsigned j=0;j<5-std::to_string(S.get_graph()[*i].atom->atom_serial_number()).length();j++)
                              atomline+=" ";
                          atomline+=std::to_string(S.get_graph()[*i].atom->atom_serial_number());
                          atomline+=" ";
                          for(unsigned j=0;j<4-S.get_graph()[*i].atom->atom_name().length();j++)
                              atomline+=" ";
                          atomline+=S.get_graph()[*i].atom->atom_name();
                          atomline+=S.get_graph()[*i].atom->alternate_location();
                          atomline+=S.get_graph()[*i].atom->residue_name();
                          atomline+=" ";
                          atomline+=S.get_graph()[*i].atom->chain_identifier();
                          for(unsigned j=0;j<4-std::to_string(S.get_graph()[*i].atom->residue_sequence_number()).length();j++)
                              atomline+=" ";
                          atomline+=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());
                          atomline+=S.get_graph()[*i].atom->insertion_code();
                          atomline+="   ";
                          atomline+=std::to_string(S.get_graph()[*i].atom->x()).substr(0,8);
                          atomline+=std::to_string(S.get_graph()[*i].atom->y()).substr(0,8);
                          atomline+=std::to_string(S.get_graph()[*i].atom->z()).substr(0,8);
                          pdbout<<atomline<<std::endl;
                      }
                      // Write ATOM lines of concerned chain
                      else
                      if(S.is_embedded(*i))
                      {
                          std::string resid=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());
                          char ins=S.get_graph()[*i].atom->insertion_code();
                          if(ins!=' ')
                              resid+=ins;

                          // Write ATOM lines in residues specificatied as input
                          while(resids[buffer_res_index]==resid && i != S.particles_end(false))
                          {
                              if(S.get_graph()[*i].atom->atom_name()=="N")
                              {
                                  std::string atomline="ATOM  ";
                                  for(unsigned j=0;j<5-std::to_string(S.get_graph()[*i].atom->atom_serial_number()).length();j++)
                                      atomline+=" ";
                                  atomline+=std::to_string(S.get_graph()[*i].atom->atom_serial_number());
                                  atomline+=" ";
                                  for(unsigned j=0;j<4-S.get_graph()[*i].atom->atom_name().length();j++)
                                      atomline+=" ";
                                  atomline+=S.get_graph()[*i].atom->atom_name();
                                  atomline+=S.get_graph()[*i].atom->alternate_location();
                                  atomline+=S.get_graph()[*i].atom->residue_name();
                                  atomline+=" ";
                                  atomline+=S.get_graph()[*i].atom->chain_identifier();
                                  for(unsigned j=0;j<4-std::to_string(S.get_graph()[*i].atom->residue_sequence_number()).length();j++)
                                      atomline+=" ";
                                  atomline+=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());
                                  atomline+=S.get_graph()[*i].atom->insertion_code();
                                  atomline+="   ";
                                  atomline+=std::to_string(mpfr_get_d(coords[soln][buffer_res_index*9].fr(),MPFR_RNDN)).substr(0,8);
                                  atomline+=std::to_string(mpfr_get_d(coords[soln][buffer_res_index*9+1].fr(),MPFR_RNDN)).substr(0,8);
                                  atomline+=std::to_string(mpfr_get_d(coords[soln][buffer_res_index*9+2].fr(),MPFR_RNDN)).substr(0,8);
                                  pdbout<<atomline<<std::endl;
                              }
                              else if(S.get_graph()[*i].atom->atom_name()=="CA")
                              {
                                  std::string atomline="ATOM  ";
                                  for(unsigned j=0;j<5-std::to_string(S.get_graph()[*i].atom->atom_serial_number()).length();j++)
                                      atomline+=" ";
                                  atomline+=std::to_string(S.get_graph()[*i].atom->atom_serial_number());
                                  atomline+=" ";
                                  for(unsigned j=0;j<4-S.get_graph()[*i].atom->atom_name().length();j++)
                                      atomline+=" ";
                                  atomline+=S.get_graph()[*i].atom->atom_name();
                                  atomline+=S.get_graph()[*i].atom->alternate_location();
                                  atomline+=S.get_graph()[*i].atom->residue_name();
                                  atomline+=" ";
                                  atomline+=S.get_graph()[*i].atom->chain_identifier();
                                  for(unsigned j=0;j<4-std::to_string(S.get_graph()[*i].atom->residue_sequence_number()).length();j++)
                                      atomline+=" ";
                                  atomline+=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());
                                  atomline+=S.get_graph()[*i].atom->insertion_code();
                                  atomline+="   ";
                                  atomline+=std::to_string(mpfr_get_d(coords[soln][buffer_res_index*9+3].fr(),MPFR_RNDN)).substr(0,8);
                                  atomline+=std::to_string(mpfr_get_d(coords[soln][buffer_res_index*9+4].fr(),MPFR_RNDN)).substr(0,8);
                                  atomline+=std::to_string(mpfr_get_d(coords[soln][buffer_res_index*9+5].fr(),MPFR_RNDN)).substr(0,8);
                                  pdbout<<atomline<<std::endl;
                              }
                              else if(S.get_graph()[*i].atom->atom_name()=="C")
                              {
                                  std::string atomline="ATOM  ";
                                  for(unsigned j=0;j<5-std::to_string(S.get_graph()[*i].atom->atom_serial_number()).length();j++)
                                      atomline+=" ";
                                  atomline+=std::to_string(S.get_graph()[*i].atom->atom_serial_number());
                                  atomline+=" ";
                                  for(unsigned j=0;j<4-S.get_graph()[*i].atom->atom_name().length();j++)
                                      atomline+=" ";
                                  atomline+=S.get_graph()[*i].atom->atom_name();
                                  atomline+=S.get_graph()[*i].atom->alternate_location();
                                  atomline+=S.get_graph()[*i].atom->residue_name();
                                  atomline+=" ";
                                  atomline+=S.get_graph()[*i].atom->chain_identifier();
                                  for(unsigned j=0;j<4-std::to_string(S.get_graph()[*i].atom->residue_sequence_number()).length();j++)
                                      atomline+=" ";
                                  atomline+=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());
                                  atomline+=S.get_graph()[*i].atom->insertion_code();
                                  atomline+="   ";
                                  atomline+=std::to_string(mpfr_get_d(coords[soln][buffer_res_index*9+6].fr(),MPFR_RNDN)).substr(0,8);
                                  atomline+=std::to_string(mpfr_get_d(coords[soln][buffer_res_index*9+7].fr(),MPFR_RNDN)).substr(0,8);
                                  atomline+=std::to_string(mpfr_get_d(coords[soln][buffer_res_index*9+8].fr(),MPFR_RNDN)).substr(0,8);
                                  pdbout<<atomline<<std::endl;
                              }
                              i++;
                              if(i != S.particles_end(false) && S.is_embedded(*i))
                              {
                                  std::string buffer=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());
                                  ins=S.get_graph()[*i].atom->insertion_code();
                                  if(ins!=' ')
                                      buffer+=ins;
                                  if(resid!=buffer)
                                  {
                                      resid=buffer;
                                      buffer_res_index+=1;
                                      continue;
                                  }
                              }

                          }
                          // Write ATOM lines in between residues specificatied as input
                          if(buffer_res_index>0 && buffer_res_index<3 && resids[buffer_res_index]!=resid)
                          {
                              bufferpoint=Traits::Point_d(S.get_graph()[*i].atom->x(),S.get_graph()[*i].atom->y(),S.get_graph()[*i].atom->z());
                              Traits::Vector temp=P0[(buffer_res_index-1)*3+1]-P0[(buffer_res_index-1)*3];
                              Traits::Vector_d b1=Traits::Vector_d(temp.x().to_double(),temp.y().to_double(),temp.z().to_double());
                              temp=P0[(buffer_res_index-1)*3+2]-P0[(buffer_res_index-1)*3+1];
                              Traits::Vector_d b2=Traits::Vector_d(temp.x().to_double(),temp.y().to_double(),temp.z().to_double());
                              temp=P0[(buffer_res_index-1)*3+3]-P0[(buffer_res_index-1)*3+2];
                              Traits::Vector_d b3=Traits::Vector_d(temp.x().to_double(),temp.y().to_double(),temp.z().to_double());
                              Traits::Vector_d bi=bufferpoint-Traits::Point_d(P0[(buffer_res_index-1)*3+2].x().to_double(),P0[(buffer_res_index-1)*3+2].y().to_double(),P0[(buffer_res_index-1)*3+2].z().to_double());
                              Traits::Vector_d b21=P1[(buffer_res_index-1)*3+1]-P1[(buffer_res_index-1)*3];
                              Traits::Vector_d b22=P1[(buffer_res_index-1)*3+2]-P1[(buffer_res_index-1)*3+1];
                              Traits::Vector_d b23=P1[(buffer_res_index-1)*3+3]-P1[(buffer_res_index-1)*3+2];
                              double deltaphi=Traits::get_dihedral_angle(b21,b22,b23)-Traits::get_dihedral_angle(b1,b2,b3)+Traits::get_dihedral_angle(b1,b2,bi);
                              if(deltaphi<-pi_local)
                                  deltaphi+=2*pi_local;
                              else if (deltaphi>pi_local)
                                  deltaphi+=-2*pi_local;

                              Traits::set_coordinates_n(std::sqrt(bi.squared_length()),Traits::get_bond_angle(b2,bi),deltaphi,P1[(buffer_res_index-1)*3],P1[(buffer_res_index-1)*3+1],P1[(buffer_res_index-1)*3+2],bufferpoint);
                              std::string atomline="ATOM  ";
                              for(unsigned j=0;j<5-std::to_string(S.get_graph()[*i].atom->atom_serial_number()).length();j++)
                                  atomline+=" ";
                              atomline+=std::to_string(S.get_graph()[*i].atom->atom_serial_number());
                              atomline+=" ";
                              for(unsigned j=0;j<4-S.get_graph()[*i].atom->atom_name().length();j++)
                                  atomline+=" ";
                              atomline+=S.get_graph()[*i].atom->atom_name();
                              atomline+=S.get_graph()[*i].atom->alternate_location();
                              atomline+=S.get_graph()[*i].atom->residue_name();
                              atomline+=" ";
                              atomline+=S.get_graph()[*i].atom->chain_identifier();
                              for(unsigned j=0;j<4-std::to_string(S.get_graph()[*i].atom->residue_sequence_number()).length();j++)
                                  atomline+=" ";
                              atomline+=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());
                              atomline+=S.get_graph()[*i].atom->insertion_code();
                              atomline+="   ";
                              atomline+=std::to_string(bufferpoint.x()).substr(0,8);
                              atomline+=std::to_string(bufferpoint.y()).substr(0,8);
                              atomline+=std::to_string(bufferpoint.z()).substr(0,8);
                              pdbout<<atomline<<std::endl;
                              p++;
                          }

                          // Write ATOM lines outside residues specificatied as input
                          else{
                          std::string atomline="ATOM  ";
                          for(unsigned j=0;j<5-std::to_string(S.get_graph()[*i].atom->atom_serial_number()).length();j++)
                              atomline+=" ";
                          atomline+=std::to_string(S.get_graph()[*i].atom->atom_serial_number());
                          atomline+=" ";
                          for(unsigned j=0;j<4-S.get_graph()[*i].atom->atom_name().length();j++)
                              atomline+=" ";
                          atomline+=S.get_graph()[*i].atom->atom_name();
                          atomline+=S.get_graph()[*i].atom->alternate_location();
                          atomline+=S.get_graph()[*i].atom->residue_name();
                          atomline+=" ";
                          atomline+=S.get_graph()[*i].atom->chain_identifier();
                          for(unsigned j=0;j<4-std::to_string(S.get_graph()[*i].atom->residue_sequence_number()).length();j++)
                              atomline+=" ";
                          atomline+=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());
                          atomline+=S.get_graph()[*i].atom->insertion_code();
                          atomline+="   ";
                          atomline+=std::to_string(S.get_graph()[*i].atom->x()).substr(0,8);
                          atomline+=std::to_string(S.get_graph()[*i].atom->y()).substr(0,8);
                          atomline+=std::to_string(S.get_graph()[*i].atom->z()).substr(0,8);
                          pdbout<<atomline<<std::endl;
                          }
                      }
                  }
              }
              pdbout.close();
          }

      }
  }
  //void statistics(std::ostream& out) {out << "Sum of distances between points and their NN: " << distance << std::endl;}
};
class Workflow_for_Tripeptide_loop_closure : public SBL::Modules::Module_based_workflow
{
public:
  SBL::Modules::Module_based_workflow::Vertex v;
  Constraints_loader* loader;
  Workflow_for_Tripeptide_loop_closure(): SBL::Modules::Module_based_workflow("workflow_Tripeptide_loop_closure")
  {
    v = this->register_module<Tripeptide_loop_closure_module>("Spatial search");
    this->set_start_module(v);
    loader = this->add_loader<Constraints_loader>("Constraints loader");
  }
  void set_loader_options(int argc, char *argv[])
  {

      boost::program_options::variables_map vm;
      boost::program_options::options_description  description=*get_options();
      boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
      boost::program_options::notify(vm);
      loader->chainid=vm["chainid"].as<char>();
      loader->resids=vm["resids"].as<std::string>();
      loader->precision=vm["precision factor"].as<double>();
      loader->pdb_file_path=vm["filename"].as<boost::filesystem::path>().string();
      loader->internalfilepath="";
      loader->internal=false;
      if(vm.count("internal values file")!=0)
      {
         loader->internal=true;
         loader->internalfilepath+=vm["internal values file"].as<boost::filesystem::path>().string();
      }
      ((Tripeptide_loop_closure_module&)get_module(v)).prefix="";
      ((Tripeptide_loop_closure_module&)get_module(v)).outputfolder="";
      if(vm.count("output-prefix")!=0)
         ((Tripeptide_loop_closure_module&)get_module(v)).prefix=vm["output-prefix"].as<std::string>();
      if(vm.count("directory-output")!=0)
         ((Tripeptide_loop_closure_module&)get_module(v)).prefix=vm["directory-output"].as<std::string>();
      loader->data=vm["data internals"].as<bool>();
      loader->standard=vm["standard internals"].as<bool>();
  }

  void initialize()
  {
      ((Tripeptide_loop_closure_module&)get_module(v)).pdb_file_path=loader->pdb_file_path;
      ((Tripeptide_loop_closure_module&)get_module(v)).resids=loader->resids;
      ((Tripeptide_loop_closure_module&)get_module(v)).chainid=loader->chainid;
      for(unsigned i=0;i<6;i++)
        ((Tripeptide_loop_closure_module&)get_module(v)).bond_length[i]=loader->bond_length[i];
      for(unsigned i=0;i<7;i++)
        ((Tripeptide_loop_closure_module&)get_module(v)).bond_angles[i]=loader->bond_angles[i];
      for(unsigned i=0;i<2;i++)
        ((Tripeptide_loop_closure_module&)get_module(v)).torsion_angles[i]=loader->torsion_angles[i];
      ((Tripeptide_loop_closure_module&)get_module(v)).P0=loader->P0;
      ((Tripeptide_loop_closure_module&)get_module(v)).prot= &(loader->prot);
  }
};

