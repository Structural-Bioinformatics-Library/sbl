#define CGAL_USE_MPFI
#define CMAKE_BUILD_TYPE Release
#include <CGAL/config.h>
#include <CGAL/Algebraic_kernel_d_1.h>
#include <CGAL/Gmpq.h>
#include <vector>
#include <CGAL/Gmpq.h>
#include <SBL/CSB/tlc.hpp>
#include <fstream>
#include <string>
#include <limits>
#include <CGAL/CORE/Expr.h>
#include <CGAL/Gmpfr.h>
#include <SBL/Models/Conformation_traits_vector.hpp>
#include <SBL/GT/Point_cloud_rigid_registration_3.hpp>
#include <SBL/CSB/Molecular_primitive_internal_coordinates.hpp>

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
#include <SBL/CSB/Molecular_primitive_internal_coordinates.hpp>
#include <SBL/CSB/Polypeptide_chain_representation.hpp>
#include <SBL/CSB/Protein_representation.hpp>
#include <boost/filesystem.hpp>
#include <boost/program_options.hpp>
//! [includes]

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
typedef typename Particle_traits::Molecular_system                                        Molecular_system;
typedef SBL::CSB::T_Particle_info_for_proteins<Particle_traits>                           Particle_info;
typedef SBL::CSB::T_Particle_info_traits<Particle_info>                                   Particle_info_traits;

typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info>                           Covalent_structure;
typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<Covalent_structure> Covalent_structure_builder;
namespace boost_po = boost::program_options;
//typedef std::vector<double>                                                               Conformation;

typedef SBL::CSB::T_Molecular_primitive_internal_coordinates
<Conformation, Covalent_structure>                                                        Internal_coordinates;

typedef SBL::CSB::T_Polypeptide_chain_representation <Particle_traits, Covalent_structure, Conformation>   Polypeptide_chain_representation;

typedef SBL::CSB::T_Protein_representation<Polypeptide_chain_representation> Protein_representation;

typedef SBL::IO::T_Protein_representation_loader
<Protein_representation, Covalent_structure_builder>           Protein_representation_loader;
typedef CGAL::Algebraic_kernel_d_1<CGAL::Gmpq> K;
typedef SBL::CSB::T_Tripeptide_loop_closure<K> get_polynomial;
//! [typedefs]
class WordDelimitedBydash : public std::string
{};
std::istream& operator>>(std::istream& is, WordDelimitedBydash& output)
{
   std::getline(is, output, '-');
   return is;
}

double signs(double a, double b)
 {
  if (b>=0.)
    return std::abs(a);
  else
    return std::abs(-a);
 }
double get_dihedral_angle(Vector_d b1,Vector_d b2,Vector_d b3)
{
    Vector_d u,v,s;
    double arg;
    u=CGAL::cross_product(b1,b2);
    v=CGAL::cross_product(b2,b3);
    s=CGAL::cross_product(b3,b1);
    arg=u*v/std::sqrt(((u*u)*(v*v)));
    arg=signs(min_local(std::abs(arg),1.0),arg);
    double test=SBL::GT::Trigonometric_interval_kernel::Get_arc_cosinus()(arg);
    double angle=signs(test,s*b2);
    return angle;
}
double get_bond_angle(Vector_d u,Vector_d v)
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
CGAL::Gmpfr get_bond_angle(Vector u,Vector v)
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

/*
T_Molecular_cartesian_coordinates<ConformationType, CovalentStructure>::
    set_coordinates_n(const CovalentStructure& S, std::vector<FT>& Conf , const DistanceMap& distances, const BondAngleMap& bond_angles, const DihedralAngleMap& dihedral_angles, const Particle_rep& particleD, const Particle_rep& particleC, const Particle_rep& particleB,const Particle_rep& particleA)
    {
      FT r = this->get_distance(S, distances,particleD,particleC);
      FT theta = this->get_bond_angle(S, bond_angles,particleD,particleC,particleB);
      FT psi = this->get_dihedral_angle(S, dihedral_angles,particleD,particleC,particleB,particleA);
      FT BClength = this->get_distance(S, distances,particleC,particleB);
      FT D21 = -r*SBL::GT::Trigonometric_interval_kernel::Get_cosine()(theta);
      FT D22 = r*SBL::GT::Trigonometric_interval_kernel::Get_sinus()(theta)*SBL::GT::Trigonometric_interval_kernel::Get_cosine()(psi);
      FT D23 = r*SBL::GT::Trigonometric_interval_kernel::Get_sinus()(theta)*SBL::GT::Trigonometric_interval_kernel::Get_sinus()(psi);
      FT AB1 = (S.get_x(Conf,particleB)-S.get_x(Conf,particleA));
      FT AB2 = (S.get_y(Conf,particleB)-S.get_y(Conf,particleA));
      FT AB3 = (S.get_z(Conf,particleB)-S.get_z(Conf,particleA));
      FT BC1 = (S.get_x(Conf,particleC)-S.get_x(Conf,particleB))/BClength;
      FT BC2 = (S.get_y(Conf,particleC)-S.get_y(Conf,particleB))/BClength;
      FT BC3 = (S.get_z(Conf,particleC)-S.get_z(Conf,particleB))/BClength;
      FT N1 = AB2*BC3 - BC2*AB3;
      FT N2 = BC1*AB3 - AB1*BC3;
      FT N3 = AB1*BC2 - BC1*AB2;
      FT DN = CGAL::sqrt(N1*N1 + N2*N2 + N3*N3);
      N1 /= DN; N2 /= DN; N3 /= DN;
      FT M11 = BC1;
      FT M21 = BC2;
      FT M31 = BC3;
      FT M12 = N2*BC3 - BC2*N3;
      FT M22 = BC1*N3 - N1*BC3;
      FT M32 = N1*BC2 - BC1*N2;
      FT M13 = N1;
      FT M23 = N2;
      FT M33 = N3;
      FT D1 = M11*D21 + M12*D22 + M13*D23 + S.get_x(Conf,particleC);
      FT D2 = M21*D21 + M22*D22 + M23*D23 + S.get_y(Conf,particleC);
      FT D3 = M31*D21 + M32*D22 + M33*D23 + S.get_z(Conf,particleC);
      S.get_x(Conf, particleD) = D1;
      S.get_y(Conf, particleD) = D2;
      S.get_z(Conf, particleD) = D3;
    }*/



    void set_coordinates_n(double r,double theta,double psi,Point_d P1,Point_d P2,Point_d P3,Point_d& P4)
    {


      double BClength = std::sqrt((P3-P2).squared_length());

      double D21 = -r*SBL::GT::Trigonometric_interval_kernel::Get_cosine()(theta);
      double D22 = r*SBL::GT::Trigonometric_interval_kernel::Get_sinus()(theta)*SBL::GT::Trigonometric_interval_kernel::Get_cosine()(psi);
      double D23 = r*SBL::GT::Trigonometric_interval_kernel::Get_sinus()(theta)*SBL::GT::Trigonometric_interval_kernel::Get_sinus()(psi);
      double AB1 = (P2.x()-P1.x());
      double AB2 = (P2.y()-P1.y());
      double AB3 = (P2.z()-P1.z());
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

      P4 =Point_d(P1.x()+D1,P1.y()+D2,P1.z()+D3);
    }
int main(int argc, char *argv[])
{
    //! [options]
    boost_po::options_description desc("Allowed options");
    desc.add_options()
      ("help,h", "Produce this help message")
      ("filename,f", boost_po::value<std::string>(), "Input pdb file(must have .pdb suffix).")
      //("filename,f", boost_po::value<boost::filesystem::path>(), "Input pdb file(must have .pdb suffix).")
      ("standard internals,s", boost_po::bool_switch()->default_value(false),  "Use standard internal values")
      ("internal values file,i", boost_po::value<std::string>(),  "specify internal values using a file")
      ("data internals,d", boost_po::bool_switch()->default_value(false),  "Use the internals found in data(all backbone atoms in the loop must be present in the file).")
      ("output folder,o", boost_po::value<std::string>(), "Folder where output files will be stored")
      ("prefix,x", boost_po::value<std::string>(), "prefix for output files")
      ("resids,r", boost_po::value<std::string>(), "resids(idn) concateneted with eventual insertion codes(cn) in the format id1c1-id2c2-id3c3")
      ("chainid,c", boost_po::value<char>(), "id of the chain in which the loop is found")
      ("precision factor,p", boost_po::value<double>(), "Allocated space to the mantissa is multiplied by this factor")

      ;
    boost_po::variables_map vm;
    boost_po::store(boost_po::parse_command_line(argc, argv, desc), vm);
    boost_po::notify(vm);
    if ( vm.count("filename")==0){
      std::cerr << "Provide PDB file -f" << std::endl << desc << std::endl; exit(EXIT_FAILURE);}
    if ( vm.count("chainid")==0){
      std::cerr << "Provide chain id of the loop -c" << std::endl << desc << std::endl; exit(EXIT_FAILURE);}
    if ( vm.count("resids")==0){
      std::cerr << "Provide residue ids of the loop -r" << std::endl << desc << std::endl; exit(EXIT_FAILURE);}
    if ( !vm["data internals"].as<bool>() && !vm["internal values file"].as<bool>() && !vm["standard internals"].as<bool>()){
      std::cerr << "Specify desired internal coordinates input, at least one (-s,-i 'filename' or -d)" << std::endl << desc << std::endl; exit(EXIT_FAILURE);}
    CGAL::Gmpfr::set_default_precision(CGAL::Gmpfr::get_default_precision()*4);
    if ( vm.count("precision factor")!=0){
      CGAL::Gmpfr::set_default_precision(CGAL::Gmpfr::get_default_precision()*vm["precision factor"].as<double>());}
    std::istringstream iss(vm["resids"].as<std::string>());
    std::vector<std::string> resids((std::istream_iterator<WordDelimitedBydash>(iss)),std::istream_iterator<WordDelimitedBydash>());
    if(resids.size()!=3){
        std::cerr << resids.size() <<" residue ids provided instead of 3(option -r)" << std::endl << desc << std::endl; exit(EXIT_FAILURE);}
    //! [options]

    //! [loading pdb]
    //Loads the covalent structure and the conformation from a PDB file.
    Protein_representation_loader loader;
    loader.add_input_pdb_file(vm["filename"].as<std::string>());
    loader.set_allow_incomplete_chains(true);
    loader.set_occupancy_factor(3);
    //loader.set_loaded_chains("C");
    bool b = loader.load(true, std::cout);
    if(!b)
      exit(EXIT_FAILURE);
    Protein_representation& prot = loader.get_protein(0);
    get_loop_solutions get_soltns;
    //! [loading]
    int buffer_res_index=0;
    bool missing_anchor=false;
    std::vector<std::pair<int,Covalent_structure::Particle_rep>> inbetween;
    std::vector<std::array<CGAL::Gmpfr,27>> coords;
    coords.reserve(16);
    Point N1, CA1, CA3,C3,N2,N3,CA2,C1,C2;
    Point_d bufferpoint;
    NT bond_angles[7],bond_length[6],torsion_angles[2];
    std::vector<Point> P0(9);
    std::vector<Point_d> P1(9);
    //std::string suffix3=vm["filename"].as<std::string>();
    //suffix3.replace(suffix3.end()-4,suffix3.end(),"-rigid.pdb");
    //std::ofstream pdbout3 (suffix3, std::ofstream::out);
    for(Protein_representation::Polypeptide_chains_iterator it = prot.chains_begin(); it != prot.chains_end(); it++)
    {
        Polypeptide_chain_representation& P = it->second;
        Covalent_structure S=P.get_covalent_structure();
        if(P.get_chain_id()==vm["chainid"].as<char>())
        for(Covalent_structure::Particles_iterator i=S.particles_begin(); i != S.particles_end(); i++)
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
                        P0[buffer_res_index*3]=Point(NT(S.get_graph()[*i].atom->x()),NT(S.get_graph()[*i].atom->y()),NT(S.get_graph()[*i].atom->z()));
                    }
                    else if(S.get_graph()[*i].atom->atom_name()=="CA")
                    {
                        P0[buffer_res_index*3+1]=Point(NT(S.get_graph()[*i].atom->x()),NT(S.get_graph()[*i].atom->y()),NT(S.get_graph()[*i].atom->z()));
                    }
                    else if(S.get_graph()[*i].atom->atom_name()=="C")
                    {
                        P0[buffer_res_index*3+2]=Point(NT(S.get_graph()[*i].atom->x()),NT(S.get_graph()[*i].atom->y()),NT(S.get_graph()[*i].atom->z()));
                        buffer_res_index+=1;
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
                }/*
                if(buffer_res_index>0 && buffer_res_index<3 && resids[buffer_res_index]!=resid)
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
                    pdbout3<<atomline<<std::endl;
                    inbetween.push_back(std::make_pair(buffer_res_index-1,*i));
                }*/

            }
        }
    }
    //pdbout3.close();
    if(vm["data internals"].as<bool>())
    {
        for(unsigned i=0;i<6;i++)
        {
            bond_length[i]=(P0[i+2]-P0[i+1]).squared_length().sqrt();
        }
        for(unsigned i=0;i<7;i++)
        {
            bond_angles[i]=get_bond_angle(P0[i+1]-P0[i],P0[i+2]-P0[i+1]);
        }
        for(unsigned i=0;i<2;i++)
        {
            torsion_angles[i]=SBL::CSB::Angle_computation_GMPFR::get_torsion_angle(P0[i*3+2]-P0[i*3+1],P0[i*3+3]-P0[i*3+2],P0[i*3+4]-P0[i*3+3]);
        }
    }
    else if(vm["standard internals"].as<bool>())
    {
        mpfr_t pi;
        mpfr_init2(pi, CGAL::Gmpfr::get_default_precision());
        mpfr_const_pi(pi,MPFR_RNDN);
        NT deg2rad(pi);
        deg2rad=deg2rad/360;
          NT b_na = 1.45e0, b_ac = 1.52e0, b_cn = 1.33e0;
          NT ang_nac = CGAL::Gmpfr::mul(111.6,deg2rad), ang_acn = CGAL::Gmpfr::mul(117.5,deg2rad);
          NT ang_cna = CGAL::Gmpfr::mul(120.0,deg2rad);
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

    N1=P0[0];
    CA1=P0[1];
    C1=P0[2];
    N2=P0[3];
    CA2=P0[4];
    C2=P0[5];
    N3=P0[6];
    CA3=P0[7];
    C3=P0[8];
    get_soltns(N1,CA1,CA3,C3,bond_length,bond_angles,torsion_angles,coords);
    if(coords.size()==0){
        std::cout << " No solutions found corresponding to specification" << std::endl;}
    else
    {
        for(unsigned soln=0;soln<coords.size();soln++)
        {
            for(unsigned i=0;i<P1.size();i++)
                P1[i]=Point_d(coords[soln][i*3].to_double(),coords[soln][i*3+1].to_double(),coords[soln][i*3+2].to_double());
            set_coordinates_n(std::sqrt((P1[3]-P1[2]).squared_length()),get_bond_angle((P1[2]-P1[1]),(P1[3]-P1[2])),get_dihedral_angle((P1[1]-P1[0]),(P1[2]-P1[1]),(P1[3]-P1[2])),P1[0],P1[1],P1[2],bufferpoint);
            std::cout << bufferpoint << " " <<P1[3]<<std::endl;

            double displacement=0;
            Vector_d tmpdist;
            for(std::size_t i = 2; i < 6; i++)
              {
                tmpdist=P1[i] - Point_d(P0[i].x().to_double(),P0[i].y().to_double(),P0[i].z().to_double());
                displacement +=tmpdist*tmpdist;
            }
            displacement= std::sqrt(displacement/5);
            std::cout << displacement << std::endl;
            buffer_res_index=0;
            unsigned p=0;
            std::string suffix=vm["filename"].as<std::string>();
            //std::string suffix2=vm["filename"].as<std::string>();
            suffix.replace(suffix.end()-4,suffix.end(),"-solution-"+std::to_string(soln+1)+".pdb");
            //suffix2.replace(suffix2.end()-4,suffix2.end(),"-solution-"+std::to_string(soln+1)+"-rigid.pdb");
            std::ofstream pdbout (suffix, std::ofstream::out);
            //std::ofstream pdbout2 (suffix2, std::ofstream::out);
            for(Protein_representation::Polypeptide_chains_iterator it = prot.chains_begin(); it != prot.chains_end(); it++)
            {
                Polypeptide_chain_representation& P = it->second;
                Covalent_structure S=P.get_covalent_structure();
                if(P.get_chain_id()==vm["chainid"].as<char>())
                for(Covalent_structure::Particles_iterator i=S.particles_begin(false); i != S.particles_end(false); i++)
                {
                    if(S.is_embedded(*i))
                    {
                        std::string resid=std::to_string(S.get_graph()[*i].atom->residue_sequence_number());
                        char ins=S.get_graph()[*i].atom->insertion_code();
                        if(ins!=' ')
                            resid+=ins;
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
                        if(buffer_res_index>0 && buffer_res_index<3 && resids[buffer_res_index]!=resid)
                        {
                            bufferpoint=Point_d(S.get_graph()[*i].atom->x(),S.get_graph()[*i].atom->y(),S.get_graph()[*i].atom->z());
                            Vector temp=P0[(buffer_res_index-1)*3+1]-P0[(buffer_res_index-1)*3];
                            Vector_d b1=Vector_d(temp.x().to_double(),temp.y().to_double(),temp.z().to_double());
                            temp=P0[(buffer_res_index-1)*3+2]-P0[(buffer_res_index-1)*3+1];
                            Vector_d b2=Vector_d(temp.x().to_double(),temp.y().to_double(),temp.z().to_double());
                            temp=P0[(buffer_res_index-1)*3+3]-P0[(buffer_res_index-1)*3+2];
                            Vector_d b3=Vector_d(temp.x().to_double(),temp.y().to_double(),temp.z().to_double());
                            Vector_d bi=bufferpoint-Point_d(P0[(buffer_res_index-1)*3+2].x().to_double(),P0[(buffer_res_index-1)*3+2].y().to_double(),P0[(buffer_res_index-1)*3+2].z().to_double());
                            Vector_d b21=P1[(buffer_res_index-1)*3+1]-P1[(buffer_res_index-1)*3];
                            Vector_d b22=P1[(buffer_res_index-1)*3+2]-P1[(buffer_res_index-1)*3+1];
                            Vector_d b23=P1[(buffer_res_index-1)*3+3]-P1[(buffer_res_index-1)*3+2];
                            double deltaphi=get_dihedral_angle(b21,b22,b23)-get_dihedral_angle(b1,b2,b3)+get_dihedral_angle(b1,b2,bi);
                            if(deltaphi<-pi_local)
                                deltaphi+=2*pi_local;
                            else if (deltaphi>pi_local)
                                deltaphi+=-2*pi_local;

                            set_coordinates_n(std::sqrt(bi.squared_length()),get_bond_angle(b2,bi),deltaphi,P1[(buffer_res_index-1)*3+1],P1[(buffer_res_index-1)*3+2],P1[(buffer_res_index-1)*3+3],bufferpoint);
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
            //pdbout2.close();
        }

    }

    return 0;

}
