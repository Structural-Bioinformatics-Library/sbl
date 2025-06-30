#pragma once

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
#include <SBL/CSB/Conformation_traits_vector.hpp>
#include <SBL/GT/Point_cloud_rigid_registration_3.hpp>
//#include <SBL/Modules/Module_based_workflow.hpp>
#include <CGAL/Gmpfi.h>
#include <iostream>
#include <sstream>
#include <iterator>
#include <algorithm>

#include <SBL/CSB/Molecular_coordinates_utilities.hpp>
typedef SBL::CSB::Molecular_coordinates_utilities MCU;

#include <SBL/CSB/Tripeptide_loop_closure_utilities.hpp>


namespace SBL
{
  namespace CSB
  {

//using namespace SBL::CSB;

// In this  class, the function load_constraints() fills an instance of  SBL::CSB::T_Tripeptide_constraints<NT> 
// Recall that the cases are  TLC_CONSTRAINTS_DATA / TLC_CONSTRAINTS_STD /  TLC_CONSTRAINTS_FILE_IC)
//i===============================================================================

template <class PCRep, class PointFT>
class T_TLC_constraints_loader
{
public:
  typedef typename PointFT::FT                     NT; // NB: could also be retrieved from PCRep
  typedef PCRep                                  Polypeptide_chain;
  typedef SBL::CSB::T_Tripeptide_constraints<NT> TLC_constraints;
  
protected:
  SBL::CSB::TLC_constraints_type m_ct;
  double m_precision_factor;
  TLC_constraints m_constraints; // xfc todo; this is the constraints returned
  
  void update_anchors(const std::vector<PointFT>& P0, std::string anchor_fpath);
  
public:
  T_TLC_constraints_loader(TLC_constraints_type ct, double precision_factor) : 
    m_ct(ct), m_precision_factor(precision_factor) {}
  
  // bool load(unsigned verbose, std::ostream& out)
  void load_constraints(Polypeptide_chain& P, const std::vector<PointFT>& P0, 
			const std::string& internals_fpath,const std::string& anchors_fpath); 
  
  TLC_constraints& get_constraints() {return m_constraints;}
  const TLC_constraints& get_constraints() const {return m_constraints;}
};

// Implementation
//i===============================================================================
// Assumption: the 9 points ie 3x(N, Calpha, C) are provided in P0 -- done in TLC_engine::get_P0
// 3 cases: TLC_CONSTRAINTS_DATA: using P0; TLC_CONSTRAINTS_STD: using std values; TLC_CONSTRAINTS_FILE_IC: used provided IC
template <class PCRep, class PointFT>
void T_TLC_constraints_loader<PCRep,PointFT>::
load_constraints(Polypeptide_chain& P, const std::vector<PointFT>& P0, 
		 const std::string& internals_fpath, const std::string& anchors_fpath)
  {
    // local variables
    NT bond_lengths[6], bond_angles[7], torsion_angles[2];
    double bond_lengths_d[6], bond_angles_d[7], torsion_angles_d[2]; // debug
    
    NT::set_default_precision(NT::get_default_precision()*m_precision_factor);
    
    // constraints from data: using P0
    if(m_ct == TLC_CONSTRAINTS_DATA)
      {
	for(unsigned i=0;i<6;i++) bond_lengths[i]=(P0[i+2]-P0[i+1]).squared_length().sqrt(); 
	for(unsigned i=0;i<7;i++) bond_angles[i]=MCU::get_bond_angle_ordered_vectors(P0[i+1]-P0[i],P0[i+2]-P0[i+1]); 
	for(unsigned i=0;i<2;i++) torsion_angles[i]=MCU::get_torsion_angle(P0[i*3+2]-P0[i*3+1],P0[i*3+3]-P0[i*3+2],P0[i*3+4]-P0[i*3+3]);
      }
    // constraints: std values
    else if(m_ct == TLC_CONSTRAINTS_STD)
      {
	mpfr_t pi;
	mpfr_init2(pi, CGAL::Gmpfr::get_default_precision());
	mpfr_const_pi(pi,MPFR_RNDN);
	NT deg2rad(pi);
	deg2rad=deg2rad/180;
	NT b_na = 1.45e0, b_ac = 1.52e0, b_cn = 1.33e0;
	NT ang_nac = CGAL::Gmpfr::mul(111.6,deg2rad), ang_acn = CGAL::Gmpfr::mul(117.5,deg2rad);
	NT ang_cna = CGAL::Gmpfr::mul(120.0,deg2rad);
	bond_lengths[0]=b_ac;
	bond_lengths[1]=b_cn;
	bond_lengths[2]=b_na;
	bond_lengths[3]=b_ac;
	bond_lengths[4]=b_cn;
	bond_lengths[5]=b_na;

	bond_angles[0]=ang_nac;
	bond_angles[1]=ang_acn;
	bond_angles[2]=ang_cna;
	bond_angles[3]=ang_nac;
	bond_angles[4]=ang_acn;
	bond_angles[5]=ang_cna;
	bond_angles[6]=ang_nac;

	torsion_angles[0] = M_PI;
	torsion_angles[1] = M_PI;

      }
    // from file of IC TLC_CONSTRAINTS_FILE_IC
    else if(m_ct == TLC_CONSTRAINTS_FILE_IC)
      {
	std::ifstream internalsf(internals_fpath);

	std::string line;
	std::getline(internalsf, line);
	while(line[line.find_first_not_of(' ')]=='#')
	  std::getline(internalsf, line);
	std::istringstream iss(line);
	std::vector<std::string> Bond_lengths_str(6);
	for(unsigned bai=0;bai<Bond_lengths_str.size();bai++)
	  iss >> Bond_lengths_str[bai];
	std::getline(internalsf, line);
	while(line[line.find_first_not_of(' ')]=='#')
	  std::getline(internalsf, line);
	std::istringstream iss2(line);
	std::vector<std::string> Bond_angles_str(7);
	for(unsigned bai=0;bai<Bond_angles_str.size();bai++)
	  iss2 >> Bond_angles_str[bai];
	std::getline(internalsf, line);
	while(line[line.find_first_not_of(' ')]=='#')
	  std::getline(internalsf, line);
	std::istringstream iss3(line);
	std::vector<std::string> Torsion_angles_str(2);
	for(unsigned tai=0;tai<Torsion_angles_str.size();tai++)
	  iss3 >> Torsion_angles_str[tai];
	for(unsigned internaln=0;internaln<6;internaln++)
	  {
	    int n1 = Bond_lengths_str[internaln].length();
	    char charPx[n1+1];
	    std::strcpy(charPx, Bond_lengths_str[internaln].c_str());
	    mpfr_set_str(bond_lengths[internaln].fr(),charPx,10,MPFR_RNDN);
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

      }// TLC_CONSTRAINTS_FILE_IC

    // Transfer to the data member used in the sequel
    for(unsigned i=0;i<6;i++)    {m_constraints.get_bond_length()[i] = bond_lengths[i];	      bond_lengths_d[i] = bond_lengths[i].to_double();}
    for(unsigned i=0;i<7;i++)    {m_constraints.get_bond_angle()[i] = bond_angles[i]; 	      bond_angles_d[i] = bond_angles[i].to_double();}
    for(unsigned i=0;i<2;i++)    {m_constraints.get_torsion_angle()[i] = torsion_angles[i];   torsion_angles_d[i] = torsion_angles[i].to_double();}

    update_anchors(P0, anchors_fpath);

    // xfc debug
    m_constraints.dump(std::cout);
    T_TLC_constraint_double_dump<double>()(bond_lengths_d, bond_angles_d, torsion_angles_d, std::cout);
  }//load_constraints()


// 4 points  or from data internalsf
// pos of anchors from file or from P0
template <class PCRep, class PointFT>
void T_TLC_constraints_loader<PCRep,PointFT>::
update_anchors(const std::vector<PointFT>& P0, std::string anchor_fpath)
{
  //              SBL::CSB::T_Tripeptide_constraints<NT> constraints;
  // NB: specific case to change the coord system; of interest e.g. for 2 different conformations
  // else : from P0
  
  std::cerr << "anchor_path " << anchor_fpath << "\n";
  // from P0
  if (anchor_fpath == "")
    {
      m_constraints.get_anchors().set_N1(P0[0]); std::cerr << "anchor1";
      m_constraints.get_anchors().set_CA1(P0[1]);
      m_constraints.get_anchors().set_CA3(P0[7]);
      m_constraints.get_anchors().set_C3(P0[8]);std::cerr << "anchor4";
    }
  // from specific file
  else
    {
      PointFT N1,CA1,CA3,C3;
      std::vector<NT> coords(3);
      std::ifstream internalsf(anchor_fpath);

      std::string line;
      std::getline(internalsf, line);
      while(line[line.find_first_not_of(' ')]=='#')
	std::getline(internalsf, line);
      std::istringstream iss(line);
      std::vector<std::string> N1_str(3);
      for(unsigned i=0;i<N1_str.size();i++)
	iss >> N1_str[i];
      for(unsigned i=0;i<3;i++)
	{
	  int n1 = N1_str[i].length();
	  char charPx[n1+1];
	  std::strcpy(charPx, N1_str[i].c_str());
	  mpfr_set_str(coords[i].fr(),charPx,10,MPFR_RNDN);
	}
      N1=PointFT(coords[0],coords[1],coords[2]);
      std::getline(internalsf, line);
      while(line[line.find_first_not_of(' ')]=='#')
	std::getline(internalsf, line);
      std::istringstream iss2(line);
      std::vector<std::string> CA1_str(3);
      for(unsigned i=0;i<CA1_str.size();i++)
	iss2 >> CA1_str[i];
      for(unsigned i=0;i<3;i++)
	{
	  int n1 = CA1_str[i].length();
	  char charPx[n1+1];
	  std::strcpy(charPx, CA1_str[i].c_str());
	  mpfr_set_str(coords[i].fr(),charPx,10,MPFR_RNDN);
	}
      CA1=PointFT(coords[0],coords[1],coords[2]);
      std::getline(internalsf, line);
      while(line[line.find_first_not_of(' ')]=='#')
	std::getline(internalsf, line);
      std::istringstream iss3(line);
      std::vector<std::string> CA3_str(3);
      for(unsigned i=0;i<CA3_str.size();i++)
	iss3 >> CA3_str[i];
      for(unsigned i=0;i<3;i++)
	{
	  int n1 = CA3_str[i].length();
	  char charPx[n1+1];
	  std::strcpy(charPx, CA3_str[i].c_str());
	  mpfr_set_str(coords[i].fr(),charPx,10,MPFR_RNDN);
	}
      CA3=PointFT(coords[0],coords[1],coords[2]);
      std::getline(internalsf, line);
      while(line[line.find_first_not_of(' ')]=='#')
	std::getline(internalsf, line);
      std::istringstream iss4(line);
      std::vector<std::string> C3_str(3);
      for(unsigned i=0;i<C3_str.size();i++)
	iss4 >> C3_str[i];
      for(unsigned i=0;i<3;i++)
	{
	  int n1 = C3_str[i].length();
	  char charPx[n1+1];
	  std::strcpy(charPx, C3_str[i].c_str());
	  mpfr_set_str(coords[i].fr(),charPx,10,MPFR_RNDN);
	}
      C3=PointFT(coords[0],coords[1],coords[2]);
      m_constraints.get_anchors().set_N1(N1);
      m_constraints.get_anchors().set_CA1(CA1);
      m_constraints.get_anchors().set_CA3(CA3);
      m_constraints.get_anchors().set_C3(C3);
    }//else
}// update_anchors



} // end namespace CSB
} // end namespace SBL
