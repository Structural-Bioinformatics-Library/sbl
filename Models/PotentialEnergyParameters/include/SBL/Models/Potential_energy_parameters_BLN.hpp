#ifndef _SBL_MODELS_POTENTIAL_ENERGY_PARAMETERS_BLN_HPP_
#define _SBL_MODELS_POTENTIAL_ENERGY_PARAMETERS_BLN_HPP_


namespace SBL
{
  namespace Models
  {

    //This is for BLN, just as example. Later, we will need to replace

    //List of classes
    template <class BLNParticleInfo, class FT> struct T_Potential_energy_parameters_BLN;
    
    template <class BLNParticleInfo, class FT = double>
    struct T_Potential_energy_parameters_BLN
    {
      
      //For bond length potential energy calculations
      static const FT equilibrium_bond_length[BLNParticleInfo::NB_PARTICLE_TYPES][BLNParticleInfo::NB_PARTICLE_TYPES];
      //name rk_r/2 in Wales code
      static const FT bond_length_force_constant;
      
      //For bond angle potential energy calculations
      static const FT equilibrium_bond_angle[BLNParticleInfo::NB_PARTICLE_TYPES][BLNParticleInfo::NB_PARTICLE_TYPES][BLNParticleInfo::NB_PARTICLE_TYPES];
      //name rk_theta/2 in Wales code
      static const FT bond_angle_force_constant;

      //For torsion angle potential energy calculations

      //Defines the four coefficients for each secondary structure
      //element.
      static const FT dihedral_coefficients[BLNParticleInfo::NB_SSE_TYPES][4];

      static const unsigned DIHEDRAL_DEGREE;
      
      //For torsion angle potential energy calculations
      static const FT equilibrium_torsion_angle[BLNParticleInfo::NB_PARTICLE_TYPES][BLNParticleInfo::NB_PARTICLE_TYPES][BLNParticleInfo::NB_PARTICLE_TYPES][BLNParticleInfo::NB_PARTICLE_TYPES];
      static const FT torsion_angle_force_constant;
      
      //For vdW potential energy calculations
      static const FT Lennard_Jones_attractive_constants[BLNParticleInfo::NB_PARTICLE_TYPES][BLNParticleInfo::NB_PARTICLE_TYPES];
      static const FT Lennard_Jones_repulsive_constants[BLNParticleInfo::NB_PARTICLE_TYPES][BLNParticleInfo::NB_PARTICLE_TYPES];
      
    };//end struct T_Potential_energy_parameters_BLN


    template <class BLNParticleInfo, class FT>
    const FT T_Potential_energy_parameters_BLN<BLNParticleInfo, FT>::dihedral_coefficients[BLNParticleInfo::NB_SSE_TYPES][4] =
      {
	{1.2, 0, 1.2, 0},
	{1.2, 0, 1.2, 0},
	{0, 0, 0.2, 0}
      };
      
    template <class BLNParticleInfo, class FT>
    const FT T_Potential_energy_parameters_BLN<BLNParticleInfo, FT>::equilibrium_bond_length
    [BLNParticleInfo::NB_PARTICLE_TYPES][BLNParticleInfo::NB_PARTICLE_TYPES] =
      {
	{1, 1, 1},
	{1, 1, 1},
	{1, 1, 1}
      };
    
    template <class BLNParticleInfo, class FT>
    const FT T_Potential_energy_parameters_BLN<BLNParticleInfo, FT>::bond_length_force_constant = 231.2/2;
      
    template <class BLNParticleInfo, class FT>
    const FT T_Potential_energy_parameters_BLN<BLNParticleInfo, FT>::equilibrium_bond_angle
    [BLNParticleInfo::NB_PARTICLE_TYPES][BLNParticleInfo::NB_PARTICLE_TYPES][BLNParticleInfo::NB_PARTICLE_TYPES] =
      {
	{{1.8326, 1.8326, 1.8326},
	 {1.8326, 1.8326, 1.8326},
	 {1.8326, 1.8326, 1.8326}},
	  
	{{1.8326, 1.8326, 1.8326},
	 {1.8326, 1.8326, 1.8326},
	 {1.8326, 1.8326, 1.8326}},
	  
	{{1.8326, 1.8326, 1.8326},
	 {1.8326, 1.8326, 1.8326},
	 {1.8326, 1.8326, 1.8326}}	  
      };

    template <class BLNParticleInfo, class FT>
    const FT T_Potential_energy_parameters_BLN<BLNParticleInfo, FT>::bond_angle_force_constant = 20 / 2;
      
    template <class BLNParticleInfo, class FT>
    const unsigned T_Potential_energy_parameters_BLN<BLNParticleInfo, FT>::DIHEDRAL_DEGREE = 3;
    
    template <class BLNParticleInfo, class FT>
    const FT T_Potential_energy_parameters_BLN<BLNParticleInfo, FT>::equilibrium_torsion_angle
    [BLNParticleInfo::NB_PARTICLE_TYPES][BLNParticleInfo::NB_PARTICLE_TYPES][BLNParticleInfo::NB_PARTICLE_TYPES][BLNParticleInfo::NB_PARTICLE_TYPES] =
      {
	{
	  {{1.8326, 1.8326, 1.8326},
	   {1.8326, 1.8326, 1.8326},
	   {1.8326, 1.8326, 1.8326}},
	  
	  {{1.8326, 1.8326, 1.8326},
	   {1.8326, 1.8326, 1.8326},
	   {1.8326, 1.8326, 1.8326}},
	  
	  {{1.8326, 1.8326, 1.8326},
	   {1.8326, 1.8326, 1.8326},
	   {1.8326, 1.8326, 1.8326}}	  
	},
	{
	  {{1.8326, 1.8326, 1.8326},
	   {1.8326, 1.8326, 1.8326},
	   {1.8326, 1.8326, 1.8326}},
	  
	  {{1.8326, 1.8326, 1.8326},
	   {1.8326, 1.8326, 1.8326},
	   {1.8326, 1.8326, 1.8326}},
	  
	  {{1.8326, 1.8326, 1.8326},
	   {1.8326, 1.8326, 1.8326},
	   {1.8326, 1.8326, 1.8326}}	  
	},
	{
	  {{1.8326, 1.8326, 1.8326},
	   {1.8326, 1.8326, 1.8326},
	   {1.8326, 1.8326, 1.8326}},
	  
	  {{1.8326, 1.8326, 1.8326},
	   {1.8326, 1.8326, 1.8326},
	   {1.8326, 1.8326, 1.8326}},
	  
	  {{1.8326, 1.8326, 1.8326},
	   {1.8326, 1.8326, 1.8326},
	   {1.8326, 1.8326, 1.8326}}
	}
      };
    
    template <class BLNParticleInfo, class FT>
    const FT T_Potential_energy_parameters_BLN<BLNParticleInfo, FT>::torsion_angle_force_constant = 0;

    //ljrepnn = 0
    //ljrepll = 2/3
    //ljrepbb = -1
    template <class BLNParticleInfo, class FT>
    const FT T_Potential_energy_parameters_BLN<BLNParticleInfo, FT>::Lennard_Jones_attractive_constants
    [BLNParticleInfo::NB_PARTICLE_TYPES][BLNParticleInfo::NB_PARTICLE_TYPES] =
      {
	{-1.  , 2./3., 0.},
	{2./3., 2./3., 0.},
	{0.   , 0.   , 0.}
      };
    
    //ljrepnn = 1
    //ljrepll = 2/3
    //ljrepbb = 1
    template <class BLNParticleInfo, class FT>
    const FT T_Potential_energy_parameters_BLN<BLNParticleInfo, FT>::Lennard_Jones_repulsive_constants
    [BLNParticleInfo::NB_PARTICLE_TYPES][BLNParticleInfo::NB_PARTICLE_TYPES] =
      {
	{1.   , 2./3., 1.},
	{2./3., 2./3., 1.},
	{1.   , 1.   , 1.}	
      };

  }//end namespace Models

}//end namespace SBL

#endif
