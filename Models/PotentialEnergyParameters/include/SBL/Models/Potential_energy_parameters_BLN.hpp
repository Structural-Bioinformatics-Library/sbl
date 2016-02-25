#ifndef _SBL_MODELS_POTENTIAL_ENERGY_PARAMETERS_BLN_HPP_
#define _SBL_MODELS_POTENTIAL_ENERGY_PARAMETERS_BLN_HPP_


namespace SBL
{
  namespace Models
  {

    //This is for BLN, just as example. Later, we will need to replace

    //List of classes
    template <class FT> struct T_Potential_energy_parameters_BLN;
    
    template <class FT = double>
    class T_Potential_energy_parameters_BLN
    {

    public:
      
    //primary structure of BLN      
    enum Particle_name
      {
	B = 0,
	L = 1,
	N = 2,
	NB_PARTICLE_TYPES = 3
      };
      
      //secondary structure of BLN      
      enum Secondary_structure_name
	{
	  H = 0,
	  E = 1,
	  T = 2,
	  NB_SSE_TYPES = 3
	};
      
      //For bond length potential energy calculations
      static const FT equilibrium_bond_length[NB_PARTICLE_TYPES][NB_PARTICLE_TYPES];
      //name rk_r/2 in Wales code
      static const FT bond_length_force_constant;
      
      //For bond angle potential energy calculations
      static const FT equilibrium_bond_angle[NB_PARTICLE_TYPES][NB_PARTICLE_TYPES][NB_PARTICLE_TYPES];
      //name rk_theta/2 in Wales code
      static const FT bond_angle_force_constant;

      //For torsion angle potential energy calculations

      //Defines the four coefficients for each secondary structure
      //element.
      static const FT dihedral_coefficients[NB_SSE_TYPES][4];

      static const unsigned DIHEDRAL_DEGREE;
      
      //For torsion angle potential energy calculations
      static const FT equilibrium_torsion_angle[NB_PARTICLE_TYPES][NB_PARTICLE_TYPES][NB_PARTICLE_TYPES][NB_PARTICLE_TYPES];
      static const FT torsion_angle_force_constant;
      
      //For vdW potential energy calculations
      static const FT Lennard_Jones_attractive_constants[NB_PARTICLE_TYPES][NB_PARTICLE_TYPES];
      static const FT Lennard_Jones_repulsive_constants[NB_PARTICLE_TYPES][NB_PARTICLE_TYPES];
      
    };//end struct T_Potential_energy_parameters_BLN


    template <class FT>
    const FT T_Potential_energy_parameters_BLN<FT>::dihedral_coefficients[NB_SSE_TYPES][4] =
      {
	{1.2, 0, 1.2, 0},
	{1.2, 0, 1.2, 0},
	{0, 0, 0.2, 0}
      };
      
    template <class FT>
    const FT T_Potential_energy_parameters_BLN<FT>::equilibrium_bond_length
    [NB_PARTICLE_TYPES][NB_PARTICLE_TYPES] =
      {
	{1, 1, 1},
	{1, 1, 1},
	{1, 1, 1}
      };
    
    template <class FT>
    const FT T_Potential_energy_parameters_BLN<FT>::bond_length_force_constant = 231.2/2;
      
    template <class FT>
    const FT T_Potential_energy_parameters_BLN<FT>::equilibrium_bond_angle
    [NB_PARTICLE_TYPES][NB_PARTICLE_TYPES][NB_PARTICLE_TYPES] =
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

    template <class FT>
    const FT T_Potential_energy_parameters_BLN<FT>::bond_angle_force_constant = 20 / 2;
      
    template <class FT>
    const unsigned T_Potential_energy_parameters_BLN<FT>::DIHEDRAL_DEGREE = 3;
    
    template <class FT>
    const FT T_Potential_energy_parameters_BLN<FT>::equilibrium_torsion_angle
    [NB_PARTICLE_TYPES][NB_PARTICLE_TYPES][NB_PARTICLE_TYPES][NB_PARTICLE_TYPES] =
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
    
    template <class FT>
    const FT T_Potential_energy_parameters_BLN<FT>::torsion_angle_force_constant = 0;

    //ljrepnn = 0
    //ljrepll = 2/3
    //ljrepbb = -1
    template <class FT>
    const FT T_Potential_energy_parameters_BLN<FT>::Lennard_Jones_attractive_constants
    [NB_PARTICLE_TYPES][NB_PARTICLE_TYPES] =
      {
	{-1.  , 2./3., 0.},
	{2./3., 2./3., 0.},
	{0.   , 0.   , 0.}
      };
    
    //ljrepnn = 1
    //ljrepll = 2/3
    //ljrepbb = 1
    template <class FT>
    const FT T_Potential_energy_parameters_BLN<FT>::Lennard_Jones_repulsive_constants
    [NB_PARTICLE_TYPES][NB_PARTICLE_TYPES] =
      {
	{1.   , 2./3., 1.},
	{2./3., 2./3., 1.},
	{1.   , 1.   , 1.}	
      };

  }//end namespace Models

}//end namespace SBL

#endif
