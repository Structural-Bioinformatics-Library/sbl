#include <CGAL/Cartesian.h>
#include <SBL/Models/BLN_conformation.hpp>
#include <SBL/Models/Elevated_sample.hpp>
#include <SBL/Models/Sample_manipulators.hpp>
#include <SBL/Modules/Module_based_workflow.hpp>

template <class FT>
class T_Landscape_explorer_parameters_default : public SBL::IO::Loader_base
{

public:

  typedef T_Landscape_explorer_parameters_default<FT> Self;

  typedef SBL::IO::Loader_base                        Base;
  
private:

  static FT     s_temperature;

  static FT     s_lambda_Tmf;

  static FT     s_displace_delta;
  
public:

  inline boost::program_options::options_description add_options(void)const
  {
      boost::program_options::options_description options("Landscape Explorer Parameters");

      options.add_options()
	("temperature", boost::program_options::value<FT>(&Self::s_temperature)->default_value(0), "Initial temperature to start with.")
	("lambda-Tmf", boost::program_options::value<FT>(&Self::s_lambda_Tmf)->default_value(1), "Multiplicative factor for adjusting the temperature.")
	("displace-delta", boost::program_options::value<FT>(&Self::s_displace_delta)->default_value(1), "Radius of the sphere from which a sample is extended.");

      return options;
  }

  inline bool load(bool verbose, std::ostream& out)
  {
    return true;
  }

  inline bool check_options(std::string& message)const
  {
    return true;
  }

  inline std::string get_name(void)const
  {
    return "Landscape_explorer";
  }

  inline std::string get_output_prefix(void)const
  {
    return "";
  }

  template <class SampledLandscapeDS>
  inline static const FT& get_temperature(SampledLandscapeDS& landscape)
  {
    return Self::s_temperature;
  }
  template <class SampledLandscapeDS>
  inline static void set_temperature(SampledLandscapeDS& landscape, const FT& temperature)
  {
    Self::s_temperature = temperature;
  }
  template <class SampledLandscapeDS>
  inline static const FT& get_lambda_Tmf(SampledLandscapeDS& landscape)
  {
    return Self::s_lambda_Tmf;
  }
  template <class SampledLandscapeDS>
  inline static void set_lambda_Tmf(SampledLandscapeDS& landscape, const FT& lambda_Tmf)
  {
    Self::s_lambda_Tmf = lambda_Tmf;
  }
  template <class SampledLandscapeDS>
  inline static const FT& get_displace_delta(SampledLandscapeDS& landscape)
  {
    return Self::s_displace_delta;
  }
  template <class SampledLandscapeDS>
  inline static void set_displace_delta(SampledLandscapeDS& landscape, const FT& displace_delta)
  {
    Self::s_displace_delta = displace_delta;
  }

};//end class T_Landscape_explorer_parameters_default

//Implementation

template <class FT>
FT T_Landscape_explorer_parameters_default<FT>::s_temperature = 0;

template <class FT>
FT T_Landscape_explorer_parameters_default<FT>::s_lambda_Tmf = 1;

template <class FT>
FT T_Landscape_explorer_parameters_default<FT>::s_displace_delta = 1;
