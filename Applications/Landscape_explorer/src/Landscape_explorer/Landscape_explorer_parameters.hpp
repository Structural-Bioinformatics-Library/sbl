#include <CGAL/Cartesian.h>
#include <SBL/Models/BLN_conformation.hpp>
#include <SBL/Models/Elevated_sample.hpp>
#include <SBL/Models/Sample_manipulators.hpp>
#include <SBL/Modules/Module_based_workflow.hpp>

template <class FT>
class T_Landscape_explorer_parameters_default : public SBL::Modules::Loader_base
{
private:
  FT            temperature;
  FT            lambda_Tmf;
  FT            displace_delta;
public:

  template <class SampledLandscapeDS>
  inline const FT& get_temperature(SampledLandscapeDS& landscape)const
  {
    return this->temperature;
  }
  template <class SampledLandscapeDS>
  inline void set_temperature(SampledLandscapeDS& landscape, const FT& temperature)
  {
    this->temperature = temperature;
  }
  template <class SampledLandscapeDS>
  inline const FT& get_lambda_Tmf(SampledLandscapeDS& landscape)const
  {
    return this->lambda_Tmf;
  }
  template <class SampledLandscapeDS>
  inline void set_lambda_Tmf(SampledLandscapeDS& landscape, const FT& lambda_Tmf)
  {
    this->lambda_Tmf = lambda_Tmf;
  }
  template <class SampledLandscapeDS>
  inline const FT& get_displace_delta(SampledLandscapeDS& landscape)const
  {
    return this->displace_delta;
  }
  template <class SampledLandscapeDS>
  inline void set_displace_delta(SampledLandscapeDS& landscape, const FT& displace_delta)
  {
    this->displace_delta = displace_delta;
  }

};
