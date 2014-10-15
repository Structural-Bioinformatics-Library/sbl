#ifndef _SBL_MODELS_DEFAULT_RADII_FOR_PARTICLES_WITH_ANNOTATED_NAME_HPP_
#define _SBL_MODELS_DEFAULT_RADII_FOR_PARTICLES_WITH_ANNOTATED_NAME_HPP_


namespace SBL
{

  namespace Models
  {

    struct Default_radii_for_particles_with_annotated_name
    {
      template <class Map>
      inline void operator()(Map& radii_map)const
      {
	radii_map["Cali"] = 1.87;
	radii_map["Caro"] = 1.76;
	radii_map["Cpep"] = 1.76;
	radii_map["Naro"] = 1.65;
	radii_map["Nhbd"] = 1.65;
	radii_map["NchP"] = 1.50;
	radii_map["Ohbd"] = 1.4;
	radii_map["Opep"] = 1.4;
	radii_map["OchM"] = 1.4;
	radii_map["Owat"] = 1.4;
	radii_map["Sh"]   = 1.85;
	radii_map["Pdna"] = 1.9;
	radii_map["Opd"]  = 1.4;
	radii_map["Orib"] = 1.4;
	radii_map["Unk"]  = 2.0;
      }
    };

  }

}

#endif
