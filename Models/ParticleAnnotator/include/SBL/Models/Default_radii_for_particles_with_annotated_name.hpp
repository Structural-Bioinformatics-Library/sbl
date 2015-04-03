// Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed, 
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt). 
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                
//                
#ifndef _SBL_MODELS_DEFAULT_RADII_FOR_PARTICLES_WITH_ANNOTATED_NAME_HPP_
#define _SBL_MODELS_DEFAULT_RADII_FOR_PARTICLES_WITH_ANNOTATED_NAME_HPP_


namespace SBL
{

  namespace Models
  {

    //! Default radii for atoms and pseudo-atoms as residues.
    class Default_radii_for_particles_with_annotated_name
    {
    public:

      //! Set the input map with the radii, following the annotated name (either for atoms or residues)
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

	radii_map["ALA"]  = 2.75;
	radii_map["VAL"]  = 3.25;
	radii_map["LEU"]  = 3.45;
	radii_map["ILE"]  = 3.45;
	radii_map["CYS"]  = 2.95;
	radii_map["MET"]  = 3.4; 
	radii_map["MSE"]  = 3.4;  
	radii_map["PRO"]  = 3.15;
	radii_map["PHE"]  = 3.675;
	radii_map["TYR"]  = 3.7;
	radii_map["TRP"]  = 3.85;
	radii_map["ASP"]  = 3.15;
	radii_map["ASN"]  = 3.2;
	radii_map["GLU"]  = 3.35;
	radii_map["GLN"]  = 3.35;
	radii_map["HIS"]  = 3.4;
	radii_map["SER"]  = 2.85;
	radii_map["THR"]  = 3.15;
	radii_map["ARG"]  = 3.675;
	radii_map["LYS"]  = 3.45;
	radii_map["GLY"]  = 2.5;
      }
    };

  }

}

#endif
