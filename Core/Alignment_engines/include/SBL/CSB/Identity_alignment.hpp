// Copyright (c) 2008-2017 Inria Sophia Antipolis - Méditerranée (France).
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
// Author(s)     : Romain Tetley
//                 Frederic Cazals
// Contact       : sbl-contact@inria.fr
//                
//

#ifndef _SBL_CSB_IDENTITY_ALIGNMENT_HPP_
#define _SBL_CSB_IDENTITY_ALIGNMENT_HPP_

namespace SBL
{
  namespace CSB
  {

    template <class ParticleContainer> class T_Identity_alignment;

  
    template <class ParticleContainer>
    class T_Identity_alignment{
    public:
      
      typedef ParticleContainer                        Particle_container;
      
      typedef T_Identity_alignment<Particle_container> Self;
      
      //! The alignment engine requires a score type (even though a score doesn't make sense in this case)
      typedef unsigned                                 Score_type;
      
      public:
      
      inline T_Identity_alignment(void) {};

      	
      static void add_options(boost::program_options::options_description& options)
      {
      }

      template <class OutputIterator>
      inline Score_type operator()(const Particle_container& one, const Particle_container& two, OutputIterator out, unsigned verbose = 0, std::ostream& log = std::cout) const
      {
        Score_type score = 0;
        
        //Go through both structures
        for(std::size_t i = 0; i < one.size(); i++)
          {
            for(std::size_t j = 0; j < two.size(); j++)
              {
                // If it is the same residue
                if(one[i].residue_sequence_number() == two[j].residue_sequence_number())
                  {
                    *out = std::make_pair(i, j);
                    score++;
                    continue;
                  }
              }
          }
        return score;
      }

      // template <class OutputIterator>
      // inline Score_type operator()(const Particle_container& one, const Particle_container& two, OutputIterator out) const
      // {
      //   int i = 0;
      //   int j = 0;
      //   Score_type score = 0;
        
      //   //Go through both structures
      //   while(i < one.size() & j < two.size())
      //     {
      //       // If it is the same residue
      //       if(one[i].residue_sequence_number() == two[j].residue_sequence_number())
      //         {
      //           *out = std::make_pair(i, j);
      //           i++;
      //           j++;
      //           score++;
      //         }
            
      //       // If there is a gap in one of the structures
      //       else
      //         {
      //           while(one[i].residue_sequence_number() < two[j].residue_sequence_number())
      //             {
      //               //We have incremented to much
      //               if(i >= one.size()) break;
      //               i++;
      //             }
      //           // We have incremented to much
      //           if(i >= one.size()) break;
      //           while(two[j].residue_sequence_number() < one[i].residue_sequence_number())
      //             {
      //               //We have incremented to much
      //               if(j >= two.size()) break;
      //               j++;
      //             }
      //         }
      //     }
      //   return score;
      // }
      //
      inline void write_statistics(std::ostream& out_stats, std::ostream& out_scores) const
      {
        // Yet to implement.
        return;
      }

    };//end class T_Identity_alignment

  }//end namespace CSB

}//end namespace SBL

#endif
    
