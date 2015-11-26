#ifndef _SBL_MODELS_SAMPLE_MANIPULATORS_HPP_
#define _SBL_MODELS_SAMPLE_MANIPULATORS_HPP_

/** \file Sample_manipulators.hpp
   \brief Static methods for manipulating samples.
   \author A. Roth and T. Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :  

   \li CGAL

   \li boost/serialization
*/

namespace SBL
{

  namespace Models
  {

    //List of methods

    //Accessing a sample, whatever it is.
    template <class SampleRep> static inline SampleRep& get_sample(SampleRep& sample);
    template <class SampleRep> static inline const SampleRep& get_sample(const SampleRep& sample);
    template <class SampleRep> static inline SampleRep& get_sample(SampleRep* sample);
    template <class SampleRep> static inline const SampleRep& get_sample(const SampleRep* sample);

    //Setting a sample to a default value.
    template <class SampleRep> static inline void default_sample(SampleRep& sample);
    template <class SampleRep> static inline void default_sample(SampleRep*& sample);

    template <class SampleRep> 
    static inline void make_sample(SampleRep& sample);
    template <class SampleRep> 
    static inline void make_sample(SampleRep*& sample);

    //Initalizing a sample with the input coordinates.
    template <class InputIterator, class SampleRep> 
    static inline void make_sample(unsigned dimension, InputIterator begin, InputIterator end, SampleRep& sample);
    template <class InputIterator, class SampleRep> 
    static inline void make_sample(unsigned dimension, InputIterator begin, InputIterator end, SampleRep*& sample);

    //Deleting a sample, and setting the default value.
    template <class SampleRep> static inline void delete_sample(SampleRep& sample);
    template <class SampleRep> static inline void delete_sample(SampleRep*& sample);

    //Implementation

    template <class SampleRep>
    static inline SampleRep& get_sample(SampleRep& sample)
    {
      return sample;
    }

    template <class SampleRep>
    static inline const SampleRep& get_sample(const SampleRep& sample)
    {
      return sample;
    }

    template <class SampleRep>
    static inline SampleRep& get_sample(SampleRep* sample)
    {
      assert(sample != NULL);
      return *sample;
    }

    template <class SampleRep>
    static inline const SampleRep& get_sample(const SampleRep* sample)
    {

      assert(sample != NULL);
      return *sample;
    }

    template <class SampleRep>
    static inline void default_sample(SampleRep& sample)
    {
      sample = SampleRep();
    }

    template <class SampleRep>
    static inline void default_sample(SampleRep*& sample)
    {
      sample = NULL;
    }

    template <class SampleRep>
    static inline void make_sample(SampleRep& sample)
    {
      sample = SampleRep();
    }

    template <class SampleRep>
    static inline void make_sample(SampleRep*& sample)
    {
      sample = new SampleRep();
    }

    template <class InputIterator, class SampleRep>
    static inline void make_sample(unsigned dimension, InputIterator begin, InputIterator end, SampleRep& sample)
    {
      sample = SampleRep(dimension, begin, end);
    }

    template <class InputIterator, class SampleRep>
    static inline void make_sample(unsigned dimension, InputIterator begin, InputIterator end, SampleRep*& sample)
    {
      sample = new SampleRep(dimension, begin, end);
    }

    template <class SampleRep>
    static inline void delete_sample(SampleRep& sample)
    {
      default_sample(sample);
    }

    template <class SampleRep>
    static inline void delete_sample(SampleRep*& sample)
    {
      if(sample != NULL)
	delete sample;
      default_sample(sample);
    }

  }//end namespace Models

}//end namespace SBL


#endif
