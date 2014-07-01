#ifndef _SPACE_FILLING_MODEL_COARSE_GRAINING_SERIALIZATION_HPP_
#define _SPACE_FILLING_MODEL_COARSE_GRAINING_SERIALIZATION_HPP_

/**
   \file Space_filling_model_coarse_graining_serialization.hpp

   \brief Data structures for serializing the output of the applications
   \author Tom Dreyfus


 */

//List of classes
class Space_filling_model_coarse_graining_nested_balls;

/**
   \addPackageInternalComponent{Space_filling_model_coarse_graining, 

   \class  Space_filling_model_coarse_graining_nested_balls

   \brief Serialized data structure representing nested balls with an inner\, an outer and an interpolated radius.

   }
*/
class Space_filling_model_coarse_graining_nested_balls
{

  //Types

public:

  typedef Space_filling_model_coarse_graining_nested_balls Self;

  //! \name Attributes
  //! @{

private:

  //! x coordinate of the input 3D ball.
  double m_x;

  //! y coordinate of the input 3D ball.
  double m_y;

  //! z coordinate of the input 3D ball.
  double m_z;

  //! Inner radius of the input 3D ball.
  double m_inner;

  //! Outer radius of the input 3D ball.
  double m_outer;

  //! Interpolated radius of the input 3D ball.
  double m_interpolated;

  //! Tag checking that the input 3D ball has only an inner radius.
  bool   m_is_simple_ball;

  //! @}
  //! \name Constructors
  //! @{

public:
  
  //! Constructor initializing the coordinates, the inner, outer and interpolated radii.
  inline Space_filling_model_coarse_graining_nested_balls(double x, double y, double z, 
							  double inner, double outer, double interpolated);
  
  //! Constructor initializing the coordinates and the inner radius only.
  inline Space_filling_model_coarse_graining_nested_balls(double x, double y, double z, double inner);

  //! @}
  //! \name Serialization
  //! @{

public:

  friend class access;
      
  //! Serialize into an archive the ball with its possibly 3 radii.
  template<class Archive> inline void save(Archive& ar, const unsigned version)const;

  //! Load from an archive the ball with its possibly 3 radii. (Not implemented.)
  template<class Archive> inline void load(Archive& ar, const unsigned version);
            
  BOOST_SERIALIZATION_SPLIT_MEMBER();

  //! @}

};//end struct Space_filling_model_coarse_graining_nested_balls

//Implementation
  
Space_filling_model_coarse_graining_nested_balls::
Space_filling_model_coarse_graining_nested_balls(double x, double y, double z, 
						 double inner, double outer, double interpolated)
  : m_x(x), m_y(y), m_z(z),
    m_inner(inner),
    m_outer(outer),
    m_interpolated(interpolated),
    m_is_simple_ball(false)
{
}
  
Space_filling_model_coarse_graining_nested_balls::
Space_filling_model_coarse_graining_nested_balls(double x, double y, double z, double inner)
  : m_x(x), m_y(y), m_z(z),
    m_inner(inner),
    m_is_simple_ball(true)
{
}

template<class Archive>
void
Space_filling_model_coarse_graining_nested_balls::
save(Archive& ar, const unsigned version)const
{
  ar << boost::serialization::make_nvp("simple_ball", this->m_is_simple_ball);
  ar << boost::serialization::make_nvp("x", this->m_x);
  ar << boost::serialization::make_nvp("y", this->m_y);
  ar << boost::serialization::make_nvp("z", this->m_z);
  ar << boost::serialization::make_nvp("inner_radius", this->m_inner);
  if(!this->m_is_simple_ball)
    {
      ar << boost::serialization::make_nvp("outer_radius", this->m_outer);
      ar << boost::serialization::make_nvp("interpolated_radius", this->m_interpolated);
    }
}

template<class Archive>
void
Space_filling_model_coarse_graining_nested_balls::
load(Archive& ar, const unsigned version)
{
  assert(false);
}

#endif
