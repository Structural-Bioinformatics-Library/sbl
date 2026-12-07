#include <CGAL/Gmpfr.h>
#include <CGAL/Gmpfi.h>
#include <CGAL/Interval_nt.h>
#include <CGAL/Interval_arithmetic.h>
#include <CGAL/Interval_arithmetic_impl.h>
#ifndef FRECHET_ENUMS
#define FRECHET_ENUMS
enum sign_type{positive,negative,null};
enum Theta_flag {FMS1_sp, FMS1_theta_minus,FMS1_theta_plus};
std::ostream& operator<<(std::ostream& out, const Theta_flag value){
    static std::map<Theta_flag, std::string> strings;
    if (strings.size() == 0){
#define INSERT_ELEMENT(p) strings[p] = #p
        INSERT_ELEMENT(FMS1_sp);
        INSERT_ELEMENT(FMS1_theta_minus);
        INSERT_ELEMENT(FMS1_theta_plus);
#undef INSERT_ELEMENT
    }
    return out << strings[value];
}
enum Elementary_interval_type {EIT_algebraic,EIT_transcendental};//Flag to determine if the stored coefficients to compute the derivative are algebraic or trancAngles_endental
#endif

namespace SBL
{

    namespace GT
    {
    class Inexact_predicates_kernel_for_frechet_mean;
    class Inexact_predicates_kernel_for_frechet_mean
    {
        public:

      typedef Inexact_predicates_kernel_for_frechet_mean self;
      typedef double FT;
      class Multiply_by_pi;
      class Compare_Fp;
      class Sign;
      class Interval_too_wide;
    };
    class Inexact_predicates_kernel_for_frechet_mean::Interval_too_wide{

        //Functors
        public:
#ifdef EXPERIMENTS
      bool operator ()(const Inexact_predicates_kernel_for_frechet_mean::FT& theta_r,const Inexact_predicates_kernel_for_frechet_mean::FT& theta_l,const Inexact_predicates_kernel_for_frechet_mean::FT& theta_i_minus_1,const Inexact_predicates_kernel_for_frechet_mean::FT& theta_i,const std::vector<bool>& left_turns,const Elementary_interval_type& algebraic,const Inexact_predicates_kernel_for_frechet_mean::FT& tau,unsigned & n_ref,std::vector<unsigned>& ref_num){
#else
      bool operator ()(const Inexact_predicates_kernel_for_frechet_mean::FT& theta_r,const Inexact_predicates_kernel_for_frechet_mean::FT& theta_l,const Inexact_predicates_kernel_for_frechet_mean::FT& theta_i_minus_1,const Inexact_predicates_kernel_for_frechet_mean::FT& theta_i,const std::vector<bool>& left_turns,const Elementary_interval_type& algebraic,const Inexact_predicates_kernel_for_frechet_mean::FT& tau){
#endif
          bool too_wide=false;
            if(theta_r-theta_l>tau){
                  too_wide=true;
                  return too_wide;
            }
            else{
                  too_wide=false;
                  return too_wide;
            }
        }
    };
    class Inexact_predicates_kernel_for_frechet_mean::Sign{

        //Functors
        public:
#ifdef EXPERIMENTS
      sign_type operator ()(const Inexact_predicates_kernel_for_frechet_mean::FT& derivative,const Inexact_predicates_kernel_for_frechet_mean::FT& theta,const std::vector<std::pair<Inexact_predicates_kernel_for_frechet_mean::FT,Theta_flag>>& THETA,const std::vector<Inexact_predicates_kernel_for_frechet_mean::FT>& weights,const int& p,const Elementary_interval_type& algebraic,unsigned& n_ref,std::vector<unsigned>& ref_num){
#else
      sign_type operator ()(const Inexact_predicates_kernel_for_frechet_mean::FT& derivative,const Inexact_predicates_kernel_for_frechet_mean::FT& theta,const std::vector<std::pair<Inexact_predicates_kernel_for_frechet_mean::FT,Theta_flag>>& THETA,const std::vector<Inexact_predicates_kernel_for_frechet_mean::FT>& weights,const int& p,const Elementary_interval_type& algebraic){
#endif
          sign_type S;
            if(derivative<0){
                  S=negative;
                  return S;
            }
            else if(derivative>0){
                S=positive;
                return S;
            }
            else{
                S=null;
                return S;
            }
        }
    };
    class Inexact_predicates_kernel_for_frechet_mean::Compare_Fp{
    private:

        //Functors
        public:

  #ifdef EXPERIMENTS
        bool operator ()(const Inexact_predicates_kernel_for_frechet_mean::FT& Fptheta1,const Inexact_predicates_kernel_for_frechet_mean::FT& Fptheta2,const Inexact_predicates_kernel_for_frechet_mean::FT& theta1,const Inexact_predicates_kernel_for_frechet_mean::FT& theta2,const std::vector<std::pair<Inexact_predicates_kernel_for_frechet_mean::FT,Theta_flag>>& THETA,const std::vector<Inexact_predicates_kernel_for_frechet_mean::FT>& weights,const int& p,const Elementary_interval_type& algebraic,unsigned& n_ref,std::vector<unsigned>& ref_num){
  #else
        bool operator ()(const Inexact_predicates_kernel_for_frechet_mean::FT& Fptheta1,const Inexact_predicates_kernel_for_frechet_mean::FT& Fptheta2,const Inexact_predicates_kernel_for_frechet_mean::FT& theta1,const Inexact_predicates_kernel_for_frechet_mean::FT& theta2,const std::vector<std::pair<Inexact_predicates_kernel_for_frechet_mean::FT,Theta_flag>>& THETA,const std::vector<Inexact_predicates_kernel_for_frechet_mean::FT>& weights,const int& p,const Elementary_interval_type& algebraic){
  #endif

            if(Fptheta1 > Fptheta2){
                  return true;
            }
            else{
                return false;
            }
        }
    };
      class Inexact_predicates_kernel_for_frechet_mean::Multiply_by_pi
      {

        //Functors

      public:

        inline Inexact_predicates_kernel_for_frechet_mean::FT operator()(int value)const
        {
          double output=M_PI*value;
          return output;
        }

      };//end class Multiply_by_pi
    }
  }
