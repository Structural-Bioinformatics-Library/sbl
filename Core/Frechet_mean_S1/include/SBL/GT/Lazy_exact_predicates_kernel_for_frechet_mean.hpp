// Copyright (c) 2008-2018 Inria Sophia Antipolis - Méditerranée (France).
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
// Author(s)     : Timothee O'Donnel <timothee.o-donnell@inria.fr>
//
//
#include <CGAL/Gmpfr.h>
#define CGAL_USE_MPFI 1
#include <CGAL/Gmpfi.h>
#include <CGAL/Interval_nt.h>
#define CORE_LEVEL 4
#include <CGAL/CORE/CORE.h>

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
  class Lazy_exact_predicates_kernel_for_frechet_mean;
  class Interval_too_wide;
  class Sign;
  class Lazy_exact_predicates_kernel_for_frechet_mean
  {
      public:
    typedef Lazy_exact_predicates_kernel_for_frechet_mean self;
    typedef CGAL::Interval_nt<true> FT;
    typedef CGAL::Uncertain<bool> Uncertain;
    class Multiply_by_pi;
    class Compare_Fp;
    class Sign;
    class Interval_too_wide;
  };
  class Lazy_exact_predicates_kernel_for_frechet_mean::Interval_too_wide{

      //Functors
      public:

#ifdef EXPERIMENTS
      bool operator ()(const Lazy_exact_predicates_kernel_for_frechet_mean::FT& theta_r,const Lazy_exact_predicates_kernel_for_frechet_mean::FT& theta_l,const Lazy_exact_predicates_kernel_for_frechet_mean::FT& theta_i_minus_1,const Lazy_exact_predicates_kernel_for_frechet_mean::FT& theta_i,const std::vector<bool>& left_turns,const Elementary_interval_type& algebraic,const Lazy_exact_predicates_kernel_for_frechet_mean::FT& tau,unsigned & n_ref,std::vector<unsigned>& ref_num){
#else
      bool operator ()(const Lazy_exact_predicates_kernel_for_frechet_mean::FT& theta_r,const Lazy_exact_predicates_kernel_for_frechet_mean::FT& theta_l,const Lazy_exact_predicates_kernel_for_frechet_mean::FT& theta_i_minus_1,const Lazy_exact_predicates_kernel_for_frechet_mean::FT& theta_i,const std::vector<bool>& left_turns,const Elementary_interval_type& algebraic,const Lazy_exact_predicates_kernel_for_frechet_mean::FT& tau){
#endif
          bool too_wide=false;
          double dtau=CGAL::to_double(tau);
          if(theta_r.inf()-theta_l.sup()>dtau){
                too_wide=true;
                return too_wide;
          }
          else if(theta_r.sup()-theta_l.inf()<=dtau){
                too_wide=false;
                return too_wide;
          }
          else if(algebraic==EIT_algebraic){
                mp_prec_t precision=64+left_turns.size();
                CGAL::Gmpfi theta_r_gmpfi(CGAL::to_double(theta_i),precision);
                CGAL::Gmpfi theta_l_gmpfi(CGAL::to_double(theta_i_minus_1),precision);
                CGAL::Gmpfi theta_c_gmpfi=CGAL::Gmpfi::sub(theta_r_gmpfi,theta_l_gmpfi)/2;
                theta_c_gmpfi=CGAL::Gmpfi::add(theta_c_gmpfi,theta_l_gmpfi);
                for(unsigned i=0;i<left_turns.size();i++){
                    if(left_turns[i]){
                        theta_r_gmpfi=theta_c_gmpfi;
                    }
                    else{
                        theta_l_gmpfi=theta_c_gmpfi;
                    }
                    theta_c_gmpfi=CGAL::Gmpfi::sub(theta_r_gmpfi,theta_l_gmpfi)/2;
                    theta_c_gmpfi=CGAL::Gmpfi::add(theta_c_gmpfi,theta_l_gmpfi);
                }
                if(theta_r.inf()-theta_l.sup()>dtau){
                      too_wide=true;
                      return too_wide;
                }
                else{
                      too_wide=false;
                      return too_wide;
                }
          }
          else{

#ifdef EXPERIMENTS
              n_ref+=1;
              ref_num.push_back(0);
#endif
              mp_prec_t precision=64;
              bool too_wide_answered=false;
              while(!too_wide_answered){
#ifdef EXPERIMENTS
                  ref_num[ref_num.size()-1]+=1;
#endif
                  precision*=2;
                  CGAL::Gmpfi theta_r_gmpfi(CGAL::to_double(theta_i),precision);
                  CGAL::Gmpfi theta_l_gmpfi(CGAL::to_double(theta_i_minus_1),precision);
                  CGAL::Gmpfi theta_c_gmpfi=CGAL::Gmpfi::sub(theta_r_gmpfi,theta_l_gmpfi)/2;
                  theta_c_gmpfi=CGAL::Gmpfi::add(theta_c_gmpfi,theta_l_gmpfi);
                  for(unsigned i=0;i<left_turns.size();i++){
                      if(left_turns[i]){
                          theta_r_gmpfi=theta_c_gmpfi;
                      }
                      else{
                          theta_l_gmpfi=theta_c_gmpfi;
                      }
                      theta_c_gmpfi=CGAL::Gmpfi::sub(theta_r_gmpfi,theta_l_gmpfi)/2;
                      theta_c_gmpfi=CGAL::Gmpfi::add(theta_c_gmpfi,theta_l_gmpfi);
                  }
                  if(theta_r_gmpfi.inf()-theta_l_gmpfi.sup()>dtau){
                        too_wide=true;
                        return too_wide;
                  }
                  else if(theta_r_gmpfi.sup()-theta_l_gmpfi.inf()<=dtau){
                        too_wide=false;
                        return too_wide;
                  }
              }
          }
          return too_wide;
      }
  };
  class Lazy_exact_predicates_kernel_for_frechet_mean::Sign{
  private:
      typedef CORE::Expr Expr;

      //Functors
      public:

#ifdef EXPERIMENTS
      sign_type operator ()(const Lazy_exact_predicates_kernel_for_frechet_mean::FT& derivative,const Lazy_exact_predicates_kernel_for_frechet_mean::FT& theta,const std::vector<std::pair<Lazy_exact_predicates_kernel_for_frechet_mean::FT,Theta_flag>>& THETA,const std::vector<Lazy_exact_predicates_kernel_for_frechet_mean::FT>& weights,const int& p,const Elementary_interval_type& algebraic,unsigned& n_ref,std::vector<unsigned>& ref_num){
#else
      sign_type operator ()(const Lazy_exact_predicates_kernel_for_frechet_mean::FT& derivative,const Lazy_exact_predicates_kernel_for_frechet_mean::FT& theta,const std::vector<std::pair<Lazy_exact_predicates_kernel_for_frechet_mean::FT,Theta_flag>>& THETA,const std::vector<Lazy_exact_predicates_kernel_for_frechet_mean::FT>& weights,const int& p,const Elementary_interval_type& algebraic){
#endif
          sign_type S;
          CGAL::Uncertain<bool> is_negative=derivative<0;
          CGAL::Uncertain<bool> is_positive=derivative>0;
          if(is_negative.inf() && is_negative.sup()){
                S=negative;
                return S;
          }
          else if(is_positive.inf() && is_positive.sup()){
              S=positive;
              return S;
          }
          else if(algebraic==EIT_algebraic){
                Expr Fpp_theta=0;
                Expr fi=0;
                Expr angular_dist=0;
                unsigned j=0;
                while(j<THETA.size() && CGAL::to_double(std::get<0>(THETA[j]))<CGAL::to_double(theta)){
                    if(std::get<1>(THETA[j])==FMS1_sp){
                        fi=Expr(CGAL::to_double(theta))-Expr(CGAL::to_double(std::get<0>(THETA[j])));
                        angular_dist=fi;
                        for(unsigned exponent=p-1;exponent>1;exponent--){
                            fi*=angular_dist;
                        }
                        fi=p*fi;
                        fi*=CGAL::to_double(weights[j]);
                        Fpp_theta+=Expr(CGAL::to_double(weights[j]))*fi;
                        j++;
                    }
                }
                while(j<THETA.size() && CGAL::to_double(std::get<0>(THETA[j]))>CGAL::to_double(theta)){
                    if(std::get<1>(THETA[j])==FMS1_sp){
                        fi=Expr(CGAL::to_double(std::get<0>(THETA[j])))-Expr(CGAL::to_double(theta));
                        angular_dist=fi;
                        for(unsigned exponent=p-1;exponent>1;exponent--){
                            fi*=angular_dist;
                        }
                        fi=-p*fi;
                        fi*=CGAL::to_double(weights[j]);
                        Fpp_theta+=Expr(CGAL::to_double(weights[j]))*fi;
                        j++;
                    }
                }

                if(Fpp_theta>0){
                    S=positive;
                    return S;
                }
                else if(Fpp_theta<0){
                    S=negative;
                    return S;
                }
                else{
                    S=null;
                    return S;
                }
          }
          else{

#ifdef EXPERIMENTS
              n_ref+=1;
              ref_num.push_back(0);
#endif
              bool undecided=true;
              mp_prec_t precision=64;//corresponds to double precision
              while(undecided){

#ifdef EXPERIMENTS
                  ref_num[ref_num.size()-1]+=1;
#endif
                    precision*=2;
                    CGAL::Gmpfr left(theta.inf(),precision);
                    CGAL::Gmpfr right(theta.sup(),precision);
                    CGAL::Gmpfi theta_mpfi(left,right,precision);
                    CGAL::Gmpfi Fpp_theta(0,precision);
                    refine_derivative(Fpp_theta,theta_mpfi,THETA,weights,p,precision);
                    // std::pair<double,double> t=Fpp_theta.to_interval();
                    if(Fpp_theta.inf()<0 && Fpp_theta.sup()<0){
                        S=negative;
                        return S;
                    }
                    else if(Fpp_theta.inf()>0 && Fpp_theta.sup()>0){
                        S=positive;
                        return S;
                    }
                    else if(Fpp_theta.inf()==Fpp_theta.sup()){
                        S=null;
                        return S;
                    }
              }
          }
      }
      private:

      void refine_derivative(CGAL::Gmpfi& Fpp_theta,CGAL::Gmpfi& theta_mpfi,const std::vector<std::pair<Lazy_exact_predicates_kernel_for_frechet_mean::FT,Theta_flag>>& THETA,const std::vector<Lazy_exact_predicates_kernel_for_frechet_mean::FT>& weights,int p,mp_prec_t precision){
          mpfi_t pi;
          mpfi_init2(pi, precision);
          mpfi_const_pi(pi);
          CGAL::Gmpfr left(&(pi->left),precision);
          CGAL::Gmpfr right(&(pi->right),precision);
          CGAL::Gmpfi Pi(left,right,precision);
          CGAL::Gmpfi two_Pi=2*Pi;
          std::vector<CGAL::Gmpfi> THETA_gmpfi(THETA.size()/2);
          std::vector<CGAL::Gmpfi> weights_gmpfi(THETA.size()/2);
          unsigned j=0;
          for(unsigned i=0;i<THETA.size();i++){
              if(std::get<1>(THETA[i])==FMS1_sp){
                  THETA_gmpfi[j]=CGAL::Gmpfi(CGAL::to_double(std::get<0>(THETA[i])),precision);
                  weights_gmpfi[j]=CGAL::Gmpfi(CGAL::to_double(weights[i]),precision);
                  j++;
              }
          }
          CGAL::Gmpfi fi(0,precision);
          CGAL::Gmpfi angular_dist(0,precision);
          for(j=0;j<THETA_gmpfi.size() && THETA_gmpfi[j].inf()<CGAL::Gmpfi::sub(theta_mpfi,Pi).inf();j++){
              fi=CGAL::Gmpfi::sub(theta_mpfi,THETA_gmpfi[j]);
              fi=CGAL::Gmpfi::sub(two_Pi,fi);
              angular_dist=fi;
              for(unsigned exponent=p-1;exponent>1;exponent--){
                  fi=CGAL::Gmpfi::mul(fi,angular_dist);
              }
              fi=-p*fi;
              fi=CGAL::Gmpfi::mul(fi,weights_gmpfi[j]);
              Fpp_theta=CGAL::Gmpfi::add(Fpp_theta,fi);
          }
          while(j<THETA_gmpfi.size() && THETA_gmpfi[j].inf()<theta_mpfi.inf()){
              fi=CGAL::Gmpfi::sub(theta_mpfi,THETA_gmpfi[j]);
              angular_dist=fi;
              for(unsigned exponent=p-1;exponent>1;exponent--){
                  fi=CGAL::Gmpfi::mul(fi,angular_dist);
              }
              fi=p*fi;
              fi=CGAL::Gmpfi::mul(fi,weights_gmpfi[j]);
              Fpp_theta=CGAL::Gmpfi::add(Fpp_theta,fi);
              j++;
          }
          while(j<THETA_gmpfi.size() && THETA_gmpfi[j].inf()<CGAL::Gmpfi::add(theta_mpfi,Pi).inf()){
              fi=CGAL::Gmpfi::sub(THETA_gmpfi[j],theta_mpfi);
              angular_dist=fi;
              for(unsigned exponent=p-1;exponent>1;exponent--){
                  fi=CGAL::Gmpfi::mul(fi,angular_dist);
              }
              fi=-p*fi;
              fi=CGAL::Gmpfi::mul(fi,weights_gmpfi[j]);
              Fpp_theta=CGAL::Gmpfi::add(Fpp_theta,fi);
              j++;
          }
          while(j<THETA_gmpfi.size()){
              fi=CGAL::Gmpfi::sub(THETA_gmpfi[j],theta_mpfi);
              fi=CGAL::Gmpfi::sub(two_Pi,fi);
              angular_dist=fi;
              for(unsigned exponent=p-1;exponent>1;exponent--){
                  fi=CGAL::Gmpfi::mul(fi,angular_dist);
              }
              fi=p*fi;
              fi=CGAL::Gmpfi::mul(fi,weights_gmpfi[j]);
              Fpp_theta=CGAL::Gmpfi::add(Fpp_theta,fi);
              j++;
          }
          mpfi_clear(pi);
      }
  };
  class Lazy_exact_predicates_kernel_for_frechet_mean::Compare_Fp{
  private:
      typedef CORE::Expr Expr;

      //Functors
      public:

#ifdef EXPERIMENTS
      bool operator ()(const Lazy_exact_predicates_kernel_for_frechet_mean::FT& Fptheta1,const Lazy_exact_predicates_kernel_for_frechet_mean::FT& Fptheta2,const Lazy_exact_predicates_kernel_for_frechet_mean::FT& theta1,const Lazy_exact_predicates_kernel_for_frechet_mean::FT& theta2,const std::vector<std::pair<Lazy_exact_predicates_kernel_for_frechet_mean::FT,Theta_flag>>& THETA,const std::vector<Lazy_exact_predicates_kernel_for_frechet_mean::FT>& weights,const int& p,const Elementary_interval_type& algebraic,unsigned& n_ref,std::vector<unsigned>& ref_num){
#else
      bool operator ()(const Lazy_exact_predicates_kernel_for_frechet_mean::FT& Fptheta1,const Lazy_exact_predicates_kernel_for_frechet_mean::FT& Fptheta2,const Lazy_exact_predicates_kernel_for_frechet_mean::FT& theta1,const Lazy_exact_predicates_kernel_for_frechet_mean::FT& theta2,const std::vector<std::pair<Lazy_exact_predicates_kernel_for_frechet_mean::FT,Theta_flag>>& THETA,const std::vector<Lazy_exact_predicates_kernel_for_frechet_mean::FT>& weights,const int& p,const Elementary_interval_type& algebraic){
#endif

          if(Fptheta1.inf() > Fptheta2.sup()){
                return true;
          }
          else if(Fptheta1.sup() < Fptheta2.inf()){
              return false;
          }
          else if(algebraic==EIT_algebraic){
                Expr Fp_theta1=0;
                Expr Fp_theta2=0;
                Expr fi=0;
                Expr angular_dist=0;
                unsigned j=0;
                while(j<THETA.size() && CGAL::to_double(std::get<0>(THETA[j]))<CGAL::to_double(theta1)){
                    if(std::get<1>(THETA[j])==FMS1_sp){
                        fi=Expr(CGAL::to_double(theta1))-Expr(CGAL::to_double(std::get<0>(THETA[j])));
                        angular_dist=fi;
                        for(unsigned exponent=p;exponent>1;exponent--){
                            fi*=angular_dist;
                        }
                        fi*=CGAL::to_double(weights[j]);
                        Fp_theta1+=Expr(CGAL::to_double(weights[j]))*fi;
                        j++;
                    }
                }
                while(j<THETA.size() && CGAL::to_double(std::get<0>(THETA[j]))>CGAL::to_double(theta1)){
                    if(std::get<1>(THETA[j])==FMS1_sp){
                        fi=Expr(CGAL::to_double(std::get<0>(THETA[j])))-Expr(CGAL::to_double(theta1));
                        angular_dist=fi;
                        for(unsigned exponent=p;exponent>1;exponent--){
                            fi*=angular_dist;
                        }
                        fi*=CGAL::to_double(weights[j]);
                        Fp_theta1+=Expr(CGAL::to_double(weights[j]))*fi;
                        j++;
                    }
                }
                j=0;
                while(j<THETA.size() && CGAL::to_double(std::get<0>(THETA[j]))<CGAL::to_double(theta2)){
                    if(std::get<1>(THETA[j])==FMS1_sp){
                        fi=Expr(CGAL::to_double(theta2))-Expr(CGAL::to_double(std::get<0>(THETA[j])));
                        angular_dist=fi;
                        for(unsigned exponent=p;exponent>1;exponent--){
                            fi*=angular_dist;
                        }
                        fi*=CGAL::to_double(weights[j]);
                        Fp_theta2+=Expr(CGAL::to_double(weights[j]))*fi;
                        j++;
                    }
                }
                while(j<THETA.size() && CGAL::to_double(std::get<0>(THETA[j]))>CGAL::to_double(theta2)){
                    if(std::get<1>(THETA[j])==FMS1_sp){
                        fi=Expr(CGAL::to_double(std::get<0>(THETA[j])))-Expr(CGAL::to_double(theta2));
                        angular_dist=fi;
                        for(unsigned exponent=p;exponent>1;exponent--){
                            fi*=angular_dist;
                        }
                        fi*=CGAL::to_double(weights[j]);
                        Fp_theta2+=Expr(CGAL::to_double(weights[j]))*fi;
                        j++;
                    }
                }

                if(Fp_theta1 > Fp_theta2){
                      return true;
                }
                else {
                    return false;
                }
          }
          else{

#ifdef EXPERIMENTS
              n_ref+=1;
              ref_num.push_back(0);
#endif
              bool undecided=true;
              mp_prec_t precision=64;//corresponds to double precision
              while(undecided){

#ifdef EXPERIMENTS
                  ref_num[ref_num.size()-1]+=1;
#endif
                    precision*=2;
                    CGAL::Gmpfr left1(theta1.inf(),precision);
                    CGAL::Gmpfr right1(theta1.sup(),precision);
                    CGAL::Gmpfi theta_mpfi1(left1,right1,precision);
                    CGAL::Gmpfr left2(theta2.inf(),precision);
                    CGAL::Gmpfr right2(theta2.sup(),precision);
                    CGAL::Gmpfi theta_mpfi2(left2,right2,precision);
                    CGAL::Gmpfi Fp_theta1(0,precision);
                    CGAL::Gmpfi Fp_theta2(0,precision);
                    refine_function(Fp_theta1,theta_mpfi1,THETA,weights,p,precision);
                    refine_function(Fp_theta2,theta_mpfi2,THETA,weights,p,precision);

                    if(Fp_theta1.inf() > Fp_theta2.sup()){
                          return true;
                    }
                    else if(Fp_theta1.sup() < Fp_theta2.inf()){
                        return false;
                    }
              }
          }
      }
      private:

      void refine_function(CGAL::Gmpfi& Fpp_theta,CGAL::Gmpfi& theta_mpfi,const std::vector<std::pair<Lazy_exact_predicates_kernel_for_frechet_mean::FT,Theta_flag>>& THETA,const std::vector<Lazy_exact_predicates_kernel_for_frechet_mean::FT>& weights,int p,mp_prec_t precision){
          mpfi_t pi;
          mpfi_init2(pi, precision);
          mpfi_const_pi(pi);
          CGAL::Gmpfr left(&(pi->left),precision);
          CGAL::Gmpfr right(&(pi->right),precision);
          CGAL::Gmpfi Pi(left,right,precision);
          CGAL::Gmpfi two_Pi=2*Pi;
          mpfi_clear(pi);
          std::vector<CGAL::Gmpfi> THETA_gmpfi(THETA.size()/2);
          std::vector<CGAL::Gmpfi> weights_gmpfi(THETA.size()/2);
          unsigned j=0;
          for(unsigned i=0;i<THETA.size();i++){
              if(std::get<1>(THETA[i])==FMS1_sp){
                  THETA_gmpfi[j]=CGAL::Gmpfi(CGAL::to_double(std::get<0>(THETA[i])),precision);
                  weights_gmpfi[j]=CGAL::Gmpfi(CGAL::to_double(weights[i]),precision);
                  j++;
              }
          }
          CGAL::Gmpfi fi(0,precision);
          CGAL::Gmpfi angular_dist(0,precision);
          for(j=0;j<THETA_gmpfi.size() && THETA_gmpfi[j].inf()<CGAL::Gmpfi::sub(theta_mpfi,Pi).inf();j++){
              fi=CGAL::Gmpfi::sub(theta_mpfi,THETA_gmpfi[j]);
              fi=CGAL::Gmpfi::sub(two_Pi,fi);
              angular_dist=fi;
              for(unsigned exponent=p;exponent>1;exponent--){
                  fi=CGAL::Gmpfi::mul(fi,angular_dist);
              }
              fi=CGAL::Gmpfi::mul(fi,weights_gmpfi[j]);
              Fpp_theta=CGAL::Gmpfi::add(Fpp_theta,fi);
          }
          while(j<THETA_gmpfi.size() && THETA_gmpfi[j].inf()<theta_mpfi.inf()){
              fi=CGAL::Gmpfi::sub(theta_mpfi,THETA_gmpfi[j]);
              angular_dist=fi;
              for(unsigned exponent=p;exponent>1;exponent--){
                  fi=CGAL::Gmpfi::mul(fi,angular_dist);
              }
              fi=CGAL::Gmpfi::mul(fi,weights_gmpfi[j]);
              Fpp_theta=CGAL::Gmpfi::add(Fpp_theta,fi);
              j++;
          }
          while(j<THETA_gmpfi.size() && THETA_gmpfi[j].inf()<CGAL::Gmpfi::add(theta_mpfi,Pi).inf()){
              fi=CGAL::Gmpfi::sub(THETA_gmpfi[j],theta_mpfi);
              angular_dist=fi;
              for(unsigned exponent=p;exponent>1;exponent--){
                  fi=CGAL::Gmpfi::mul(fi,angular_dist);
              }
              fi=CGAL::Gmpfi::mul(fi,weights_gmpfi[j]);
              Fpp_theta=CGAL::Gmpfi::add(Fpp_theta,fi);
              j++;
          }
          while(j<THETA_gmpfi.size()){
              fi=CGAL::Gmpfi::sub(THETA_gmpfi[j],theta_mpfi);
              fi=CGAL::Gmpfi::sub(two_Pi,fi);
              angular_dist=fi;
              for(unsigned exponent=p;exponent>1;exponent--){
                  fi=CGAL::Gmpfi::mul(fi,angular_dist);
              }
              fi=CGAL::Gmpfi::mul(fi,weights_gmpfi[j]);
              Fpp_theta=CGAL::Gmpfi::add(Fpp_theta,fi);
              j++;
          }
      }
  };
    class Lazy_exact_predicates_kernel_for_frechet_mean::Multiply_by_pi
    {

      //Functors
    
    public:

      inline CGAL::Interval_nt<true> operator()(int value)const
      {      
	CGAL::Protect_FPU_rounding<true> protector(CGAL_FE_TONEAREST);

	mpfi_t l, u, pi;
	mpfi_init2(l, 200);
	mpfi_init2(u, 200);
	mpfi_init2(pi, 200);
        mpfi_set_d(l, value);
        mpfi_set_d(u, value);
	mpfi_const_pi(pi);
	mpfi_mul(l, pi, l);
	mpfi_mul(u, pi, u);

	int cmp = mpfi_cmp(l, u);
        CGAL::Interval_nt<true> output
	  (cmp <= 0 ? mpfi_get_d(l) : mpfi_get_d(u),
	   cmp <= 0 ? mpfi_get_d(u) : mpfi_get_d(l));

	mpfi_clear(l);
	mpfi_clear(u);
	mpfi_clear(pi);

	return output;
      }

    };//end class Multiply_by_pi
  }
}

