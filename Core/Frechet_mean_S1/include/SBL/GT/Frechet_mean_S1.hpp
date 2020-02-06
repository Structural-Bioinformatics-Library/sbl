#ifndef SBL_GT_FRECHET_MEAN_S1_HPP
#define SBL_GT_FRECHET_MEAN_S1_HPP
#ifndef MATH_H
#define MATH_H
#include <math.h>
#endif
#ifndef TUPLE
#define TUPLE
#include <tuple>
#endif
#ifndef ALGORITHM
#define ALGORITHM
#include <algorithm>
#endif
#ifndef CMATH
#define CMATH
#include <cmath>
#endif
#ifndef CGAL_I_POWER_H
#define CGAL_I_POWER_H
#include <CGAL/ipower.h>
#endif

#ifndef BOOST_MATH_SPECIAL_FUNCTIONS_BINOMIAL_HPP
#define BOOST_MATH_SPECIAL_FUNCTIONS_BINOMIAL_HPP
#include <boost/math/special_functions/binomial.hpp>
#endif

#ifndef MAP
#define MAP
#include <map>
#endif


#ifndef NUMERIC
#define NUMERIC
#include <numeric>
#endif


#ifndef FRECHET_ENUMS
#define FRECHET_ENUMS
enum sign_type{positive,negative,null};
enum Theta_flag {FMS1_sp, FMS1_theta_minus,FMS1_theta_plus};
enum Elementary_interval_type {EIT_algebraic,EIT_transcendental};//Flag to determine if the stored coefficients to compute the derivative are algebraic or trancAngles_endental
#endif

namespace SBL
{

  namespace GT
  {


    template <class Kernel>
    class T_Frechet_mean_S1;
    template <class Kernel>
    class T_Frechet_mean_S1{
        typedef typename  Kernel::FT FT;
        typedef typename  std::vector<FT>::iterator Angular_iterator;
        typedef typename  std::vector<FT>::iterator Weights_iterator;
        typedef std::pair<FT,Theta_flag > Anotated_angle;

    private:
         int m_pi_counter;//tracks the number of times pi is involved in computing function and derivative
         typename Kernel::Multiply_by_pi by_pi;//Functor used to multiply by pi
         typename Kernel::Interval_too_wide too_wide;//Functor used to check size in binomial search
         typename Kernel::Sign Sign;//Functor used to determine the sign of derivatives
         std::vector<Anotated_angle> m_THETA;//Sample angles and antipodals to be sorted and processed
         std::vector<FT>    m_local_minimas;//Values of the p exponent distance function on roots
         std::vector<FT>    m_roots;// Roots of the derivative of p exponent distance function
         std::vector<FT>    m_weights;// Weigths of the individual distance functions
         int    m_npi;//buffer value to determine if a rationnal can be root around a specific value
         FT m_tau;//binary search cap
         bool m_root_remains;// boolean buffer to keep track of the presence of roots in an interval(only one root between two consecutive FMS1_theta_plus or minus)
         FT m_p_mean; //center minimizing p exponent distance function m_global_minimum on the circle
         FT m_global_minimum; //Minimum value of p exponent distance function on the circle
         FT m_r;//buffer for the value of F prime on the right Angles_end of intervals along the circle
         FT m_l;//buffer for the value of F prime on the left Angles_end of intervals along the circle
         std::vector<FT>    Constants_Fpp; //Constants used to compute the derivative of p exponent distance function
         std::vector<FT>    Constants_Fp; //Constants used to compute the p exponent distance function
         int index_current;//buffer index while iterating through m_THETA
         int m_p_exponent;//Exponent used to compute fuction
         void Updatecoefs(unsigned i);
         void Initialize_THETA(Angular_iterator Angles_begin,Angular_iterator Angles_end, Weights_iterator  Weights_begin,Weights_iterator Weights_end);
         void Initialize_tau();
         void Get_Fp_and_update(FT Angle);
         void Frechet_p_1();
         void Checkroots_p2(FT Thetha_i_minus_1, FT Thetha_i);
         void Checkroots_p3(FT Thetha_i_minus_1, FT Thetha_i, FT m_l);
         void Checkroots_p4(FT Thetha_i_minus_1, FT Thetha_i, FT m_l);
         void Checkroots(FT& Thetha_i_minus_1, FT& Thetha_i, Elementary_interval_type interval_type);
         FT Compute_P_theta_c(int k_i, int epsilon_i, FT a_i, int c,int p);
    public:
         T_Frechet_mean_S1(Angular_iterator Angles_begin,Angular_iterator Angles_end, Weights_iterator  Weights_begin,Weights_iterator Weights_end,int p);
         FT Get_p_mean(){return this->m_p_mean;}
         FT Get_global_minimum(){return this->m_global_minimum;}
         const std::vector<FT>& Get_roots(){return this->m_roots;}
         const std::vector<FT>& Get_local_minimas(){return this->m_local_minimas;}
         std::pair<Theta_flag,Theta_flag> Get_interval_type(){return this->m_Imin;}


    };
    template <class Kernel>
    T_Frechet_mean_S1<Kernel>::
    T_Frechet_mean_S1(Angular_iterator Angles_begin,Angular_iterator Angles_end, Weights_iterator  Weights_begin,Weights_iterator Weights_end,int p){

        /*This algorithm goes through the following steps
         * (1)Enriching the point vector with their oposite on the circle
         *  an initializing the constants to compute the function and it's derivative.
         * (Constants_Fpp and Constants_Fp)
         * (2)Sorting newly enriched vector
         * (3)Maintaining the constants stored in Constants_Fpp and Constants_Fp
         * (4)Identifying the intervals where the derivative vanishes
         * (5)Computing the unique root of F p 0 on such intervals
         * */

        int size=std::distance(Angles_begin, Angles_end);
        //FT Pi=by_pi(1);
        m_local_minimas.reserve(size);
        m_roots.reserve(size);
        m_weights.reserve(size);
        m_global_minimum=size*p*by_pi(1);
        m_THETA.resize(2*size);
        m_p_exponent=p;
        m_r=0;
        Elementary_interval_type Fpp_theta_interval_type=EIT_transcendental;
        Elementary_interval_type interval_borders_interval_type=EIT_transcendental;
        Constants_Fpp.resize(m_p_exponent,0);
        Constants_Fp.resize(m_p_exponent+1,0);


        //(1)Initialisation of m_THETA Constants_Fp and Constants_Fpp and Tau cap for binary search as well as (2)sorting THETA
        Initialize_THETA(Angles_begin,Angles_end,Weights_begin,Weights_end);
        if(p==1)
            Frechet_p_1();
        else{
            if(p>2){
                Initialize_tau();
            }
            FT f_prime_0=Constants_Fpp[0];
            m_l=f_prime_0;
            FT zero=0;
            //Check if a root remains in the first interval
            switch (Sign(f_prime_0,zero,m_THETA,m_weights,m_p_exponent,Fpp_theta_interval_type)) {
                case positive:
                    m_root_remains=false;
                    break;
                case null:
                    m_root_remains=false;
                    Get_Fp_and_update(std::get<0>(m_THETA[0]));
                    break;
                default:
                    m_root_remains=true;
                    break;
            }


            Anotated_angle buffer_angle=std::make_pair(0,FMS1_sp);
            // Now for all points in the created vecor,
            for(int i=0;i<m_THETA.size();i++){
                index_current=i;
                if(m_root_remains){
                    m_r=0;
                    for(int c=0;c<Constants_Fpp.size();c++)
                    m_r=m_r+Constants_Fpp[c]*CGAL::ipower(std::get<0>(m_THETA[i]),c);
                    if(m_pi_counter==0){
                        Fpp_theta_interval_type=EIT_algebraic;
                    }
                    else{
                        Fpp_theta_interval_type=EIT_transcendental;
                    }
                    switch (Sign(m_r,std::get<0>(m_THETA[i]),m_THETA,m_weights,m_p_exponent,Fpp_theta_interval_type)) {
                    case positive:
                        m_root_remains=false;
                        if(std::get<1>(m_THETA[i])!=FMS1_sp || m_pi_counter!=0 || std::get<1>(buffer_angle)!=FMS1_sp){
                            interval_borders_interval_type=EIT_transcendental;
                        }
                        else{
                            interval_borders_interval_type=EIT_algebraic;
                        }
                        Checkroots(std::get<0>(buffer_angle),std::get<0>(m_THETA[i]),interval_borders_interval_type);
                        break;
                    case null:
                        m_root_remains=false;
                        Get_Fp_and_update(std::get<0>(m_THETA[i]));
                        break;
                    }
                    m_l=0;
                }
                Updatecoefs(i);
                if(std::get<1>(m_THETA[i])!=FMS1_sp){
                    m_l=0;
                    for(int c=0;c<Constants_Fpp.size();c++)
                    m_l=m_l+Constants_Fpp[c]*CGAL::ipower(std::get<0>(m_THETA[i]),c);
                    Fpp_theta_interval_type=EIT_transcendental;
                    switch (Sign(m_l,std::get<0>(m_THETA[i]),m_THETA,m_weights,m_p_exponent,Fpp_theta_interval_type)) {
                        case negative:
                            m_root_remains=true;
                            break;
                        case null:
                            m_root_remains=false;
                            Get_Fp_and_update(std::get<0>(m_THETA[i]));
                    }
                }
                buffer_angle=m_THETA[i];

            }
            //Check last interval between last angle and 2pi
            if(m_root_remains){
                index_current=0;
                Fpp_theta_interval_type=EIT_transcendental;
                for(int c=0;c<Constants_Fpp.size();c++)
                m_r=m_r+Constants_Fpp[c]*CGAL::ipower(std::get<0>(m_THETA[0]),c);
                FT two_pi=by_pi(2);
                interval_borders_interval_type=EIT_transcendental;
                switch (Sign(m_r,two_pi,m_THETA,m_weights,m_p_exponent,Fpp_theta_interval_type)) {
                    case positive:
                        Checkroots(std::get<0>(m_THETA[m_THETA.size()]),two_pi,interval_borders_interval_type);
                        break;
                    case null:
                        Get_Fp_and_update(by_pi(2));
                        break;
                }
            }
        }
    }
    template <class Kernel>
    void
    T_Frechet_mean_S1<Kernel>::Initialize_THETA(Angular_iterator Angles_begin,Angular_iterator Angles_end, Weights_iterator  Weights_begin,Weights_iterator Weights_end){
        for(int i=0;Angles_begin!=Angles_end;Angles_begin++,Weights_begin++,i++){
            m_THETA[i*2]=std::make_pair(*Angles_begin,FMS1_sp);
            m_weights[i*2]=*Weights_begin;
            m_weights[i*2+1]=*Weights_begin;
            if(*Angles_begin<by_pi(1)){//In this case a point at value plus pi is stored in m_THETA to mark where the function and derivative will change
                m_THETA[i*2+1]=std::make_pair(*Angles_begin+by_pi(1),FMS1_theta_plus);
                for(int c=0;c<Constants_Fpp.size();c++){
                    Constants_Fpp[c]=Constants_Fpp[c]+this->Compute_P_theta_c(-m_p_exponent,-1,*Angles_begin,c,m_p_exponent-1);
                }
                for(int c=0;c<Constants_Fp.size();c++){
                    Constants_Fp[c]=Constants_Fp[c]+this->Compute_P_theta_c(1,-1,*Angles_begin,c,m_p_exponent);
                }
            }
            else{//In this case a point at value minus pi is stored in m_THETA to mark where the function and derivative will change
                m_pi_counter+=1;
                m_THETA[i*2+1]=std::make_pair(*Angles_begin-by_pi(1),FMS1_theta_minus);
                for(int c=0;c<Constants_Fpp.size();c++){
                    Constants_Fpp[c]=Constants_Fpp[c]+this->Compute_P_theta_c(m_p_exponent,1,by_pi(2)-*Angles_begin,c,m_p_exponent-1);
                }
                for(int c=0;c<Constants_Fp.size();c++){
                    Constants_Fp[c]=Constants_Fp[c]+this->Compute_P_theta_c(1,1,by_pi(2)-*Angles_begin,c,m_p_exponent);
                }
            }

        }

        //Sort the vector and weights
        std::vector<std::size_t> indices(m_THETA.size());
        std::stable_sort(indices.begin(), indices.end(), [&](std::size_t i, std::size_t j){ return std::get<0>(m_THETA[i]) < std::get<0>(m_THETA[j]); });
        std::stable_sort(m_THETA.begin(), m_THETA.end(),[](Anotated_angle const &a, Anotated_angle const &b) { return std::get<0>(a) < std::get<0>(b); });
        std::vector<bool> done(indices.size());
        //Sort the weights in the same way as the angles
        for(unsigned i=0;i<indices.size();i++){
            if (done[i])
            {
                continue;
            }
            done[i] = true;
            std::size_t prev_j = i;
            std::size_t j = indices[i];
            while (i != j)
            {
                std::swap(m_weights[prev_j], m_weights[j]);
                done[j] = true;
                prev_j = j;
                j = indices[j];
            }
        }
    }
    template <class Kernel>
    void
    T_Frechet_mean_S1<Kernel>::Frechet_p_1(){
        int fpp=m_THETA.size()/2-2*m_pi_counter;
        switch (m_THETA.size()%4) {
        case 0:
            for(int i=0;i<m_THETA.size();i++){
                switch (std::get<1>(m_THETA[i])) {
                case FMS1_sp:
                    fpp+=2;
                    for(int c=0;c<Constants_Fp.size();c++){
                        Constants_Fp[c]=Constants_Fp[c]-this->Compute_P_theta_c(1,-1,std::get<0>(m_THETA[i]),c,m_p_exponent);
                        Constants_Fp[c]=Constants_Fp[c]+this->Compute_P_theta_c(1,1,-std::get<0>(m_THETA[i]),c,m_p_exponent);
                    }
                    if(fpp==0){
                        Get_Fp_and_update(std::get<0>(m_THETA[i]));
                        if(i<m_THETA.size()-1)
                            m_roots.push_back(std::get<0>(m_THETA[i+1]));
                        else
                            m_roots.push_back(std::get<0>(m_THETA[0]));
                    }
                    break;
                default:
                    for(int c=0;c<Constants_Fp.size();c++){
                        Constants_Fp[c]=Constants_Fp[c]-this->Compute_P_theta_c(1,1,by_pi(1)-std::get<0>(m_THETA[i]),c,m_p_exponent);
                        Constants_Fp[c]=Constants_Fp[c]+this->Compute_P_theta_c(1,-1,by_pi(1)+std::get<0>(m_THETA[i]),c,m_p_exponent);
                    }
                    fpp+=-2;
                    break;
                }
            }
            break;
        default:
            for(int i=0;i<m_THETA.size();i++){
                switch (std::get<1>(m_THETA[i])) {
                case FMS1_sp:
                    fpp+=2;
                    for(int c=0;c<Constants_Fp.size();c++){
                        Constants_Fp[c]=Constants_Fp[c]-this->Compute_P_theta_c(1,-1,std::get<0>(m_THETA[i]),c,m_p_exponent);
                        Constants_Fp[c]=Constants_Fp[c]+this->Compute_P_theta_c(1,1,-std::get<0>(m_THETA[i]),c,m_p_exponent);
                    }
                    if(fpp==1){
                        Get_Fp_and_update(std::get<0>(m_THETA[i]));
                    }
                    break;
                default:
                    fpp+=-2;
                    for(int c=0;c<Constants_Fp.size();c++){
                        Constants_Fp[c]=Constants_Fp[c]-this->Compute_P_theta_c(1,1,by_pi(1)-std::get<0>(m_THETA[i]),c,m_p_exponent);
                        Constants_Fp[c]=Constants_Fp[c]+this->Compute_P_theta_c(1,-1,by_pi(1)+std::get<0>(m_THETA[i]),c,m_p_exponent);
                    }
                    break;
                }
            }
            break;
        }

    }
    template <class Kernel>
    void
    T_Frechet_mean_S1<Kernel>::Initialize_tau(){
        //Initialise Tau cap
        FT buffer_angle=0;
        FT buffercap;
        for(unsigned i=0;buffer_angle==0;i++) {

            if(std::get<1>(m_THETA[i])==FMS1_sp){
                buffer_angle=std::get<0>(m_THETA[i]);
                i++;
                for(i;i<m_THETA.size()==0;i++){
                    if(std::get<1>(m_THETA[i])==FMS1_sp){
                        buffercap=(std::get<0>(m_THETA[i])-buffer_angle)/10;
                        if(buffercap<m_tau)
                            m_tau=buffercap;
                        buffer_angle=std::get<0>(m_THETA[i]);
                    }
                }
            }
        }


        buffercap=(std::get<0>(m_THETA[0])-buffer_angle)/10;
        if(buffercap<m_tau)
            m_tau=buffercap;
        if(m_tau>M_PI/180)
            m_tau=M_PI/180;
    }

    template <class Kernel>
    void
    T_Frechet_mean_S1<Kernel>::Checkroots(FT& Thetha_i_minus_1, FT& Thetha_i, Elementary_interval_type interval_type){
        if(m_p_exponent==2){
            Checkroots_p2(Thetha_i_minus_1,Thetha_i);
        }
        else{
            FT Fpp_theta;
            FT theta_c;
            FT theta_r=Thetha_i;
            FT theta_l=Thetha_i_minus_1;
            //FT gap=by_pi(3);
            std::vector<bool> left_turns;
            while(too_wide(theta_r,theta_l,Thetha_i_minus_1,Thetha_i,left_turns,interval_type,m_tau)){
                Fpp_theta=0;
                theta_c=(theta_r-theta_l)/2+theta_l;
                for(int c=0;c<Constants_Fpp.size();c++){
                    Fpp_theta=Fpp_theta+Constants_Fpp[c]*CGAL::ipower(theta_c,c);
                }
                switch(Sign(Fpp_theta,theta_c,m_THETA,m_weights,m_p_exponent,interval_type)) {
                       case positive:
                            theta_l=theta_c;
                            left_turns.push_back(true);
                            break;
                       case negative:
                            theta_r=theta_c;
                            left_turns.push_back(false);
                            break;
                       case null:
                            theta_l=theta_c;
                            theta_r=theta_c;
                            break;
            }
                //gap=Thetha_i-Thetha_i_minus_1;
            }
            theta_c=(theta_r-theta_l)/2+theta_l;
            this->Get_Fp_and_update(theta_c);
        }
    }

    template <class Kernel>
    void
    T_Frechet_mean_S1<Kernel>::Updatecoefs(unsigned i){
        switch(std::get<1>(m_THETA[i])){
        case FMS1_sp:
            m_pi_counter+=-1;
            for(int c=0;c<Constants_Fpp.size();c++){
                Constants_Fpp[c]=Constants_Fpp[c]-this->Compute_P_theta_c(-m_p_exponent,-1,std::get<0>(m_THETA[i]),c,m_p_exponent-1);
                Constants_Fpp[c]=Constants_Fpp[c]+this->Compute_P_theta_c(m_p_exponent,1,-std::get<0>(m_THETA[i]),c,m_p_exponent-1);
                m_l=m_l+Constants_Fpp[c]*CGAL::ipower(std::get<0>(m_THETA[i]),c);
            }
            for(int c=0;c<Constants_Fp.size();c++){
                Constants_Fp[c]=Constants_Fp[c]-this->Compute_P_theta_c(1,-1,std::get<0>(m_THETA[i]),c,m_p_exponent);
                Constants_Fp[c]=Constants_Fp[c]+this->Compute_P_theta_c(1,1,-std::get<0>(m_THETA[i]),c,m_p_exponent);
            }
            break;

        default:
            m_pi_counter+=1;
            for(int c=0;c<Constants_Fpp.size();c++){
                Constants_Fpp[c]=Constants_Fpp[c]-this->Compute_P_theta_c(m_p_exponent,1,by_pi(1)-std::get<0>(m_THETA[i]),c,m_p_exponent-1);
                Constants_Fpp[c]=Constants_Fpp[c]+this->Compute_P_theta_c(-m_p_exponent,-1,by_pi(1)+std::get<0>(m_THETA[i]),c,m_p_exponent-1);
                m_l=m_l+Constants_Fpp[c]*CGAL::ipower(std::get<0>(m_THETA[i]),c);
            }
            for(int c=0;c<Constants_Fp.size();c++){
                Constants_Fp[c]=Constants_Fp[c]-this->Compute_P_theta_c(1,1,by_pi(1)-std::get<0>(m_THETA[i]),c,m_p_exponent);
                Constants_Fp[c]=Constants_Fp[c]+this->Compute_P_theta_c(1,-1,by_pi(1)+std::get<0>(m_THETA[i]),c,m_p_exponent);
            }
                break;
        }
    }
    template <class Kernel>
    void
    T_Frechet_mean_S1<Kernel>::Checkroots_p2(FT Thetha_i_minus_1,FT Thetha_i){

        this->Get_Fp_and_update(Thetha_i_minus_1-m_l/(m_r-m_l)*(Thetha_i-Thetha_i_minus_1));
    }

    template <class Kernel>
    void
    T_Frechet_mean_S1<Kernel>::Get_Fp_and_update(FT Angle){
        FT global_minimum_buffer=0;
        for(int c=0;c<Constants_Fp.size();c++)
            global_minimum_buffer=global_minimum_buffer+Constants_Fp[c]*CGAL::ipower(Angle,c);
        m_local_minimas.push_back(global_minimum_buffer);
        if(global_minimum_buffer<m_global_minimum){
            m_global_minimum=global_minimum_buffer;
        }
        m_roots.push_back(Angle);
    }
    template <class Kernel>
    typename T_Frechet_mean_S1<Kernel>::FT
    T_Frechet_mean_S1<Kernel>::Compute_P_theta_c(int k_i, int epsilon_i, FT a_i, int c, int p){
        FT P_theta_c= m_weights[index_current]*CGAL::ipower(epsilon_i,c)* boost::math::binomial_coefficient<double>((unsigned)p,(unsigned)c)*k_i*CGAL::ipower(a_i,p-c);
        return P_theta_c;
    }
  }
}

#endif
