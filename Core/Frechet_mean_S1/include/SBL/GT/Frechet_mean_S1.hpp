#ifndef SBL_GT_FRECHET_MEAN_S1_HPP
#define SBL_GT_FRECHET_MEAN_S1_HPP

// xfc useless: include guards are in these files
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

/** \file Frechet_mean.hpp
    \brief This class computes local and global minimums of the sum of p exponent distance function.
    \author Timothee O'Donnell
    \details
    <b>Namespace</b>: None\n

    <b>Dependency level</b>: 0\n

    <b>Dependency list</b>: None\n

    <b>External Dependency list</b> :

    \li mpfi
    \li mpfr
    \li GMP
    \li CGAL
*/

namespace SBL
{

  namespace GT
  {
  /**
     \sbl_add_package_main_class{Frechet_mean_S1, T_Frechet_mean_S1,
     This class computes local and global minimums of the sum of p exponent distance function.,
     \details This class computes local and global minimums of the sum of p exponent distance function.
     \tparam kernel specifiying predicates and number types (see SBL::GT::Lazy_interval_kernel_for_frechet_mean or SBL::GT::Real_value_kernel_for_frechet_mean)

     }
  */

    template <class Kernel>
    class T_Frechet_mean_S1;
    template <class Kernel>
    class T_Frechet_mean_S1{
        typedef typename  Kernel::FT FT;
        typedef typename  std::vector<FT>::iterator Angular_iterator;
        typedef typename  std::vector<FT>::iterator Weights_iterator;
        typedef std::pair<FT,Theta_flag > Anotated_angle;

    private:
        //! Buffer tracking the number of times pi is involved in computing function and derivative
         int m_pi_counter;

         //! Functor used to multiply by pi
         typename Kernel::Multiply_by_pi by_pi;

         //! Functor used to check size in binomial search
      //xfc what is too wide?
         typename Kernel::Interval_too_wide too_wide;

         //! Functor used to determine the sign of derivatives
      // xfc add prefix to Sign
         typename Kernel::Sign Sign;

         //! Sample angles and antipodals to be sorted and processed
      // xfc antipode / antipodal appears only once in the code !???
         std::vector<Anotated_angle> m_THETA;

         //! Values of the sum of p exponent distance on roots
      // xfc m_Fp_values_at_loc_mins
         std::vector<FT>    m_local_minimas;

         //! Roots of the derivative of sum of p exponent distance
         std::vector<FT>    m_roots;

         //!  Weigths of the individual p exponent distance in sum
         std::vector<FT>    m_weights;

         //! binary search cap
         FT m_tau;

         //! boolean buffer to keep track of the presence of roots in an interval(only one root between two consecutive FMS1_theta_plus or minus)
         bool m_root_remains;

         //! center minimizing sum of p exponent distance m_global_minimum on the circle
         FT m_p_mean;

         //! Minimum value of sum of p exponent distance on the circle
      // xfc m_Fp_global_min
         FT m_global_minimum;

         //! buffer for the value of F prime on the right end of intervals along the circle
      // xfc m_Fpp_r
         FT m_r;

         //! buffer for the value of F prime on the left end of intervals along the circle
      // xfc m_Fpp_l
         FT m_l;

        //! Binomial constants used to compute the derivative of sum of p exponent distance
         std::vector<FT>    Constants_Fpp;

         //! Binomial constants used to compute the sum of p exponent distance
         std::vector<FT>    Constants_Fp;


         //!buffer index used in various methods while iterating through m_THETA
         unsigned index_current;

         //! Exponent used to compute fuction
         int m_p_exponent;

         //! \fn void Updatecoefs()
         //! This method updates the coefficients used to compute the function and it's derivative
         void Updatecoefs();

         //! \fn void Initialize_THETA(Angular_iterator& Angles_begin,Angular_iterator& Angles_end, Weights_iterator&  Weights_begin,Weights_iterator& Weights_end)
         //! \brief This method loads the data member m_THETA and sorts it, as well as m_weights
         //! \param Angles_begin iterator on angular data set at the first angle
         //! \param Angles_end iterator used to terminate the iteration
         //! \param Weights_begin iterator on weights set at the first weight
         //! \param Weights_end iterator used to terminate the iteration
         void Initialize_THETA(Angular_iterator Angles_begin,Angular_iterator Angles_end, Weights_iterator  Weights_begin,Weights_iterator Weights_end);

         //! \fn void Initialize_tau()
         //! \brief This method sets the binary search cap
         void Initialize_tau();

         //! \fn void Get_Fp_and_update(const FT& Angle)
         //! \brief This method computes the sum of p exponent distance at a given minima and updates corresponding data members
         //! \param Angle angular value on wich a root is computed
         void Get_Fp_and_update(const FT& Angle);

         //! \fn void Frechet_p_1()
         //! \brief If p=1 this method will compute roots and minimas
      // xfc derived class for p=1 and p>1 ???
         void Frechet_p_1();

         //! \fn void Find_and_update_roots_p2(const FT Thetha_i_minus_1,const FT Thetha_i)
         //! \brief For p=2 the derivative is a polynomial p-1 meaning that finding roots is just a cross product
         //! \param Thetha_i_minus_1 Starting point of an interval in wich there is a root
         //! \param Thetha_i end point of an interval in wich there is a root
         void Find_and_update_roots_p2(const FT& Thetha_i_minus_1,const  FT& Thetha_i);

         //! \fn void Find_and_update_roots(FT& Thetha_i_minus_1, FT& Thetha_i, Elementary_interval_type interval_type)
         //! \brief Finds a root on an interval in wich there is a root and updates m_roots and m_minimas
         //! \param Thetha_i_minus_1 Starting point of an interval in wich there is a root
         //! \param Thetha_i end point of an interval in wich there is a root
         //! \param interval_type Specifies elemantary interval type
      // xfc why not use indices to avoid copying angles?
         void Find_and_update_roots(const FT& Thetha_i_minus_1,const  FT& Thetha_i,const  Elementary_interval_type& interval_type);

         //! \fn FT Compute_P_theta_c(int k_i, int epsilon_i, FT a_i, int c,int p)
         //! \brief Computes the contribution of a point to the one binomial constant used to compute the sum of p exponent distance
         //! \return contribution of a point to the one binomial constant
         FT Compute_P_theta_c(const int &k_i, const int &epsilon_i, const FT &a_i, const int &c, const int &p);
    public:

         //! \fn T_Frechet_mean_S1(Angular_iterator Angles_begin,Angular_iterator Angles_end, Weights_iterator  Weights_begin,Weights_iterator Weights_end,int p)
         //! \brief This algorithm goes through the following steps
         //! \brief (1)Enriching the point vector with their oposite on the circle
         //! \brief an initializing the constants to compute the function and it's derivative.
         //! \brief (Constants_Fpp and Constants_Fp)
         //! \brief (2)Sorting newly enriched vector
         //! \brief (3)Maintaining the constants stored in Constants_Fpp and Constants_Fp
         //! \brief (4)Identifying the intervals where the derivative vanishes
         //! \brief (5)Computing the unique root of F p 0 on such intervals
         //! \param Angles_begin iterator on angular data set at the first angle
         //! \param Angles_end iterator used to terminate the iteration
         //! \param Weights_begin iterator on weights set at the first weight
         //! \param Weights_end iterator used to terminate the iteration
         //! \param p p exponent value
         T_Frechet_mean_S1(Angular_iterator Angles_begin,Angular_iterator Angles_end, Weights_iterator  Weights_begin,Weights_iterator Weights_end,int p);

         //! \fn FT Get_p_mean()
         //! \brief Returns root corresponding to global minimum of sum of p exponent distance function
         //! \return Root corresponding to global minimum of sum of p exponent distance function
         FT Get_p_mean(){return this->m_p_mean;}

         //! \fn FT Get_global_minimum()
         //! \brief  Returns global minimum of sum of p exponent distance function
         //! \return Global minimum of sum of p exponent distance function
         FT Get_global_minimum(){return this->m_global_minimum;}

         //! \fn Get_roots()
         //! \brief Returns all roots of derivative of sum of p exponent distance function
         //! \return All roots of derivative of sum of p exponent distance function
         const std::vector<FT>& Get_roots(){return this->m_roots;}

         //! \fn Get_local_minimas()
         //! \brief Returns all minimums of sum of p exponent distance function
         //! \return All minimums of sum of p exponent distance function
         const std::vector<FT>& Get_local_minimas(){return this->m_local_minimas;}



    };
    template <class Kernel>
    T_Frechet_mean_S1<Kernel>::
    T_Frechet_mean_S1(Angular_iterator Angles_begin, Angular_iterator Angles_end, Weights_iterator Weights_begin, Weights_iterator Weights_end, int p){
      // xfc does not match the 5 steps in section 3.3
      // xfc one function per step?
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
        m_weights.resize(2*size);
        m_global_minimum=CGAL::ipower(by_pi(1),p);
        m_global_minimum*=size;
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
            for(unsigned i=0;i<m_THETA.size();i++){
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
                        Find_and_update_roots(std::get<0>(buffer_angle),std::get<0>(m_THETA[i]),interval_borders_interval_type);
                        break;
                    case null:
                        m_root_remains=false;
                        Get_Fp_and_update(std::get<0>(m_THETA[i]));
                        break;
                    }
                    m_l=0;
                }
                Updatecoefs();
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
                Fpp_theta_interval_type=EIT_transcendental;
                for(int c=0;c<Constants_Fpp.size();c++)
                m_r=f_prime_0;
                FT two_pi=by_pi(2);
                interval_borders_interval_type=EIT_transcendental;
                switch (Sign(m_r,two_pi,m_THETA,m_weights,m_p_exponent,Fpp_theta_interval_type)) {
                    case positive:
                        Find_and_update_roots(std::get<0>(m_THETA[m_THETA.size()-1]),two_pi,interval_borders_interval_type);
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
    T_Frechet_mean_S1<Kernel>::Initialize_THETA(Angular_iterator Angles_begin, Angular_iterator Angles_end, Weights_iterator Weights_begin, Weights_iterator Weights_end){
        for(int i=0;Angles_begin!=Angles_end;Angles_begin++,Weights_begin++,i++){
            m_THETA[i*2]=std::make_pair(*Angles_begin,FMS1_sp);
            index_current=i;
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
        std::iota(indices.begin(),indices.end(),0);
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
        m_tau=by_pi(2);
        //Initialise Tau cap
        FT buffer_angle=0;
        FT buffercap;
        for(unsigned i=0;i<m_THETA.size();i++){
            if(std::get<1>(m_THETA[i])==FMS1_sp){
                buffercap=(std::get<0>(m_THETA[i])-buffer_angle)/2;
                if(buffercap<m_tau)
                    m_tau=buffercap;
                buffer_angle=std::get<0>(m_THETA[i]);
            }
        }


        buffercap=(by_pi(2)-buffer_angle)/2;
        if(buffercap<m_tau)
            m_tau=buffercap;
        if(m_tau>M_PI/180)
            m_tau=M_PI/180;
    }

    template <class Kernel>
    void
    T_Frechet_mean_S1<Kernel>::Find_and_update_roots(const FT &Thetha_i_minus_1, const FT &Thetha_i, const Elementary_interval_type &interval_type){
        if(m_p_exponent==2){
            Find_and_update_roots_p2(Thetha_i_minus_1,Thetha_i);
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
                            theta_r=theta_c;
                            left_turns.push_back(true);
                            break;
                       case negative:
                            theta_l=theta_c;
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
    T_Frechet_mean_S1<Kernel>::Updatecoefs(){
        switch(std::get<1>(m_THETA[index_current])){
        case FMS1_sp:
            for(int c=0;c<Constants_Fpp.size();c++){
                Constants_Fpp[c]=Constants_Fpp[c]-this->Compute_P_theta_c(-m_p_exponent,-1,std::get<0>(m_THETA[index_current]),c,m_p_exponent-1);
                Constants_Fpp[c]=Constants_Fpp[c]+this->Compute_P_theta_c(m_p_exponent,1,-std::get<0>(m_THETA[index_current]),c,m_p_exponent-1);
                m_l=m_l+Constants_Fpp[c]*CGAL::ipower(std::get<0>(m_THETA[index_current]),c);
            }
            for(int c=0;c<Constants_Fp.size();c++){
                Constants_Fp[c]=Constants_Fp[c]-this->Compute_P_theta_c(1,-1,std::get<0>(m_THETA[index_current]),c,m_p_exponent);
                Constants_Fp[c]=Constants_Fp[c]+this->Compute_P_theta_c(1,1,-std::get<0>(m_THETA[index_current]),c,m_p_exponent);
            }
            break;
        case FMS1_theta_minus:
            m_pi_counter-=1;
        case FMS1_theta_plus:
            m_pi_counter+=1;
        default:
            for(int c=0;c<Constants_Fpp.size();c++){
                Constants_Fpp[c]=Constants_Fpp[c]-this->Compute_P_theta_c(m_p_exponent,1,by_pi(1)-std::get<0>(m_THETA[index_current]),c,m_p_exponent-1);
                Constants_Fpp[c]=Constants_Fpp[c]+this->Compute_P_theta_c(-m_p_exponent,-1,by_pi(1)+std::get<0>(m_THETA[index_current]),c,m_p_exponent-1);
                m_l=m_l+Constants_Fpp[c]*CGAL::ipower(std::get<0>(m_THETA[index_current]),c);
            }
            for(int c=0;c<Constants_Fp.size();c++){
                Constants_Fp[c]=Constants_Fp[c]-this->Compute_P_theta_c(1,1,by_pi(1)-std::get<0>(m_THETA[index_current]),c,m_p_exponent);
                Constants_Fp[c]=Constants_Fp[c]+this->Compute_P_theta_c(1,-1,by_pi(1)+std::get<0>(m_THETA[index_current]),c,m_p_exponent);
            }
                break;
        }
    }
    template <class Kernel>
    void
    T_Frechet_mean_S1<Kernel>::Find_and_update_roots_p2(const FT &Thetha_i_minus_1, const FT &Thetha_i){

        this->Get_Fp_and_update(Thetha_i_minus_1-m_l/(m_r-m_l)*(Thetha_i-Thetha_i_minus_1));
    }

    template <class Kernel>
    void
    T_Frechet_mean_S1<Kernel>::Get_Fp_and_update(const FT& Angle){
        FT global_minimum_buffer=0;
        for(int c=0;c<Constants_Fp.size();c++)
            global_minimum_buffer=global_minimum_buffer+Constants_Fp[c]*CGAL::ipower(Angle,c);
        m_local_minimas.push_back(global_minimum_buffer);
        if(global_minimum_buffer<m_global_minimum){
            m_global_minimum=global_minimum_buffer;
            m_p_mean=Angle;
        }
        m_roots.push_back(Angle);
    }
    template <class Kernel>
    typename T_Frechet_mean_S1<Kernel>::FT
    T_Frechet_mean_S1<Kernel>::Compute_P_theta_c(const int &k_i,const  int &epsilon_i,const  FT &a_i,const  int &c,const  int &p){
        FT P_theta_c= m_weights[index_current]*CGAL::ipower(epsilon_i,c)*boost::math::binomial_coefficient<double>((unsigned)p,(unsigned)c)*k_i*CGAL::ipower(a_i,p-c);
        return P_theta_c;
    }
  }
}

#endif
