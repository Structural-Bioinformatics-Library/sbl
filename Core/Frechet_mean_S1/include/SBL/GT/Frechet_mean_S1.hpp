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
// Author(s)     : Timothee O'Donnel <thimothee.odonnell@inria.fr>
//
//
#ifndef SBL_GT_FRECHET_MEAN_S1_HPP
#define SBL_GT_FRECHET_MEAN_S1_HPP


#include <math.h>
#include <tuple>
#include <algorithm>
#include <cmath>
#include <CGAL/ipower.h>
#include <boost/math/special_functions/binomial.hpp>
#include <map>
#include <numeric>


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

/** \file Frechet_mean_S1.hpp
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
     \tparam kernel specifiying predicates and number types (see SBL::GT::Inexact_predicates_kernel_for_frechet_mean or SBL::GT::Lazy_exact_predicates_kernel)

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
         typename Kernel::Multiply_by_pi f_by_pi;

         //! Functor used to check size in binomial search
         typename Kernel::Interval_too_wide f_interval_too_wide;

         //! Functor used to determine the sign of derivatives
         typename Kernel::Sign f_Fpp_sign;


         //! Functor used to compare two function values
         typename Kernel::Compare_Fp f_Fp_is_larger;

         //! Sample angles and antipodals to be sorted and processed
         std::vector<Anotated_angle> m_THETA;

         //! Values of the sum of p exponent distance on roots
         std::vector<FT>    m_loc_min_Fp;

         //! Roots of the derivative of sum of p exponent distance
         std::vector<FT>    m_loc_min_angle;

         //!  Weigths of the individual p exponent distance in sum
         std::vector<FT>    m_weights;

         //! binary search cap
         FT m_tau;

         //! Vector storing antipodal indices of angles in m_THETA
         std::vector<unsigned> m_antipodal_map;

         //! boolean buffer to keep track of the presence of roots in an interval(only one root between two consecutive FMS1_theta_plus or minus)
         bool m_root_remains;

         //! center minimizing sum of p exponent distance m_glob_min_Fp on the circle
         FT m_glob_min_angle;

         //! Minimum value of sum of p exponent distance on the circle
         FT m_glob_min_Fp;

         //! buffer for the value of F prime on the right end of intervals along the circle
         FT m_Fpp_r;

         //! buffer for the value of F prime on the left end of intervals along the circle
         FT m_Fpp_l;

        //! Binomial constants used to compute the derivative of sum of p exponent distance
         std::vector<FT>    m_polynomial_Fpp;

         //! Binomial constants used to compute the sum of p exponent distance
         std::vector<FT>    m_polynomial_Fp;


         //!buffer index used in various methods while iterating through m_THETA
         unsigned m_THETA_index;

         //! Exponent used to compute fuction
         int m_p_exponent;

         //! \fn void Updatecoefs()
         //! This method updates the coefficients used to compute the function and it's derivative
         void Updatecoefs();

         //! \fn void Initialize_THETA(Angular_iterator Angles_begin, Angular_iterator Angles_end, Weights_iterator Weights_begin, Weights_iterator Weights_end)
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
         void Frechet_p_1();


         //! \fn void Find_and_update_roots_p2(const FT &Thetha_i_minus_1, const FT &Thetha_i)
         //! \brief For p=2 the derivative is a polynomial p-1 meaning that finding roots is just a cross product
         //! \param Thetha_i_minus_1 Starting point of an interval in wich there is a root
         //! \param Thetha_i end point of an interval in wich there is a root
         void Find_and_update_roots_p2(const FT& Thetha_i_minus_1,const  FT& Thetha_i);

         //! \fn void Find_and_update_roots(const FT &Thetha_i_minus_1, const FT &Thetha_i, const Elementary_interval_type &interval_type)
         //! \brief Finds a root on an interval in wich there is a root and updates m_loc_min_angle and m_loc_min_Fp
         //! \param Thetha_i_minus_1 Starting point of an interval in wich there is a root
         //! \param Thetha_i end point of an interval in wich there is a root
         //! \param interval_type Specifies elemantary interval type
         void Find_and_update_roots(const FT& Thetha_i_minus_1,const  FT& Thetha_i,const  Elementary_interval_type& interval_type);


         //! \fn FT Compute_P_theta_c(const int &k_i, const int &epsilon_i, const FT &a_i, const int &c, const int &p)
         //! \brief Computes the contribution of a point to the one binomial constant used to compute the sum of p exponent distance
         //! \return contribution of a point to the one binomial constant
         FT Compute_P_theta_c(const int &k_i, const int &epsilon_i, const FT &a_i, const int &c, const int &p);
    public:

         //! \fn T_Frechet_mean_S1(Angular_iterator Angles_begin,Angular_iterator Angles_end, Weights_iterator  Weights_begin,Weights_iterator Weights_end,int p)
         //! \brief This algorithm goes through the following steps
         //! \brief (1)Enriching the point vector with their oposite on the circle
         //! \brief an initializing the constants to compute the function and it's derivative.
         //! \brief (m_polynomial_Fpp and m_polynomial_Fp)
         //! \brief (2)Sorting newly enriched vector
         //! \brief (3)Maintaining the constants stored in m_polynomial_Fpp and m_polynomial_Fp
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
         FT Get_p_mean(){return this->m_glob_min_angle;}

         //! \fn FT Get_global_minimum()
         //! \brief  Returns global minimum of sum of p exponent distance function
         //! \return Global minimum of sum of p exponent distance function
         FT Get_global_minimum(){return this->m_glob_min_Fp;}

         //! \fnconst std::vector<FT>& Get_roots()
         //! \brief Returns all roots of derivative of sum of p exponent distance function
         //! \return All roots of derivative of sum of p exponent distance function
         const std::vector<FT>& Get_roots(){return this->m_loc_min_angle;}

         //! \fn const std::vector<FT>& Get_local_minimas()
         //! \brief Returns all minimums of sum of p exponent distance function
         //! \return All minimums of sum of p exponent distance function
         const std::vector<FT>& Get_local_minimas(){return this->m_loc_min_Fp;}

#ifdef EXPERIMENTS
    private:
         std::pair<Theta_flag,Theta_flag> m_global_minima_interval_type;
         std::vector<std::pair<Theta_flag,Theta_flag>> m_roots_interval_types;
         unsigned m_n_ref;
         std::vector<unsigned> m_ref_num;
    public:
         const std::pair<Theta_flag,Theta_flag>& Get_global_minima_interval_type(){return this->m_global_minima_interval_type;}
         const std::vector<std::pair<Theta_flag,Theta_flag>>& Get_root_interval_types(){return this->m_roots_interval_types;}
         unsigned& Get_n_ref(){return this->m_n_ref;}
         const std::vector<unsigned>& Get_ref_num(){return this->m_ref_num;}
#endif



    };
    template <class Kernel>
    T_Frechet_mean_S1<Kernel>::
    T_Frechet_mean_S1(Angular_iterator Angles_begin, Angular_iterator Angles_end, Weights_iterator Weights_begin, Weights_iterator Weights_end, int p){
        /*This algorithm goes through the following steps
         * (0) Constructing m_THETA
         * (1)Sorting m_THETA and m_weights
         * For all elementary intervals:
         *      (2)Indentifying the intervals in which Fpp vanishes
         *      (3)Computing the unique root of Fpp on such intervals
         *      (4)Computing Fp at local minimum
         *      (5)Maintaining m_plynomial_Fpp and m_plynomial_Fp
         * */

        int size=std::distance(Angles_begin, Angles_end);
        m_loc_min_Fp.reserve(size);
        m_loc_min_angle.reserve(size);
        m_weights.resize(2*size);
        m_glob_min_Fp=CGAL::ipower(f_by_pi(1),p);
        m_glob_min_Fp*=size;
        m_THETA.resize(2*size);
        m_antipodal_map.resize(2*size);
        m_p_exponent=p;
        m_Fpp_r=0;
        Elementary_interval_type Fpp_theta_interval_type=EIT_transcendental;
        Elementary_interval_type interval_borders_interval_type=EIT_transcendental;
        m_polynomial_Fpp.resize(m_p_exponent,0);
        m_polynomial_Fp.resize(m_p_exponent+1,0);

#ifdef EXPERIMENTS
              m_n_ref=0;
#endif

        //(1)Initialisation of m_THETA m_polynomial_Fp and m_polynomial_Fpp and Tau cap for binary search as well as (2)sorting THETA
        Initialize_THETA(Angles_begin,Angles_end,Weights_begin,Weights_end);
        if(p==1)
            Frechet_p_1();
        else{
            if(p>2){
                Initialize_tau();
            }
            FT f_prime_0=m_polynomial_Fpp[0];
            m_Fpp_l=f_prime_0;
            FT zero=0;
            //Check if a root remains in the first interval
#ifdef EXPERIMENTS
            switch (f_Fpp_sign(f_prime_0,zero,m_THETA,m_weights,m_p_exponent,Fpp_theta_interval_type,m_n_ref,m_ref_num)) {
#else
            switch (f_Fpp_sign(f_prime_0,zero,m_THETA,m_weights,m_p_exponent,Fpp_theta_interval_type)) {
#endif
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
            for(unsigned i=1;i<m_THETA.size();i++){
                m_THETA_index=i;
                if(m_root_remains){
                    m_Fpp_r=0;
                    for(int c=0;c<m_polynomial_Fpp.size();c++)
                    m_Fpp_r=m_Fpp_r+m_polynomial_Fpp[c]*CGAL::ipower(std::get<0>(m_THETA[i]),c);
                    if(m_pi_counter==0){
                        Fpp_theta_interval_type=EIT_algebraic;
                    }
                    else{
                        Fpp_theta_interval_type=EIT_transcendental;
                    }

#ifdef EXPERIMENTS
                    switch (f_Fpp_sign(m_Fpp_r,std::get<0>(m_THETA[i]),m_THETA,m_weights,m_p_exponent,Fpp_theta_interval_type,m_n_ref,m_ref_num)) {
#else
                    switch (f_Fpp_sign(m_Fpp_r,std::get<0>(m_THETA[i]),m_THETA,m_weights,m_p_exponent,Fpp_theta_interval_type)) {
#endif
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
                    m_Fpp_l=0;
                }
                Updatecoefs();
                if(std::get<1>(m_THETA[i])!=FMS1_sp){
                    m_Fpp_l=0;
                    for(int c=0;c<m_polynomial_Fpp.size();c++)
                    m_Fpp_l=m_Fpp_l+m_polynomial_Fpp[c]*CGAL::ipower(std::get<0>(m_THETA[i]),c);
                    Fpp_theta_interval_type=EIT_transcendental;
#ifdef EXPERIMENTS
                    switch (f_Fpp_sign(m_Fpp_l,std::get<0>(m_THETA[i]),m_THETA,m_weights,m_p_exponent,Fpp_theta_interval_type,m_n_ref,m_ref_num)) {
#else
                    switch (f_Fpp_sign(m_Fpp_l,std::get<0>(m_THETA[i]),m_THETA,m_weights,m_p_exponent,Fpp_theta_interval_type)) {
#endif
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
                m_THETA_index=0;
                Fpp_theta_interval_type=EIT_transcendental;
                for(int c=0;c<m_polynomial_Fpp.size();c++)
                m_Fpp_r=f_prime_0;
                FT two_pi=f_by_pi(2);
                interval_borders_interval_type=EIT_transcendental;

#ifdef EXPERIMENTS
            switch (f_Fpp_sign(m_Fpp_r,two_pi,m_THETA,m_weights,m_p_exponent,Fpp_theta_interval_type,m_n_ref,m_ref_num)) {
#else
                switch (f_Fpp_sign(m_Fpp_r,two_pi,m_THETA,m_weights,m_p_exponent,Fpp_theta_interval_type)) {
#endif
                    case positive:
                        Find_and_update_roots(std::get<0>(m_THETA[m_THETA.size()-1]),two_pi,interval_borders_interval_type);
                        break;
                    case null:
                        Get_Fp_and_update(f_by_pi(2));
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
            m_THETA_index=2*i;
            m_weights[i*2]=*Weights_begin;
            m_weights[i*2+1]=*Weights_begin;
            m_antipodal_map[i*2]=i*2+1;
            m_antipodal_map[i*2+1]=i*2;
            if(*Angles_begin<f_by_pi(1)){//In this case a point at value plus pi is stored in m_THETA to mark where the function and derivative will change
                m_THETA[i*2+1]=std::make_pair(*Angles_begin+f_by_pi(1),FMS1_theta_plus);
                for(int c=0;c<m_polynomial_Fpp.size();c++){
                    m_polynomial_Fpp[c]=m_polynomial_Fpp[c]+this->Compute_P_theta_c(-m_p_exponent,-1,*Angles_begin,c,m_p_exponent-1);
                }
                for(int c=0;c<m_polynomial_Fp.size();c++){
                    m_polynomial_Fp[c]=m_polynomial_Fp[c]+this->Compute_P_theta_c(1,-1,*Angles_begin,c,m_p_exponent);
                }
            }
            else{//In this case a point at value minus pi is stored in m_THETA to mark where the function and derivative will change
                m_pi_counter+=1;
                m_THETA[i*2+1]=std::make_pair(*Angles_begin-f_by_pi(1),FMS1_theta_minus);
                for(int c=0;c<m_polynomial_Fpp.size();c++){
                    m_polynomial_Fpp[c]=m_polynomial_Fpp[c]+this->Compute_P_theta_c(m_p_exponent,1,f_by_pi(2)-*Angles_begin,c,m_p_exponent-1);
                }
                for(int c=0;c<m_polynomial_Fp.size();c++){
                    m_polynomial_Fp[c]=m_polynomial_Fp[c]+this->Compute_P_theta_c(1,1,f_by_pi(2)-*Angles_begin,c,m_p_exponent);
                }
            }

        }

        //Sort the vector and weights
        std::vector<std::size_t> indices(m_THETA.size());
        std::vector<std::size_t> new_indices(m_THETA.size());
        std::iota(indices.begin(),indices.end(),0);
        std::stable_sort(indices.begin(), indices.end(), [&](std::size_t i, std::size_t j){ return std::get<0>(m_THETA[i]) < std::get<0>(m_THETA[j]); });
        std::stable_sort(m_THETA.begin(), m_THETA.end(),[](Anotated_angle const &a, Anotated_angle const &b) { return std::get<0>(a) < std::get<0>(b); });

        //Sort the map to antipodal in m_THETA
        std::vector<unsigned> antipodal_map_buffer(m_THETA.size());
        for(unsigned i=0;i<new_indices.size();i++)
            new_indices[indices[i]]=i;
        for(unsigned i=0;i<new_indices.size();i++)
            antipodal_map_buffer[i]=new_indices[m_antipodal_map[indices[i]]];
        m_antipodal_map=antipodal_map_buffer;

        //Sort the weights in the same way as the angles
        std::vector<bool> done(indices.size());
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
                    for(int c=0;c<m_polynomial_Fp.size();c++){
                        m_polynomial_Fp[c]=m_polynomial_Fp[c]-this->Compute_P_theta_c(1,-1,std::get<0>(m_THETA[i]),c,m_p_exponent);
                        m_polynomial_Fp[c]=m_polynomial_Fp[c]+this->Compute_P_theta_c(1,1,-std::get<0>(m_THETA[i]),c,m_p_exponent);
                    }
                    if(fpp==0){
                        Get_Fp_and_update(std::get<0>(m_THETA[i]));
                        if(i<m_THETA.size()-1)
                            m_loc_min_angle.push_back(std::get<0>(m_THETA[i+1]));
                        else
                            m_loc_min_angle.push_back(std::get<0>(m_THETA[0]));
                    }
                    break;
                default:
                    for(int c=0;c<m_polynomial_Fp.size();c++){
                        m_polynomial_Fp[c]=m_polynomial_Fp[c]-this->Compute_P_theta_c(1,1,f_by_pi(1)-std::get<0>(m_THETA[i]),c,m_p_exponent);
                        m_polynomial_Fp[c]=m_polynomial_Fp[c]+this->Compute_P_theta_c(1,-1,f_by_pi(1)+std::get<0>(m_THETA[i]),c,m_p_exponent);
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
                    for(int c=0;c<m_polynomial_Fp.size();c++){
                        m_polynomial_Fp[c]=m_polynomial_Fp[c]-this->Compute_P_theta_c(1,-1,std::get<0>(m_THETA[i]),c,m_p_exponent);
                        m_polynomial_Fp[c]=m_polynomial_Fp[c]+this->Compute_P_theta_c(1,1,-std::get<0>(m_THETA[i]),c,m_p_exponent);
                    }
                    if(fpp==1){
                        Get_Fp_and_update(std::get<0>(m_THETA[i]));
                    }
                    break;
                default:
                    fpp+=-2;
                    for(int c=0;c<m_polynomial_Fp.size();c++){
                        m_polynomial_Fp[c]=m_polynomial_Fp[c]-this->Compute_P_theta_c(1,1,f_by_pi(1)-std::get<0>(m_THETA[i]),c,m_p_exponent);
                        m_polynomial_Fp[c]=m_polynomial_Fp[c]+this->Compute_P_theta_c(1,-1,f_by_pi(1)+std::get<0>(m_THETA[i]),c,m_p_exponent);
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
        m_tau=f_by_pi(2);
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


        buffercap=(f_by_pi(2)-buffer_angle)/2;
        if(buffercap<m_tau)
            m_tau=buffercap;
        if(m_tau>M_PI/1800)
            m_tau=M_PI/1800;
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
            std::vector<bool> left_turns;

#ifdef EXPERIMENTS
            while(f_interval_too_wide(theta_r,theta_l,Thetha_i_minus_1,Thetha_i,left_turns,interval_type,m_tau,m_antipodal_map,m_n_ref,m_ref_num)){
#else
            while(f_interval_too_wide(theta_r,theta_l,Thetha_i_minus_1,Thetha_i,left_turns,interval_type,m_tau,m_antipodal_map)){
#endif
                Fpp_theta=0;
                theta_c=(theta_r-theta_l)/2+theta_l;
                for(int c=0;c<m_polynomial_Fpp.size();c++){
                    Fpp_theta=Fpp_theta+m_polynomial_Fpp[c]*CGAL::ipower(theta_c,c);
                }

#ifdef EXPERIMENTS
                switch(f_Fpp_sign(Fpp_theta,theta_c,m_THETA,m_weights,m_p_exponent,interval_type,left_turns,m_antipodal_map,m_n_ref,m_ref_num)) {
#else
                switch(f_Fpp_sign(Fpp_theta,theta_c,m_THETA,m_weights,m_p_exponent,interval_type,left_turns,m_antipodal_map)) {
#endif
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
        switch(std::get<1>(m_THETA[m_THETA_index])){
        case FMS1_sp:
            for(int c=0;c<m_polynomial_Fpp.size();c++){
                m_polynomial_Fpp[c]=m_polynomial_Fpp[c]-this->Compute_P_theta_c(-m_p_exponent,-1,std::get<0>(m_THETA[m_THETA_index]),c,m_p_exponent-1);
                m_polynomial_Fpp[c]=m_polynomial_Fpp[c]+this->Compute_P_theta_c(m_p_exponent,1,-std::get<0>(m_THETA[m_THETA_index]),c,m_p_exponent-1);
                m_Fpp_l=m_Fpp_l+m_polynomial_Fpp[c]*CGAL::ipower(std::get<0>(m_THETA[m_THETA_index]),c);
            }
            for(int c=0;c<m_polynomial_Fp.size();c++){
                m_polynomial_Fp[c]=m_polynomial_Fp[c]-this->Compute_P_theta_c(1,-1,std::get<0>(m_THETA[m_THETA_index]),c,m_p_exponent);
                m_polynomial_Fp[c]=m_polynomial_Fp[c]+this->Compute_P_theta_c(1,1,-std::get<0>(m_THETA[m_THETA_index]),c,m_p_exponent);
            }
            break;
        case FMS1_theta_minus:
            m_pi_counter-=1;
        case FMS1_theta_plus:
            m_pi_counter+=1;
        default:
            for(int c=0;c<m_polynomial_Fpp.size();c++){
                m_polynomial_Fpp[c]=m_polynomial_Fpp[c]-this->Compute_P_theta_c(m_p_exponent,1,f_by_pi(1)-std::get<0>(m_THETA[m_THETA_index]),c,m_p_exponent-1);
                m_polynomial_Fpp[c]=m_polynomial_Fpp[c]+this->Compute_P_theta_c(-m_p_exponent,-1,f_by_pi(1)+std::get<0>(m_THETA[m_THETA_index]),c,m_p_exponent-1);
                m_Fpp_l=m_Fpp_l+m_polynomial_Fpp[c]*CGAL::ipower(std::get<0>(m_THETA[m_THETA_index]),c);
            }
            for(int c=0;c<m_polynomial_Fp.size();c++){
                m_polynomial_Fp[c]=m_polynomial_Fp[c]-this->Compute_P_theta_c(1,1,f_by_pi(1)-std::get<0>(m_THETA[m_THETA_index]),c,m_p_exponent);
                m_polynomial_Fp[c]=m_polynomial_Fp[c]+this->Compute_P_theta_c(1,-1,f_by_pi(1)+std::get<0>(m_THETA[m_THETA_index]),c,m_p_exponent);
            }
                break;
        }
    }
    template <class Kernel>
    void
    T_Frechet_mean_S1<Kernel>::Find_and_update_roots_p2(const FT &Thetha_i_minus_1, const FT &Thetha_i){

        this->Get_Fp_and_update(Thetha_i_minus_1-m_Fpp_l/(m_Fpp_r-m_Fpp_l)*(Thetha_i-Thetha_i_minus_1));
    }

    template <class Kernel>
    void
    T_Frechet_mean_S1<Kernel>::Get_Fp_and_update(const FT& Angle){
        FT global_minimum_buffer=0;
        for(int c=0;c<m_polynomial_Fp.size();c++)
            global_minimum_buffer=global_minimum_buffer+m_polynomial_Fp[c]*CGAL::ipower(Angle,c);
        m_loc_min_Fp.push_back(global_minimum_buffer);
        Elementary_interval_type interval_type;
        if(m_pi_counter==0){
            interval_type=EIT_algebraic;
        }
        else{
            interval_type=EIT_transcendental;
        }
#ifdef EXPERIMENTS
        if(f_Fp_is_larger(m_glob_min_Fp,global_minimum_buffer,m_glob_min_angle,Angle,m_THETA,m_weights,m_p_exponent,interval_type,m_n_ref,m_ref_num)) {
#else
        if(f_Fp_is_larger(m_glob_min_Fp,global_minimum_buffer,m_glob_min_angle,Angle,m_THETA,m_weights,m_p_exponent,interval_type)){
#endif
            m_glob_min_Fp=global_minimum_buffer;
            m_glob_min_angle=Angle;
#ifdef EXPERIMENTS
            if(m_THETA_index==0)
                m_global_minima_interval_type=std::make_pair(std::get<1>(m_THETA[m_THETA.size()-1]),std::get<1>(m_THETA[0]));
            else
                m_global_minima_interval_type=std::make_pair(std::get<1>(m_THETA[m_THETA_index-1]),std::get<1>(m_THETA[m_THETA_index]));
        }
        if(m_THETA_index==0)
            m_roots_interval_types.push_back(std::make_pair(std::get<1>(m_THETA[m_THETA.size()-1]),std::get<1>(m_THETA[0])));
        else
            m_roots_interval_types.push_back(std::make_pair(std::get<1>(m_THETA[m_THETA_index-1]),std::get<1>(m_THETA[m_THETA_index])));
#else
        }
#endif
        m_loc_min_angle.push_back(Angle);

    }
    template <class Kernel>
    typename T_Frechet_mean_S1<Kernel>::FT
    T_Frechet_mean_S1<Kernel>::Compute_P_theta_c(const int &k_i,const  int &epsilon_i,const  FT &a_i,const  int &c,const  int &p){
        FT P_theta_c= m_weights[m_THETA_index]*CGAL::ipower(epsilon_i,c)*boost::math::binomial_coefficient<double>((unsigned)p,(unsigned)c)*k_i*CGAL::ipower(a_i,p-c);
        return P_theta_c;
    }
  }
}

#endif
