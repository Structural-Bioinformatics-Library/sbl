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
#ifndef CGAL_UNCERTAIN_H
#define CGAL_UNCERTAIN_H
#include <CGAL/Uncertain.h>
#endif
/*
#ifndef CGAL_INTERVAL_NT_H
#define CGAL_INTERVAL_NT_H
#include <CGAL/Interval_nt.h>
#endif*/
#include <map>
int factorial(int n)
{
  int result=1;
  for(int i=1;i<n+1;i++){
      result*=i;
  }
  return result;
}
// Returns value of Binomial Coefficient C(n, k)
int binomialCoeff(int n, int k)
{
    int C[n + 1][k + 1];
    int i, j;

    // Caculate value of Binomial Coefficient
    // in bottom up manner
    for (i = 0; i <= n; i++)
    {
        for (j = 0; j <= std::min(i, k); j++)
        {
            // Base Cases
            if (j == 0 || j == i)
                C[i][j] = 1;

            // Calculate value using previously
            // stored values
            else
                C[i][j] = C[i - 1][j - 1] +
                          C[i - 1][j];
        }
    }

    return C[n][k];
}

std::ofstream out("Interval_type2.txt");
enum Theta_flag {FMS1_sp, FMS1_theta_plus_minus, FMS1_theta_minus,FMS1_theta_plus};//sp sample angle theta, angle theta plus pi, angle theta minus pi
std::ostream& operator<<(std::ostream& out, const Theta_flag value){
    static std::map<Theta_flag, std::string> strings;
    if (strings.size() == 0){
#define INSERT_ELEMENT(p) strings[p] = #p
        INSERT_ELEMENT(FMS1_sp);
        INSERT_ELEMENT(FMS1_theta_plus_minus);
        INSERT_ELEMENT(FMS1_theta_minus);
        INSERT_ELEMENT(FMS1_theta_plus);
#undef INSERT_ELEMENT
    }

    return out << strings[value];
}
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
        typedef std::tuple<FT,Theta_flag > Anotated_angle;
        typedef typename Kernel::Uncertain Uncertain;
    private:


         std::vector<Anotated_angle> m_THETA;
         std::vector<FT>    m_local_minimas;
         std::vector<FT>    m_roots;
         double m_binary_search_cap;
         unsigned m_counter;
         FT m_Frechet_center; //center minimizing F m_global_minimum on the circle
         FT m_global_minimum; //Value to be minimized
         FT m_f_prime;//buffer for the value of F prime along the circle
         std::vector<FT>    Constants_Fpp; //Constants used to compute the derivative
         std::vector<FT>    Constants_Fp; //Constants used to compute the Function
         std::pair<Theta_flag,Theta_flag> Imin;
         int index_current;
         int m_p_exponent;//Exponent used to compute fuction
         void Get_Fp(FT Angle);
         void Checkroots_p2(FT Thetha_i_minus_1, FT Thetha_i, FT f_prime_buffer);
         void Checkroots_p3(FT Thetha_i_minus_1, FT Thetha_i, FT f_prime_buffer);
         void Checkroots_p4(FT Thetha_i_minus_1, FT Thetha_i, FT f_prime_buffer);
         void Checkroots(FT Thetha_i_minus_1,FT Thetha_i,FT f_prime_buffer);
         FT Compute_P_theta_c(int k_i, int epsilon_i, FT a_i, int c,int p);
    public:
         T_Frechet_mean_S1(Angular_iterator begin,Angular_iterator end,int p);
         unsigned Get_counter(){return this->m_counter;}
         FT Get_frechet_center(){return this->m_Frechet_center;}
         FT Get_global_minimum(){return this->m_global_minimum;}
         const std::vector<FT>& Get_roots(){return this->m_roots;}
         const std::vector<FT>& Get_local_minimas(){return this->m_local_minimas;}
         std::pair<Theta_flag,Theta_flag> Get_interval_type(){return this->Imin;}


    };
    template <class Kernel>
    T_Frechet_mean_S1<Kernel>::
    T_Frechet_mean_S1(Angular_iterator begin,Angular_iterator end,int p){

        /*This algorithm goes through the following steps
         * (1)Enriching the point vector with their oposite on the circle
         *  an initializing the constants to compute the function and it's derivative.
         * (Constants_Fpp and Constants_Fp)
         * (2)Sorting newly enriched vector
         * (4)Maintaining the constants stored in Constants_Fpp and Constants_Fp
         * (3)Identifying the intervals where the derivative vanishes
         * (4)Computing the unique root of F p 0 on such intervals
         * */
        m_counter=0;
        int size=std::distance(begin, end);
        FT Pi=FT(M_PI);
        m_local_minimas.reserve(size);
        m_roots.reserve(size);
        m_global_minimum=size*4*Pi*Pi;
        m_THETA.resize(2*size);
        m_p_exponent=p;
        //FT delta_f=0;
        m_f_prime=0;
        Anotated_angle buffer_Anotated_angle;
        Constants_Fpp.resize(m_p_exponent,0);
        Constants_Fp.resize(m_p_exponent+1,0);
        for(int i=0;begin!=end;begin++,i++){
            //(1)Initialisation of m_THETA Constants_Fp and Constants_Fpp
            m_THETA[i*2]=std::make_tuple(*begin,FMS1_sp);
            if(*begin<Pi){//In this case a point at value plus pi is stored in m_THETA to mark where the function and derivative will change
                m_THETA[i*2+1]=std::make_tuple(*begin+Pi,FMS1_theta_plus_minus);
                for(int c=0;c<Constants_Fpp.size();c++){
                    Constants_Fpp[c]=Constants_Fpp[c]+this->Compute_P_theta_c(-m_p_exponent,-1,*begin,c,m_p_exponent-1);
                }
                for(int c=0;c<Constants_Fp.size();c++){
                    Constants_Fp[c]=Constants_Fp[c]+this->Compute_P_theta_c(1,-1,*begin,c,m_p_exponent);
                }
            }
            else{//In this case a point at value minus pi is stored in m_THETA to mark where the function and derivative will change
                m_THETA[i*2+1]=std::make_tuple(*begin-Pi,FMS1_theta_plus_minus);
                for(int c=0;c<Constants_Fpp.size();c++){
                    Constants_Fpp[c]=Constants_Fpp[c]+this->Compute_P_theta_c(m_p_exponent,1,2*Pi-*begin,c,m_p_exponent-1);
                }
                for(int c=0;c<Constants_Fp.size();c++){
                    Constants_Fp[c]=Constants_Fp[c]+this->Compute_P_theta_c(1,1,2*Pi-*begin,c,m_p_exponent);
                }
            }

        }
        CGAL::Uncertain<bool> is_there_root_inf;
        CGAL::Uncertain<bool> is_there_root_sup;
        FT f_prime_0=Constants_Fpp[0];
        std::stable_sort(m_THETA.begin(), m_THETA.end(),[](auto const &a, auto const &b) { return std::get<0>(a).inf() < std::get<0>(b).inf(); });//(2)Sort the vector
        FT buffer_angle=0;
        double buffercap;
        m_binary_search_cap=(2*Pi.inf()/3600);
        for(unsigned i=0;i<m_THETA.size();i++){
            buffercap=(std::get<0>(m_THETA[i]).inf()-buffer_angle.sup())/10;
            if(buffercap<m_binary_search_cap)
                m_binary_search_cap=buffercap;
            buffer_angle=std::get<0>(m_THETA[i]);
        }
        buffercap=(2*Pi.inf()-buffer_angle.sup())/10;
        if(buffercap<m_binary_search_cap)
            m_binary_search_cap=buffercap;
        FT f_prime_buffer=f_prime_0;
        Anotated_angle Previous_Thetha_plos_or_minus= std::make_tuple(0,FMS1_theta_minus);
        // Now for all points in the created vecor,
        for(int i=0;i<m_THETA.size();i++){
            index_current=i;
            switch(std::get<1>(m_THETA[i])){
            case FMS1_sp://In this case update the constants
                m_f_prime=0;
                for(int c=0;c<Constants_Fpp.size();c++)
                m_f_prime=m_f_prime+Constants_Fpp[c]*CGAL::ipower(std::get<0>(m_THETA[i]),c);
                is_there_root_sup=m_f_prime>0;
                is_there_root_inf=f_prime_buffer<0;
                if(is_there_root_inf.inf()!=is_there_root_inf.sup())
                    m_counter+=1;
                if(is_there_root_sup.inf()!=is_there_root_sup.sup())
                    m_counter+=1;
                if(is_there_root_inf.inf() && is_there_root_sup.sup())
                    this->Checkroots(std::get<0>(Previous_Thetha_plos_or_minus),std::get<0>(m_THETA[i]),f_prime_buffer);
                f_prime_buffer=0;
                for(int c=0;c<Constants_Fpp.size();c++){
                    Constants_Fpp[c]=Constants_Fpp[c]-this->Compute_P_theta_c(-m_p_exponent,-1,std::get<0>(m_THETA[i]),c,m_p_exponent-1);
                    Constants_Fpp[c]=Constants_Fpp[c]+this->Compute_P_theta_c(m_p_exponent,1,-std::get<0>(m_THETA[i]),c,m_p_exponent-1);
                    f_prime_buffer=f_prime_buffer+Constants_Fpp[c]*CGAL::ipower(std::get<0>(m_THETA[i]),c);
                }
                for(int c=0;c<Constants_Fp.size();c++){
                    Constants_Fp[c]=Constants_Fp[c]-this->Compute_P_theta_c(1,-1,std::get<0>(m_THETA[i]),c,m_p_exponent);
                    Constants_Fp[c]=Constants_Fp[c]+this->Compute_P_theta_c(1,1,-std::get<0>(m_THETA[i]),c,m_p_exponent);
                }
                Previous_Thetha_plos_or_minus=m_THETA[i];
                break;
            case FMS1_theta_minus://In Look at the interval and potetially find root then update the constants
                m_f_prime=0;
                for(int c=0;c<Constants_Fpp.size();c++)
                m_f_prime=m_f_prime+Constants_Fpp[c]*CGAL::ipower(std::get<0>(m_THETA[i]),c);
                if(m_f_prime>0 && f_prime_buffer<0)
                    this->Checkroots(std::get<0>(Previous_Thetha_plos_or_minus),std::get<0>(m_THETA[i]),f_prime_buffer);
                f_prime_buffer=0;
                for(int c=0;c<Constants_Fpp.size();c++){
                    Constants_Fpp[c]=Constants_Fpp[c]-this->Compute_P_theta_c(m_p_exponent,1,Pi-std::get<0>(m_THETA[i]),c,m_p_exponent-1);
                    Constants_Fpp[c]=Constants_Fpp[c]+this->Compute_P_theta_c(-m_p_exponent,-1,Pi+std::get<0>(m_THETA[i]),c,m_p_exponent-1);
                    f_prime_buffer=f_prime_buffer+Constants_Fpp[c]*CGAL::ipower(std::get<0>(m_THETA[i]),c);
                }
                for(int c=0;c<Constants_Fp.size();c++){
                    Constants_Fp[c]=Constants_Fp[c]-this->Compute_P_theta_c(1,1,Pi-std::get<0>(m_THETA[i]),c,m_p_exponent);
                    Constants_Fp[c]=Constants_Fp[c]+this->Compute_P_theta_c(1,-1,Pi+std::get<0>(m_THETA[i]),c,m_p_exponent);
                }
                Previous_Thetha_plos_or_minus=m_THETA[i];
                break;
            case FMS1_theta_plus_minus://In Look at the interval and potetially find root then update the constants
                m_f_prime=0;
                for(int c=0;c<Constants_Fpp.size();c++)
                m_f_prime=m_f_prime+Constants_Fpp[c]*CGAL::ipower(std::get<0>(m_THETA[i]),c);
                is_there_root_sup=m_f_prime>0;
                is_there_root_inf=f_prime_buffer<0;
                if(is_there_root_inf.inf()!=is_there_root_inf.sup())
                    m_counter+=1;
                if(is_there_root_sup.inf()!=is_there_root_sup.sup())
                    m_counter+=1;
                if(is_there_root_inf.inf() && is_there_root_sup.sup())
                    this->Checkroots(std::get<0>(Previous_Thetha_plos_or_minus),std::get<0>(m_THETA[i]),f_prime_buffer);
                f_prime_buffer=0;
                for(int c=0;c<Constants_Fpp.size();c++){
                    Constants_Fpp[c]=Constants_Fpp[c]-this->Compute_P_theta_c(m_p_exponent,1,Pi-std::get<0>(m_THETA[i]),c,m_p_exponent-1);
                    Constants_Fpp[c]=Constants_Fpp[c]+this->Compute_P_theta_c(-m_p_exponent,-1,Pi+std::get<0>(m_THETA[i]),c,m_p_exponent-1);
                    f_prime_buffer=f_prime_buffer+Constants_Fpp[c]*CGAL::ipower(std::get<0>(m_THETA[i]),c);
                }
                for(int c=0;c<Constants_Fp.size();c++){
                    Constants_Fp[c]=Constants_Fp[c]-this->Compute_P_theta_c(1,1,-(std::get<0>(m_THETA[i])-Pi),c,m_p_exponent);
                    Constants_Fp[c]=Constants_Fp[c]+this->Compute_P_theta_c(1,-1,Pi+std::get<0>(m_THETA[i]),c,m_p_exponent);
                }
                Previous_Thetha_plos_or_minus=m_THETA[i];
                break;
            }
        }
        is_there_root_sup=m_f_prime>0;
        is_there_root_inf=f_prime_buffer<0;
        /*if(is_there_root_inf.inf()!=is_there_root_inf.sup())
            m_counter+=1;
        if(is_there_root_sup.inf()!=is_there_root_sup.sup())
            m_counter+=1;*/
        if(is_there_root_sup.inf() && is_there_root_sup.sup()){//Check last interval
            m_f_prime=f_prime_0;
            index_current=0;
            this->Checkroots(std::get<0>(Previous_Thetha_plos_or_minus),2*Pi,f_prime_buffer);
    }
    }
    //}
    template <class Kernel>
    void
    T_Frechet_mean_S1<Kernel>::Checkroots(FT Thetha_i_minus_1,FT Thetha_i,FT f_prime_buffer){
        if(m_p_exponent==2){
            Checkroots_p2(Thetha_i_minus_1,Thetha_i,f_prime_buffer);
        }
        else{
            FT F_p_theta_prime=1;
            FT theta;
            CGAL::Uncertain<bool> t=F_p_theta_prime>0;
            double gap=10;
            while(gap>m_binary_search_cap){
                F_p_theta_prime=0;
                theta=(Thetha_i-Thetha_i_minus_1)/2+Thetha_i_minus_1;
                for(int c=0;c<Constants_Fpp.size();c++){
                    F_p_theta_prime=F_p_theta_prime+Constants_Fpp[c]*CGAL::ipower(theta,c);
                }
                t=F_p_theta_prime>0;
                if(t.inf()!=t.sup())
                        m_counter+=1;
                if(t.inf()){
                    Thetha_i=theta;
                }
                else{
                    Thetha_i_minus_1=theta;
                }
                gap=Thetha_i.inf()-Thetha_i_minus_1.sup();
            }
            this->Get_Fp(theta);
        }
    }
    template <class Kernel>
    void
    T_Frechet_mean_S1<Kernel>::Checkroots_p2(FT Thetha_i_minus_1,FT Thetha_i,FT f_prime_buffer){

        this->Get_Fp(Thetha_i_minus_1-f_prime_buffer/(m_f_prime-f_prime_buffer)*(Thetha_i-Thetha_i_minus_1));
    }

    template <class Kernel>
    void
    T_Frechet_mean_S1<Kernel>::Get_Fp(FT Angle){
        int j=0;
        FT m_global_minimum_buffer=0;
        for(int c=0;c<Constants_Fp.size();c++)
            m_global_minimum_buffer=m_global_minimum_buffer+Constants_Fp[c]*CGAL::ipower(Angle,c);
        m_local_minimas.push_back(m_global_minimum_buffer);
        m_roots.push_back(Angle);
        CGAL::Uncertain<bool> diff=m_global_minimum_buffer<m_global_minimum;
        if(std::get<1>(m_THETA[index_current])==FMS1_theta_plus_minus){
            if(std::get<0>(m_THETA[index_current]).inf()<FT(M_PI)){
                Imin.second=FMS1_theta_minus;
            }
            else{
                Imin.second=FMS1_theta_plus;
            }

        }
        else {
            Imin.second=std::get<1>(m_THETA[index_current]);

        }
        if(index_current>0){
            if(std::get<1>(m_THETA[index_current-1])==FMS1_theta_plus_minus){
                if(std::get<0>(m_THETA[index_current-1]).inf()<FT(M_PI)){
                    Imin.first=FMS1_theta_minus;
                }
                else{
                    Imin.first=FMS1_theta_plus;
                }
            }
                else {
                Imin.first=std::get<1>(m_THETA[index_current-1]);

            }
        }
        else{
            if(std::get<1>(m_THETA[m_THETA.size()-1])==FMS1_theta_plus_minus){
                if(std::get<0>(m_THETA[m_THETA.size()-1]).inf()<FT(M_PI)){
                    Imin.first=FMS1_theta_minus;
                }
                else{
                    Imin.first=FMS1_theta_plus;
                }
            }
                else {
                Imin.first=std::get<1>(m_THETA[m_THETA.size()-1]);

            }
        }
        out << Imin.first << " " << Imin.second <<std::endl;
        if(diff.inf()){
            m_Frechet_center=Angle;
            m_global_minimum=m_global_minimum_buffer;
            //Imin.second=std::get<1>(m_THETA[index_current]);

        }
    }
    template <class Kernel>
    typename T_Frechet_mean_S1<Kernel>::FT
    T_Frechet_mean_S1<Kernel>::Compute_P_theta_c(int k_i, int epsilon_i, FT a_i, int c, int p){
        FT P_theta_c= CGAL::ipower(epsilon_i,c)*binomialCoeff(p,c)*k_i*CGAL::ipower(a_i,p-c);
        return P_theta_c;
    }
  }
}

#endif
