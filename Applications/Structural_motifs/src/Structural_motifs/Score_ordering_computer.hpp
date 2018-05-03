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
//                 Romain Tetley <romain.tetley@inria.fr>
//                
//                
#ifndef _SCORE_ORDERING_COMPUTER_HPP_
#define _SCORE_ORDERING_COMPUTER_HPP_

/**
   \file Score_ordering_computer.hpp

   \brief A class which computes the score orderings of an alignment alongside all other useful statistics.

   \author Frederic Cazals, Tom Dreyfus and Romain Tetley

   \details 

   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

 */

namespace SBL
{

  namespace CSB
  {


    //List of classes
    template <class Structure, class AlignmentEngine> class T_Score_ordering_computer;

    template <class Structure, class AlignmentEngine>
    class T_Score_ordering_computer
    {
  
      //Types
  
    public:

      typedef AlignmentEngine                                                       Alignment_engine;

      typedef T_Score_ordering_computer<Structure, Alignment_engine>                Self;

      typedef typename Alignment_engine::Distance_difference_matrix                 DDM;

      typedef typename Alignment_engine::Aligned_pair                               Aligned_pair;

      typedef typename Alignment_engine::Alignment_type                             Alignment_type;

      //! \brief A triplet containing the pairing of two particles and its associated score.
      //! \details Each particle of the pairing is referenced by its residue sequence number.
      //! Here both particles belong to the same chain. 
      //! The score is the distance difference associated with these two particles and their
      //! partners in the second protein.
      typedef std::pair<double, Aligned_pair>                                       DDM_triplet;

      //! \brief An ordering of the particles with respect to their score (distance difference).
      //! \details Note that some particles may have the same score.
      typedef std::vector<DDM_triplet>                                              Score_ordering;

      //! \brief A comparator to compare DDM triplets, used for sorting the DDM triplets.
      struct DDM_comparator{

        bool operator() (const DDM_triplet& lhs, const DDM_triplet& rhs){
          bool res = (lhs.first < rhs.first);
          return res;
        }

      };

      //! \brief An iterator for the score ordering. 
      typedef typename Score_ordering::iterator                                     Score_ordering_iterator;

    public:
  
      //! \brief Representation of a molecular residue.
      //! \details Must provide access to all residue information, notably an iterator over its atoms
      //! and all the usual information (i.e. residue name, sequence number...)
      typedef typename Structure::value_type                                        Residue;

      typedef typename Residue::SSE_Type                                            SSE_Type;

      typedef typename Residue::SSE                                                 SSE;

      typedef typename Residue::Atoms_iterator                                      Atoms_iterator;

      //! @}
      //! \name Attributes
      //! @{

    private:

      Structure*                                                        m_struct_1;

      Structure*                                                        m_struct_2;

      //! The alignment engine
      Alignment_engine*                                                 m_engine;

      //! The score ordering of a particle collection
      Score_ordering                                                    m_score_ordering;

      //! Redundancy index
      unsigned                                                          m_N_r;

      //! The so called score plot
      std::vector<double>                                               m_score_plot; 

      //! The so called resid difference plots
      std::vector<double>                                               m_resid_difference_plot_one;
      std::vector<double>                                               m_resid_difference_plot_two;

      //! The so called C alpha distance plots
      std::vector<double>                                               m_C_alpha_distance_plot_one;
      std::vector<double>                                               m_C_alpha_distance_plot_two;

      //! A map of each residue towards a given secondary structure (if it belongs to such a structure).
      std::vector<unsigned>                                             m_sse_plot;

      //! \cond INTERNAL_PUBLIC_METHODS
  
      //! @}
      //! \name Constructors / Destructors
      //! @{
  
    public:
  
      //! Constructs the module with default parameters, and no input / output..
      inline T_Score_ordering_computer(void);
  
      //! Constructs the module by cloning the parameters but not the input / output.
      inline T_Score_ordering_computer(const Self& other);

      //! Destructor
      inline ~T_Score_ordering_computer(void);
  
      //! \endcond

      //! @}
      //! \name Input Accessors
      //! @{

      Alignment_engine*& get_alignment_engine(void) {return this->m_engine; }

      Structure*& get_first_structure(void) {return this->m_struct_1; }

      Structure*& get_second_structure(void) {return this->m_struct_2; }

      //! @}
      //! \name Modifiers
      //! @{
  
      //! @}
      //! \name Internal Methods
      //! @{

    public:

      inline void build_score_ordering();

      inline void print_plots(const std::string& prefix);

      inline Score_ordering_iterator score_ordering_begin() {return this->m_score_ordering.begin(); };

      inline Score_ordering_iterator score_ordering_end() {return this->m_score_ordering.end(); };

    private:

      inline void build_plots();

      inline void build_score_plot();

      inline void build_Calpha_distance_plot();

      inline void build_resid_difference_plot();

      //! Builds a plot mapping each atom to a given SSE if it belongs to such a structure.
      inline void build_sse_info_plot();

      //XRT: REDESIGN USING THE STRUCTURE ACCESSOR
      inline std::pair<bool, SSE_Type> check_sse_correspondance(const Residue& r_i, const Residue& r_j);
      //! @}

      template <class PlotType>
      inline void print_plot_in_file(const std::string& filename, PlotType plot);

    };//end class T_Score_ordering_computer_module

    //Implementation
    //! \cond INTERNAL_PUBLIC_METHODS

    template <class Structure, class AlignmentEngine>
    T_Score_ordering_computer<Structure, AlignmentEngine>::
    T_Score_ordering_computer(void)
    {
    };

    template <class Structure, class AlignmentEngine>
    T_Score_ordering_computer<Structure, AlignmentEngine>::
    T_Score_ordering_computer(const Self& other)
    {
    };

    template <class Structure, class AlignmentEngine>
    T_Score_ordering_computer<Structure, AlignmentEngine>::
    ~T_Score_ordering_computer(void)
    {
    };

    //! \endcond

    template <class Structure, class AlignmentEngine>
    void
    T_Score_ordering_computer<Structure, AlignmentEngine>::
    build_score_ordering()
    {
      const DDM& ddm = this->get_alignment_engine()->get_distance_difference_matrix();

      DDM_comparator comparator;

      for(unsigned i = 0; i < this->m_engine->get_alignment().size(); i++){
        for(unsigned j = i + 1 ; j < this->m_engine->get_alignment().size(); j++){
          DDM_triplet t = std::make_pair(ddm[i][j], std::make_pair(i, j));
          this->m_score_ordering.push_back(t);
        }
      }

      std::sort (this->m_score_ordering.begin(), this->m_score_ordering.end(), comparator);
    };

    template <class Structure, class AlignmentEngine>
    void
    T_Score_ordering_computer<Structure, AlignmentEngine>::
    build_plots()
    {
      this->build_score_plot();
      this->build_Calpha_distance_plot();
      this->build_resid_difference_plot();
      //this->build_sse_info_plot();
    };

    template <class Structure, class AlignmentEngine>
    void
    T_Score_ordering_computer<Structure, AlignmentEngine>::
    build_score_plot(){

      assert(m_score_ordering.size() != 0);
      std::set<int> processed_atoms;

      unsigned index = 0;
      for(; index < m_score_ordering.size(); index ++){

        //All atoms have been processed
        if(processed_atoms.size() == this->m_engine->get_alignment().size() ) break; 

        double score = m_score_ordering[index].first;
        int i = m_score_ordering[index].second.first;
        int j = m_score_ordering[index].second.second;
        assert(i != j);

        if(processed_atoms.find(i) == processed_atoms.end() | processed_atoms.find(j) == processed_atoms.end()) 
          m_score_plot.push_back(score);
        // if(processed_atoms.find(j) == processed_atoms.end()) 
        //   m_score_plot.push_back(score);
    
        processed_atoms.insert(i);
        processed_atoms.insert(j);
    
      }
  
    };

    template <class Structure, class AlignmentEngine>
    void
    T_Score_ordering_computer<Structure, AlignmentEngine>::
    build_Calpha_distance_plot()
    {
      //This function assumes that the particles in the container are in the same order as the alignment!!!
      double distance1;
      double distance2;
      std::set<int> processed_atoms;
      unsigned index = 0;
      Alignment_type alignment = this->m_engine->get_alignment();
      for(; index < m_score_ordering.size(); index ++){
        //All atoms have been processed
        if(processed_atoms.size() == this->m_engine->get_alignment().size()) break; 

        int i = m_score_ordering[index].second.first;
        int j = m_score_ordering[index].second.second;
        assert(i != j);

        int i_one = alignment[i].first;
        int j_one = alignment[j].first;
        int i_two = alignment[i].second;
        int j_two = alignment[j].second;

        //compute and store the distances if necessary
        if(processed_atoms.find(i) == processed_atoms.end() || processed_atoms.find(j) == processed_atoms.end()){
          distance1 = sqrt( CGAL::squared_distance(((*this->m_struct_1)[i_one]).get_coordinates(), ((*this->m_struct_1)[j_one]).get_coordinates()) );
          distance2 = sqrt( CGAL::squared_distance(((*this->m_struct_2)[i_two]).get_coordinates(), ((*this->m_struct_2)[j_two]).get_coordinates()) );
          m_C_alpha_distance_plot_one.push_back(distance1);
          m_C_alpha_distance_plot_two.push_back(distance2);
        }
        processed_atoms.insert(i);
        processed_atoms.insert(j);
      }
    };



    template <class Structure, class AlignmentEngine>
    void
    T_Score_ordering_computer<Structure, AlignmentEngine>::
    build_resid_difference_plot()
    {

      //This function assumes that the particles in the container are in the same order as the alignment!!!

      double distance1;
      double distance2;
      std::set<int> processed_atoms;
      unsigned index = 0;
      Alignment_type alignment = this->m_engine->get_alignment();

      for(; index < m_score_ordering.size(); index ++){
        //All atoms have been processed
        if(processed_atoms.size() == this->m_engine->get_alignment().size()) break; 

        int i = m_score_ordering[index].second.first;
        int j = m_score_ordering[index].second.second;
        assert(i != j);

        int i_one = ((*this->m_struct_1)[alignment[i].first]).residue_sequence_number();
        int j_one = ((*this->m_struct_1)[alignment[j].first]).residue_sequence_number();
        int i_two = ((*this->m_struct_2)[alignment[i].second]).residue_sequence_number();
        int j_two = ( (*this->m_struct_2)[alignment[j].second]).residue_sequence_number();

        distance1 = j_one - i_one;
        distance2 = j_two - i_two;

        if(processed_atoms.find(i) == processed_atoms.end() || processed_atoms.find(j) == processed_atoms.end())
          {
            m_resid_difference_plot_one.push_back(distance1);
            m_resid_difference_plot_two.push_back(distance2);
          }

        processed_atoms.insert(i);
        processed_atoms.insert(j);
      }

    };

    template <class Structure, class AlignmentEngine>
    void
    T_Score_ordering_computer<Structure, AlignmentEngine>::
    build_sse_info_plot()
    {
      //This function assumes that the particles in the container are in the same order as the alignment!!!
      std::set<int> processed_atoms;
      unsigned index = 0;
      Alignment_type alignment = this->m_engine->get_alignment();

      for(; index < m_score_ordering.size(); index ++){
        //All atoms have been processed
        if(processed_atoms.size() == this->m_engine->get_alignment().size()) break; 

        int i = m_score_ordering[index].second.first;
        int j = m_score_ordering[index].second.second;
        assert(i != j);

        Residue r1i = (*this->m_struct_1)[alignment[i].first];
        Residue r1j = (*this->m_struct_1)[alignment[j].first];
        Residue r2i = (*this->m_struct_2)[alignment[i].second];
        Residue r2j = (*this->m_struct_2)[alignment[j].second];

        std::pair<bool, SSE_Type> cond_one = check_sse_correspondance(r1i, r1j);
        std::pair<bool, SSE_Type> cond_two = check_sse_correspondance(r2i, r2j); 

        unsigned sse_code;
        //none of the residues pairs belong to the same SSE
        if(!(cond_one.first || cond_two.first))
          sse_code = 0;
        //the first residue pair belongs to the same SSE but not the second
        else if(!cond_one.first && cond_two.first)
          sse_code = 1;
        //vice versa
        else if(cond_one.first && !cond_two.first)
          sse_code = 2;
        else{
          //both residue pairs belong to the same SSE, but the two SSE types are different
          if(cond_one.second != cond_two.second) sse_code = 3;
          //all residue pairs belong to the same SSE, and the two SSE types are identical
          else sse_code = 4;
        }

        if(processed_atoms.find(i) == processed_atoms.end() || processed_atoms.find(j) == processed_atoms.end())
          {
            m_sse_plot.push_back(sse_code);
          }
        processed_atoms.insert(i);
        processed_atoms.insert(j);
      }
    };

    template <class Structure, class AlignmentEngine>
    std::pair<bool,
              typename T_Score_ordering_computer<Structure, AlignmentEngine>::SSE_Type>
    T_Score_ordering_computer<Structure, AlignmentEngine>::
    check_sse_correspondance(const Residue& r_i, const Residue& r_j)
    {
      const SSE* sse_i = r_i.get_SSE();
      const SSE* sse_j = r_j.get_SSE();

      //if the pointers are NULL, the residue does not belong to a SSE
      if(sse_i == NULL or sse_j == NULL)
        return make_pair(false, SSE::NONE_SSE_TYPE);

      std::cout << sse_i->type() << " " << sse_j->type() << std::endl;

      //if both residues belong to the same SSE, return true as well as the type
      if(sse_i->type() == sse_j->type() && strcmp(sse_i->identifier().c_str(), sse_j->identifier().c_str()) == 0)
        return make_pair(true, sse_i->type());
      //otherwise return false
      return make_pair(false, SSE::NONE_SSE_TYPE);
    };

    template <class Structure, class AlignmentEngine>
    template <class PlotType>
    void
    T_Score_ordering_computer<Structure, AlignmentEngine>::
    print_plot_in_file(const std::string& filename, PlotType plot)
    {
      std::ofstream out;
      typename PlotType::iterator it;
      out.open(filename.c_str());
      for(it = plot.begin(); it != plot.end(); it++)
        out << *it << std::endl;
      out.close();
    };

    template <class Structure, class AlignmentEngine>
    void
    T_Score_ordering_computer<Structure, AlignmentEngine>::
    print_plots(const std::string& prefix)
    {
      this->build_plots();
      this->print_plot_in_file(prefix + "_score.txt", m_score_plot);
      this->print_plot_in_file(prefix + "_CA_distance_one.txt", m_C_alpha_distance_plot_one);
      this->print_plot_in_file(prefix + "_CA_distance_two.txt", m_C_alpha_distance_plot_two);
      this->print_plot_in_file(prefix + "_resid_diff_one.txt", m_resid_difference_plot_one);
      this->print_plot_in_file(prefix + "_resid_diff_two.txt", m_resid_difference_plot_two);
      //this->print_plot_in_file(prefix + "_sse_info.txt", m_sse_plot);
    };


  }//end namespace CSB
}//end namespace SBL




#endif
