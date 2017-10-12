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
//                 Romain Tetley <romain.tetley@inria.fr>
//                
//                
#ifndef _SUBDOMAIN_COMPARATOR_HPP_
#define _SUBDOMAIN_COMPARATOR_HPP_

#include <iomanip>


template <class Structure, class MolecularDistance, class PartnerLabelTraits, class MolecularAligner>
class T_Subdomain_comparator
{

public:

  //! The molecular distance used to compare the structures
  typedef MolecularDistance                                                              Molecular_distance;

  //! The labels to load the SSEs we wish to compare
  typedef PartnerLabelTraits                                                             Label_traits;

  //! The structures aren't always the same size: they require a molecular aligner to compute an alignment
  typedef MolecularAligner                                                               Molecular_aligner;

  //! The comparator itself
  typedef T_Subdomain_comparator<Structure, Molecular_distance, Label_traits, Molecular_aligner>  Self;

  //! An alignment residue (used for the particle aligner and as our primitive residue type)
  typedef typename Structure::value_type                                                 Alignment_residue;

  //! A label classifier, to determine the SSE a particular atom belongs to
  typedef typename Label_traits::Primitive_label_classifier                              Label_classifier;

  //! The label defining a SSE
  typedef typename Label_traits::Label                                                   Label;

  //! A Conformation (used for computing the molecular distance)
  typedef typename Molecular_distance::Point                                             Conformation;

  //! The alignment type (usually just a vector of pairings)
  typedef typename Molecular_aligner::Alignment_type                                     Alignment_type;

  //! A multimap which associates to a SSE label all the residues it contains
  typedef std::multimap<string, Alignment_residue>                                       Subdomains_map;

  //XRT: Probably won't need this
  //struct Get_label_identifier;

private:

  //! The loaded partners (which we will compare)
  std::vector<Structure>              m_partners;

  //! The maps containing all the SSE for a given partner
  std::vector<Subdomains_map>         m_partner_maps;

  //! The names of the partners (for printing results)
  std::vector<string>                 m_partner_names;

  //! The filenames in which the results are printed
  std::map<string, string>            m_label_filenames;

  //! The lRMSD value for each label and structure
  std::map<string, std::vector<double> > m_label_lrmsd_map;

  //! The label classifier (described above)
  Label_classifier*                   m_label_classifier;

  //! The molecular aligner (described above)
  Molecular_aligner*                  m_aligner;

  //! The molecular distance computer
  Molecular_distance                  m_distance_computer;

public:

  //! This constructor takes as input two iterators which span accross the range of loaded partners
  // and a label classifier
  template <class InputIterator>
  T_Subdomain_comparator(InputIterator begin, InputIterator end, Label_classifier* ll) :
    m_label_classifier(ll)
  {
    unsigned classifier_index = 0;
    while(begin != end)
      {
        Structure new_partner;
        Subdomains_map new_map;
        Label_traits::set_current_set_of_labels_index(classifier_index);
        
        // For each partner, load the residues and get the corresponding subdomain map
        load_partner(begin->residues_begin(), begin->residues_end(), new_partner, new_map);
        m_partners.push_back(new_partner);
        m_partner_maps.push_back(new_map);
        
        begin++;
        
        // The classifier index needs to be incremented to correspond to the correct partner
        classifier_index++;
      }
  };
  
  ~T_Subdomain_comparator()
  {
    if (m_label_classifier != NULL)
      delete m_label_classifier;
  };

  //! Compare one partner to another (only compares the same labels)
  void one_to_one_comparison(unsigned i, unsigned j);

  void run(bool all_to_all);

  template <class InputIterator>
  void set_partner_names(InputIterator begin, InputIterator end);
  

private:

  //! Load a partner (initializes the corresponding subdomain map)
  template <class InputIterator>
  void load_partner(InputIterator begin, InputIterator end, Structure& partner, Subdomains_map& map);


  //! Copies the coordinates of a structure (given by in iterator range) in the output iterator
  template <class InputIterator, class OutputIterator>
  OutputIterator copy_coordinates(InputIterator begin, 
				  InputIterator end, 
				  OutputIterator out);

  //! Copies the residues of the structure (given by an iterator range) in the output iterator 
 template <class InputIterator, class OutputIterator>
 OutputIterator copy_structure(InputIterator begin, 
			       InputIterator end, 
			       OutputIterator out);

  //! Get the structure corresponding to the given label
  void get_corresponding_structure(const string& label,
				   const Subdomains_map& structures,
				   Structure& structure);

  //! Compares the structures passed as parameters (if they are of the same size)
  double compare_structures(const Structure& struct_one, const Structure& struct_two);

  //! Aligns the structures and then compares them
  double align_and_compare_structures(const Structure& struct_one, const Structure& struct_two);

  //! Records the computed distance in the file (as referenced in m_label_filenames)
  void record_distance_in_file(double distance, string label, unsigned index, string partner_name);

  void create_all_to_all_subdomains_map(Subdomains_map& new_map);

  void add_partner_labels(unsigned partner_index, Subdomains_map& new_map);

  void all_to_all_structures_comparison();

  void write_all_pymol_scripts();

  void  write_pymol_script(unsigned i);



  
};

//Implementation


template <class Structure, class MolecularDistance, class PartnerLabelTraits, class MolecularAligner>
void
T_Subdomain_comparator<Structure, MolecularDistance,  PartnerLabelTraits, MolecularAligner>:: 
run(bool all_to_all)
{
  if(all_to_all)
    this->all_to_all_structures_comparison();
  else
    {
      if(m_partner_maps.size() == 2)
        one_to_one_comparison(0, 1);
      else
        {
          for(unsigned i = 0; i < m_partner_maps.size(); i++)
            for(unsigned j = 0; j <= i ; j++)
              one_to_one_comparison(i, j);
          
          write_all_pymol_scripts();
        }
    }
};

template <class Structure, class MolecularDistance, class PartnerLabelTraits, class MolecularAligner>
void 
T_Subdomain_comparator<Structure, MolecularDistance, PartnerLabelTraits, MolecularAligner>:: 
one_to_one_comparison(unsigned i, unsigned j)
{

  const Subdomains_map& first_structures = this->m_partner_maps[i];
  const Subdomains_map& second_structures = this->m_partner_maps[j];
  std::set<string> processed_labels;
  for(typename Subdomains_map::const_iterator it_one = first_structures.begin(); it_one != first_structures.end(); it_one++)
    {
      if(it_one->first.compare("A") == 0) continue;

      // We use a multimap from labels to atoms. Therefore we must check the current label hasn't already been processed
      if(processed_labels.find(it_one->first) != processed_labels.end()) continue;
      bool shared_structure = false;  
      if(i == j) {this->record_distance_in_file(0, it_one->first, j, this->m_partner_names[i]); processed_labels.insert(it_one->first); continue;}
      for(typename Subdomains_map::const_iterator it_two = second_structures.begin(); it_two != second_structures.end(); it_two++)
        {
          if(processed_labels.find(it_one->first) != processed_labels.end()) continue;
	  
          if(it_one->first.compare(it_two->first) == 0)
            {
              Structure struct_one, struct_two;
              double distance;

              shared_structure = true;
              
              this->get_corresponding_structure(it_one->first, first_structures, struct_one);
              this->get_corresponding_structure(it_two->first, second_structures, struct_two);
              
              if (struct_one.size() == struct_two.size())
                distance = this->compare_structures(struct_one, struct_two);
              else
                distance = this->align_and_compare_structures(struct_one, struct_two);
              
              processed_labels.insert(it_one->first);
              
              // If there are only two partners we just print the results to the standard output
              if(this->m_partner_maps.size() == 2) {std::cout << it_one->first << ": " << distance << std::endl; continue; }
              
              this->record_distance_in_file(distance, it_one->first, j, this->m_partner_names[i]);

              if(this->m_label_lrmsd_map.find(it_one->first) == this->m_label_lrmsd_map.end())
                {
                  std::vector<double> lrmsds;
                  lrmsds.push_back(distance);
                  this->m_label_lrmsd_map[it_one->first] = lrmsds;
                }
              else
                this->m_label_lrmsd_map[it_one->first].push_back(distance);
            }
        }
      if(!shared_structure && this->m_partner_maps.size() > 2)
        {
          this->record_distance_in_file(-1, it_one->first, j, this->m_partner_names[i]);
          processed_labels.insert(it_one->first);
        }
    }
};


template <class Structure, class MolecularDistance, class PartnerLabelTraits, class MolecularAligner>
void 
T_Subdomain_comparator<Structure, MolecularDistance, PartnerLabelTraits, MolecularAligner>::
create_all_to_all_subdomains_map(Subdomains_map& new_map)
{
  for(unsigned i = 0; i < m_partner_maps.size(); i++)
    {
      add_partner_labels(i, new_map);
    }
};

template <class Structure, class MolecularDistance, class PartnerLabelTraits, class MolecularAligner>
void 
T_Subdomain_comparator<Structure, MolecularDistance, PartnerLabelTraits, MolecularAligner>::
add_partner_labels(unsigned partner_index, Subdomains_map& new_map)
{
  Subdomains_map& partner = this->m_partner_maps[partner_index];
  std::set<string> processed_labels;
  std::pair <typename Subdomains_map::iterator, typename  Subdomains_map::iterator> r_it;
  
  for(typename Subdomains_map::iterator it = partner.begin(); it != partner.end(); it++)
    {
      if(it->first.compare("A") == 0) continue;
      std::stringstream ss;
      ss << m_partner_names[partner_index] << "_" << it->first;

      // We use a multimap from labels to atoms. Therefore we must check the current label hasnt already been processed
      if(processed_labels.find(it->first) != processed_labels.end()) continue;
      
      r_it = partner.equal_range(it->first);
      for(; r_it.first != r_it.second; r_it.first++)
	{
	  new_map.insert(std::make_pair(ss.str(), (r_it.first)->second) );
	}

      
    }
};

template <class Structure, class MolecularDistance, class PartnerLabelTraits, class MolecularAligner>
void 
T_Subdomain_comparator<Structure, MolecularDistance, PartnerLabelTraits, MolecularAligner>:: 
all_to_all_structures_comparison()
{
  Subdomains_map all_structures_map;
  std::set<string> first_processed_structures, processed_names;
  std::ofstream out("distance_matrix.txt");
  create_all_to_all_subdomains_map(all_structures_map); //Create the subdomain map (containing all the structures)
  std::cout << "Created map, launching comparisons..." << std::endl;

  // Initialize the output file
  for(typename Subdomains_map::const_iterator it_one = all_structures_map.begin(); it_one != all_structures_map.end(); it_one++)
    {
      if(processed_names.find(it_one->first) != processed_names.end()) continue;
      out << "\t" << it_one->first;
      processed_names.insert(it_one->first);
    }

  out << std::endl;

  //Iterate over all structures and do a one to one comparison
  for(typename Subdomains_map::const_iterator it_one = all_structures_map.begin(); it_one != all_structures_map.end(); it_one++)
    {
      if(first_processed_structures.find(it_one->first) != first_processed_structures.end()) continue;
      std::set<string> second_processed_structures;
      Structure struct_one;
      
      this->get_corresponding_structure(it_one->first, all_structures_map, struct_one);

      out << it_one->first;
      
      for(typename Subdomains_map::const_iterator it_two = all_structures_map.begin(); it_two != all_structures_map.end(); it_two++)
	{
	 				 
	  if(second_processed_structures.find(it_two->first) != second_processed_structures.end()) continue;

	  if(it_one == it_two) {out << "\t"; second_processed_structures.insert(it_two->first); continue; }

	  Structure struct_two;
	  double distance;

	  this->get_corresponding_structure(it_two->first, all_structures_map, struct_two);
	      
	  if (struct_one.size() == struct_two.size())
	    distance = this->compare_structures(struct_one, struct_two);
	  else
	    distance = this->align_and_compare_structures(struct_one, struct_two);

	  out << "\t" << distance;
	  
	  second_processed_structures.insert(it_two->first);
	  
	}
      first_processed_structures.insert(it_one->first);
      out << std::endl;
    }

  out.close();
};

template <class Structure, class MolecularDistance, class PartnerLabelTraits, class MolecularAligner>
void
T_Subdomain_comparator<Structure, MolecularDistance, PartnerLabelTraits, MolecularAligner>::
record_distance_in_file(double distance, string label, unsigned index, string partner_name)
{
  string filename;
  ofstream out; 
  if(this->m_label_filenames.find(label) == m_label_filenames.end())
    {
      filename = label;
      filename.append(".dist");
      this->m_label_filenames.insert(std::make_pair(label, filename));
      out.open(filename.c_str());

      //Its a new file so we must write the preamble
      out << "Names";
      for(unsigned i = 0; i < this->m_partner_names.size(); i++)
        out << "\t" << this->m_partner_names[i];
    }
  else
    {
      filename = this->m_label_filenames[label];
      out.open(filename.c_str(), ios_base::app);
    }
  if(index == 0) out << std::endl << partner_name;
  out << "\t" << setprecision(2) << fixed << distance;
  out.close();
};

template <class Structure, class MolecularDistance, class PartnerLabelTraits, class MolecularAligner>
template <class InputIterator>
void
T_Subdomain_comparator<Structure, MolecularDistance, PartnerLabelTraits, MolecularAligner>::
set_partner_names(InputIterator begin, InputIterator end)
{
  while(begin != end)
    {
      m_partner_names.push_back(*begin);
      begin++;
    }
};

template <class Structure, class MolecularDistance, class PartnerLabelTraits, class MolecularAligner>
template <class InputIterator>
void
T_Subdomain_comparator<Structure, MolecularDistance, PartnerLabelTraits, MolecularAligner>::
load_partner(InputIterator begin, InputIterator end, Structure& partner, Subdomains_map& map)
{
  while(begin != end)
    {
      partner.push_back(*begin);
      std::pair<bool, Label> pair = (*m_label_classifier)(*begin);
      //XRT: CHANGE THE COMPARE "A" FOR THE FINAL VERSION
      if (pair.first and (Label_traits::to_string(pair.second).compare("A") != 0))
        map.insert(std::make_pair(Label_traits::to_string(pair.second), partner.back()));
      begin++;
    }
};

template <class Structure, class MolecularDistance, class PartnerLabelTraits, class MolecularAligner>
double
T_Subdomain_comparator<Structure, MolecularDistance, PartnerLabelTraits, MolecularAligner>::
compare_structures(const Structure& struct_one, const Structure& struct_two)
{
      double distance;
      std::vector<double> coord_one, coord_two;
      std::vector<Conformation> conformations;
      
      copy_coordinates(struct_one.begin(), struct_one.end(), std::back_inserter(coord_one));
      copy_coordinates(struct_two.begin(), struct_two.end(), std::back_inserter(coord_two));
      conformations.push_back(Conformation(coord_one.size(), coord_one.begin(), coord_one.end()));
      conformations.push_back(Conformation(coord_two.size(), coord_two.begin(), coord_two.end()));
      return m_distance_computer(conformations[0], conformations[1]);


};

template <class Structure, class MolecularDistance, class PartnerLabelTraits, class MolecularAligner>
double
T_Subdomain_comparator<Structure, MolecularDistance, PartnerLabelTraits, MolecularAligner>::
align_and_compare_structures(const Structure& struct_one, const Structure& struct_two)
{
  double distance;
  std::vector<double> coord_one, coord_two;
  std::vector<Conformation> conformations;
  Alignment_type alignment;
  Structure aligned_struct_one, aligned_struct_two;
  
  m_aligner = new Molecular_aligner(struct_one, struct_two);
  m_aligner->align();
  
  alignment = m_aligner->get_alignment();

  if(alignment.size() == 0)
    return std::numeric_limits<double>::max();

  for(unsigned i = 0; i < alignment.size(); i++)
    {
      coord_one.push_back(struct_one[alignment[i].first].x());
      coord_one.push_back(struct_one[alignment[i].first].y());
      coord_one.push_back(struct_one[alignment[i].first].z());
      
      coord_two.push_back(struct_two[alignment[i].second].x());
      coord_two.push_back(struct_two[alignment[i].second].y());
      coord_two.push_back(struct_two[alignment[i].second].z());
    }
  
  conformations.push_back(Conformation(coord_one.size(), coord_one.begin(), coord_one.end()));
  conformations.push_back(Conformation(coord_two.size(), coord_two.begin(), coord_two.end()));
  return m_distance_computer(conformations[0], conformations[1]);  
};

template <class Structure, class MolecularDistance, class PartnerLabelTraits, class MolecularAligner>
void
T_Subdomain_comparator<Structure, MolecularDistance, PartnerLabelTraits, MolecularAligner>::
get_corresponding_structure(const string& label, const Subdomains_map& structures, Structure& structure)
{
  std::pair <typename Subdomains_map::const_iterator, typename  Subdomains_map::const_iterator> it;
  it = structures.equal_range(label);
  copy_structure(it.first, it.second, back_inserter(structure));
};


template <class Structure, class MolecularDistance, class PartnerLabelTraits, class MolecularAligner>
template <class InputIterator, class OutputIterator>
OutputIterator 
T_Subdomain_comparator<Structure, MolecularDistance, PartnerLabelTraits, MolecularAligner>::
copy_structure(InputIterator begin, 
	       InputIterator end, 
	       OutputIterator out)
{
  for(InputIterator it = begin; it != end; it++)
    {
      *out = it->second;
    }
  return out;
};

template <class Structure, class MolecularDistance, class PartnerLabelTraits, class MolecularAligner>
template <class InputIterator, class OutputIterator>
OutputIterator 
T_Subdomain_comparator<Structure, MolecularDistance, PartnerLabelTraits, MolecularAligner>::
copy_coordinates(InputIterator begin, 
                 InputIterator end, 
                 OutputIterator out)
{
  for(InputIterator it = begin; it != end; it++)
    {
      *out = it->x();
      *out = it->y();
      *out = it->z();
    }
  return out;
};


template <class Structure, class MolecularDistance, class PartnerLabelTraits, class MolecularAligner>
void
T_Subdomain_comparator<Structure, MolecularDistance, PartnerLabelTraits, MolecularAligner>::
write_all_pymol_scripts()
{
  for(unsigned i = 0; i < this->m_partner_maps.size(); i++)
    write_pymol_script(i);
}

template <class Structure, class MolecularDistance, class PartnerLabelTraits, class MolecularAligner>
void
T_Subdomain_comparator<Structure, MolecularDistance, PartnerLabelTraits, MolecularAligner>::
write_pymol_script(unsigned i)
{
  std::ofstream out; 
  std::stringstream ss_name;
  std::stringstream ss_all_selection;

  //We write the script for structure i
  const Subdomains_map& structures = this->m_partner_maps[i];
  ss_name << this->m_partner_names[i] << "_script.pml";
  out.open(ss_name.str().c_str());

  //We must keep the medians (for the color map range)
  std::vector<double> medians;

  //We must keep a global selection to restrict the color map to the SSE
  ss_all_selection << "select all_sse, resi ";
  std::string previous_sse = ""; 

  for(typename Subdomains_map::const_iterator it = structures.begin(); it != structures.end(); it++)
    {
      if(it->first.compare(previous_sse) == 0) continue;
      previous_sse = it->first;

      //We get the SSE element
      std::stringstream ss_script;
      Structure structure;
      this->get_corresponding_structure(it->first, structures, structure);

      //We write the pymol selection
      typename Structure::iterator s_it = structure.begin();
      ss_script << "select " << it->first << ", resi " << s_it->residue_sequence_number();
      if(it == structures.begin())
        ss_all_selection << s_it->residue_sequence_number();
      else
        ss_all_selection << "+" << s_it->residue_sequence_number();
      s_it++;

      for(;s_it != structure.end(); s_it++)
        {
          ss_script << "+" << s_it->residue_sequence_number();
          ss_all_selection << "+"  << s_it->residue_sequence_number();
        }

      ss_script << std::endl;

      //We get the median of distances XRT: RENAME THIS TO MOLECULAR DISTANCE IN FINAL VERSION
      std::vector<double> lrmsds = this->m_label_lrmsd_map[it->first];
      if(lrmsds.size() < 3) continue; 
      std::nth_element(lrmsds.begin(), lrmsds.begin() + lrmsds.size() / 2, lrmsds.end());
      double median = lrmsds[lrmsds.size()/2];
      
      //We record the median
      medians.push_back(median);
      std::cout << it->first << " " << median << std::endl;

      //We alter the b_factor (which is what we use for the color map)
      ss_script << "alter " << it->first << ", b=" << median << std::endl;

      out << ss_script.str() << std::endl;
    }

  //Instantiate the color map min and max
  std::vector<double>::iterator min_it, max_it;
  min_it = std::min_element(medians.begin(), medians.end());
  max_it = std::max_element(medians.begin(), medians.end());
  out << ss_all_selection.str() << std::endl;
  out << "color gray70" << std::endl;
  out << "spectrum b, red_blue, all_sse, minimum="<< *min_it << ", maximum=" << *max_it << std::endl;
  out.close();

};


// template <class Structure, MolecularDistance, PartnerLabelTraits>
// T_Subdomain_comparator<Structure, MolecularDistance>::
// struct Get_label_identifier
// {
// private:
  
//   Label_classifier* m_classifier;
  
// public:
  
//   inline void set_label_classifier(Label_classifier& classifier)
//   {
//     this->m_classifier = &classifier;
//   }
  
//   inline std::string operator()(Residue p)const
//   {
//     std::pair<bool, typename Label_traits::Label> pair = (*this->m_classifier)(p);
    
//     if(!pair.first) return "";
//     else return Label_traits::to_string(pair.second);
//   }
  
//   inline bool is_null_identifier(Residue)const
//   {
//     return (*this)(p).compare("") == 0;
//   }
  
// };

#endif
