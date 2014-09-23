// file Emboss_needle_markx10_alignment_loader.cpp

#include "Emboss_needle_markx10_alignment_loader.hpp"

void 
Emboss_needle_markx10_alignment_loader::
read_alignment_and_statistics(std::vector<std::string> &aligned_sequences,
			      std::map<std::string, float> &statistics)
{
  std::ifstream align_fs(this->alignment_file_path.c_str());
  assert(align_fs.good());
  std::string line;
  std::string current_seq;
  int seq_indx = -1;

  while (!align_fs.eof())
    {
      getline(align_fs, line);
      
      if (line.find("# Length") == 0)
	{
	  std::string dummy1, dummy2, length_str;
	  std::stringstream ss;
	  ss << line;
	  ss >> dummy1 >> dummy2 >> length_str;
	  float length =  atof(length_str.c_str());
	  statistics["length"] = length;	  
	}
      else if (line.find("# Identity") == 0)
	{
	  std::string dummy1, dummy2, dummy3, identity_str;
	  std::stringstream ss;
	  ss << line;
	  ss >> dummy1 >> dummy2 >> dummy3 >> identity_str;
	  float identity =  atof(identity_str.c_str());
	  statistics["identity"] = identity;	    
	}
      else if (line.find("# Similarity") == 0)
	{
	  std::string dummy1, dummy2, dummy3, similarity_str;
	  std::stringstream ss;
	  ss << line;
	  ss >> dummy1 >> dummy2 >> dummy3 >> similarity_str;
	  float similarity =  atof(similarity_str.c_str());
	  statistics["similarity"] = similarity;	    
	}
      else if (line.find("# Gaps") == 0)
	{
	  std::string dummy1, dummy2, dummy3, gaps_str;
	  std::stringstream ss;
	  ss << line;
	  ss >> dummy1 >> dummy2 >> dummy3 >> gaps_str;
	  float gaps =  atof(gaps_str.c_str());
	  statistics["gaps"] = gaps;	    
	}
      if (line.find("# Score") == 0)
	{
	  std::string dummy1, dummy2, score_str;
	  std::stringstream ss;
	  ss << line;
	  ss >> dummy1 >> dummy2 >> score_str;
	  float score =  atof(score_str.c_str());
	  statistics["score"] = score;	  
	}

      // we have reached a new sequence
      if (line.find(">sequence") == 0)
	{
	  // if this is not the first, push the last one
	  // in the container. It must be complete.
	  if (seq_indx > -1)
	    {
	      aligned_sequences.push_back(current_seq);
	      current_seq = "";
	    }
	  seq_indx++;
	}
      // this is the body of a sequence. Record it.
      else if (line[0] != '>' && line[0] != ';' 
	       && line[0] != '#' && line.size() != 0)
	{
	  current_seq += line;
	}
    }
  // push the last sequence in the container
  aligned_sequences.push_back(current_seq);  
  align_fs.close();
  // cleanup
  //  std::remove(this->alignment_file_path.c_str());
}
