#include <iostream>
#include <fstream>
#include <cstdlib>
#include <vector>

int main (int argc, char **argv)
{
  if (argc <  2)
    {
      std::cerr << "Usage: " << argv[0] 
		<< " alignment_file.txt" 
		<< std::endl;
      exit(EXIT_SUCCESS);
    }

  std::ifstream align_fs(argv[1]);
  std::string line;
  std::string current_seq;
  int seq_indx = -1;
  std::vector<std::string> seqs;
  

  while (!align_fs.eof())
    {
      std::getline(align_fs, line);
      std::cout << line.compare(">SEQUENCE ..") 
		<< " " << seq_indx
		<< std::endl;
      
      if (line.compare(">SEQUENCE ..") == 0)
	{
	  if (seq_indx > -1)
	    {
	      seqs.push_back(current_seq);
	      current_seq = "";
	    }
	  seq_indx++;
	}
      else if (line[0] != '>' && line[0] != ';' 
	  && line[0] != '#' && line.size() != 0)
	  {
	    current_seq += line;
	  }
    }
  seqs.push_back(current_seq);  
  align_fs.close();

  for (unsigned i = 0; i < seqs.size(); i++)
    std::cout << seqs[i] << std::endl;

  return 0;
}
