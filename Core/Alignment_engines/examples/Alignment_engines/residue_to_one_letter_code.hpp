template<class Residue>
char residue_to_one_letter_code(const Residue& res)
{
  std::string name = res.residue_name();
  if(name.compare("ALA") == 0)
    return 'A';
  else if(name.compare("ARG") == 0)
    return 'R';
  else if(name.compare("ASN") == 0)
    return 'N';
  else if(name.compare("ASP") == 0)
    return 'D';
  else if(name.compare("ASX") == 0)
    return 'B';
  else if(name.compare("CYS") == 0)
    return 'C';
  else if(name.compare("GLU") == 0)
    return 'E';
  else if(name.compare("GLN") == 0)
    return 'Q';
  else if(name.compare("GLX") == 0)
    return 'Z';
  else if(name.compare("GLY") == 0)
    return 'G';
  else if(name.compare("HIS") == 0)
    return 'H';
  else if(name.compare("ILE") == 0)
    return 'I';
  else if(name.compare("LEU") == 0)
    return 'L';
  else if(name.compare("LYS") == 0)
    return 'K';
  else if(name.compare("MET") == 0)
    return 'M';
  else if(name.compare("PHE") == 0)
    return 'F';
  else if(name.compare("PRO") == 0)
    return 'P';
  else if(name.compare("SER") == 0)
    return 'S';
  else if(name.compare("THR") == 0)
    return 'T';
  else if(name.compare("TRP") == 0)
    return 'W';
  else if(name.compare("TYR") == 0)
    return 'Y';
  else if(name.compare("VAL") == 0)
    return 'V';
  else
    return 'X';
}
