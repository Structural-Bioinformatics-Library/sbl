#ifndef _RNA_DECODER_HPP_
#define _RNA_DECODER_HPP_

#ifndef CPLUSPLUS
#define CPLUSPLUS
#endif

extern "C" 
{
#include "utils.h"
}

#include <ctype.h>
#define NBASES 8
/*@notnull@*/

// /*------------------------------------------------------------------------*/
// void nrerror(const char message[])       /* output message upon error */
// {
//   fprintf(stderr, "\n%s\n", message);
//   exit(EXIT_FAILURE);
// }


static const char Law_and_Order[] = "_ACGUTXKI";
static int BP_pair[NBASES][NBASES]=
  /* _  A  C  G  U  X  K  I */
  {{ 0, 0, 0, 0, 0, 0, 0, 0},
   { 0, 0, 0, 0, 5, 0, 0, 5},
   { 0, 0, 0, 1, 0, 0, 0, 0},
   { 0, 0, 2, 0, 3, 0, 0, 0},
   { 0, 6, 0, 4, 0, 0, 0, 6},
   { 0, 0, 0, 0, 0, 0, 2, 0},
   { 0, 0, 0, 0, 0, 1, 0, 0},
   { 0, 6, 0, 0, 5, 0, 0, 0}};

#define MAXALPHA 20       /* maximal length of alphabet */


static short alias[MAXALPHA+1];
static int spair[MAXALPHA+1][MAXALPHA+1];
/* rtype[spair[i][j]]:=spair[j][i] */
static int rtype[8] = {0, 2, 1, 4, 3, 6, 5, 7};
// to be set according to input
static int energy_set= 0;
static int noGU=0;
static char *nonstandards = (char *)0;

/* for backward compatibility */
#define ENCODE(c) encode_char(c)

/*@+boolint +charint@*/
/*@null@*/

//start to paste

static int encode_char(char c) {
  /* return numerical representation of base used e.g. in pair[][] */
  int code;
  if (energy_set>0) code = (int) (c-'A')+1;
  else {
    const char *pos;
    pos = strchr(Law_and_Order, c);
    if (pos==NULL) code=0;
    else code = (int) (pos-Law_and_Order);
    if (code>5) code = 0;
    if (code>4) code--; /* make T and U equivalent */
  }
  return code;
}

static void make_pair_matrix()
{
  int i,j;

  if (energy_set==0) {
    for (i=0; i<5; i++) alias[i] = (short) i;
    alias[5] = 3; /* X <-> G */
    alias[6] = 2; /* K <-> C */
    alias[7] = 0; /* I <-> default base '@' */
    for (i=0; i<NBASES; i++) {
      for (j=0; j<NBASES; j++)
	spair[i][j] = BP_pair[i][j];
    }
    if (noGU) spair[3][4] = spair[4][3] =0;
    if (nonstandards!=NULL) {  /* allow nonstandard bp's */
      for (i=0; i<(int)strlen(nonstandards); i+=2)
	spair[encode_char(nonstandards[i])]
	  [encode_char(nonstandards[i+1])]=7;
    }
    for (i=0; i<NBASES; i++) {
      for (j=0; j<NBASES; j++)
	rtype[spair[i][j]] = spair[j][i];
    }
  } else {
    for (i=0; i<=MAXALPHA; i++) {
      for (j=0; j<=MAXALPHA; j++)
	spair[i][j] = 0;
    }
    if (energy_set==1) {
      for (i=1; i<MAXALPHA;) {
	alias[i++] = 3;  /* A <-> G */
	alias[i++] = 2;  /* B <-> C */
      }
      for (i=1; i<MAXALPHA; i++) {
	spair[i][i+1] = 2;    /* AB <-> GC */
	i++;
	spair[i][i-1] = 1;    /* BA <-> CG */
      }
    }
    else if (energy_set==2) {
      for (i=1; i<MAXALPHA;) {
	alias[i++] = 1;  /* A <-> A*/
	alias[i++] = 4;  /* B <-> U */
      }
      for (i=1; i<MAXALPHA; i++) {
	spair[i][i+1] = 5;    /* AB <-> AU */
	i++;
	spair[i][i-1] = 6;    /* BA <-> UA */
      }
    }
    else if (energy_set==3) {
      for (i=1; i<MAXALPHA-2; ) {
	alias[i++] = 3;  /* A <-> G */
	alias[i++] = 2;  /* B <-> C */
	alias[i++] = 1;  /* C <-> A */
	alias[i++] = 4;  /* D <-> U */
      }
      for (i=1; i<MAXALPHA-2; i++) {
	spair[i][i+1] = 2;    /* AB <-> GC */
	i++;
	spair[i][i-1] = 1;    /* BA <-> CG */
	i++;
	spair[i][i+1] = 5;    /* CD <-> AU */
	i++;
	spair[i][i-1] = 6;    /* DC <-> UA */
      }
    }
    else nrerror("What energy_set are YOU using??");
    for (i=0; i<=MAXALPHA; i++) {
      for (j=0; j<=MAXALPHA; j++)
	rtype[spair[i][j]] =spair[j][i];
    }
  }
}

static short *encode_sequence(const char *sequence, short how){
  unsigned int i,l = (unsigned int)strlen(sequence);
  short         *S = (short *) malloc((l+2)*sizeof(short));

  switch(how){
    /* standard encoding as always used for S */
  case 0:   for(i=1; i<=l; i++) /* make numerical encoding of sequence */
      S[i]= (short) encode_char(toupper(sequence[i-1]));
    S[l+1] = S[1];
    S[0] = (short) l;
    break;
    /* encoding for mismatches of nostandard bases (normally used for S1) */
  case 1:   for(i=1; i<=l; i++)
      S[i] = alias[(short) encode_char(toupper(sequence[i-1]))];
    S[l+1] = S[1];
    S[0] = S[l];
    break;
  }

  return S;
}


static bool isSeq(const char *p)
{
  if (strlen(p)<2) return false;
  // check first two chars - should be enough
  switch (p[0]){
  case 'A':
  case 'C':
  case 'G':
  case 'T':
  case 'U':
  case 'a':
  case 'c':
  case 'g':
  case 't':
  case 'u': switch (p[1]){
    case 'A':
    case 'C':
    case 'G':
    case 'T':
    case 'U':
    case 'a':
    case 'c':
    case 'g':
    case 't':
    case 'u': return true;
    }
  default : return false;
  }
}
static bool isStruct(const char *p)
{
  // check first two chars - should be enough
  if (strlen(p)<2) return false;
  if ((p[0]=='.' || p[0]=='(' || p[0]==')') && (p[1]=='.' || p[1]=='(' ||
						p[1]==')')) return true;
  else return false;
}
static inline char to16(unsigned short num) {
  if (num<10) return '0'+num;
  else return 'a'+num-10;
}

//convert rgb to #rgb
static char *rgb(unsigned short red, unsigned short green, unsigned short blue)
{
  static char rgbchar[8];
  rgbchar[0]='#';

  red %= 256;
  blue %= 256;
  green %= 256;

  rgbchar[1]=to16(red/16);
  rgbchar[2]=to16(red%16);
  rgbchar[3]=to16(green/16);
  rgbchar[4]=to16(green%16);
  rgbchar[5]=to16(blue/16);
  rgbchar[6]=to16(blue%16);
  rgbchar[7]='\0';

  return rgbchar;
}

static char *rgb_d(double red, double green, double blue) {
  return rgb((unsigned short) red*255, (unsigned short) green*255, (unsigned short) blue*255);
}



class RNA_decoder{
 
  char *  seq;
  short int * s0;
  short int * s1;
public:
  RNA_decoder():
    seq(NULL), s0(NULL),s1(NULL) {}
  
  void transform_dot_bracket_to_vector_of_coords(std::string& structure, std::vector<unsigned>& perm_structure){
    char* c_structure =const_cast<char*>(structure.c_str());
    double energy = 0 ;
    transform_line_to_vector_of_coords(c_structure,perm_structure,energy,false);
  }
  
  void transform_line_to_vector_of_coords(char* line, std::vector<unsigned>& coords, double& energy,bool is_sequence) {


    // read seq
    int num = 0;

    
    if (is_sequence) {
      char *seq2 = strtok(line, " ");
      seq = (char*) malloc((strlen(seq2)+1)*sizeof(char));
      strcpy(seq, seq2);
      make_pair_matrix();
      s0 = encode_sequence(seq, 0);
      s1 = encode_sequence(seq, 1);
    }
    else{

      //read structs
      //only one line
      short *tmp = NULL;
      double energy_tmp;
      bool has_energy = false;
      char *p;
      p = strtok(line, " ");
  
      //  for (unsigned i =0; i < p[0])
      while (p !=NULL && (!has_energy || tmp != NULL)) {
	// is struct?
	      
	if (isStruct(p)) {
	  if (tmp) free(tmp); // only one struct
	  tmp = make_pair_table(p);
	  has_energy = false;
	}           
	else {
	  //is energy?
	  if (sscanf(p, "%lf", &energy_tmp)==1) {
	    has_energy = true;
	    // printf("energy r %f\n", energy_tmp);
	  }
	}
	p = strtok(NULL, " ");
	      
      }
      

      // add info:
      if (tmp) {
	int i=0;
	for(i=1; i<tmp[0]+1; i++){
	  if(tmp[i] == 0)
	    coords.push_back(i);
	  else
	    coords.push_back(tmp[i]);
	}// here come the vector
	
	srand(std::time(NULL));
	double perturbation = ( double(rand()) / double(RAND_MAX))* pow(10,-3);
	energy_tmp = energy_tmp + perturbation;
	energy = (has_energy?energy_tmp:0.0);// here to get the energy
	
      } 
      else {
	// line without struct???
	fprintf(stderr, "WARNING: line %d without struct: %s\n", num, line);
      }
      
    }
    //free(line);
    
    
  }
  
  
};

#endif
