#ifndef _RNA_DISTANCE_WRAPPER_H_
#define _RNA_DISTANCE_WRAPPER_H_


template<class TConformation> 
double T_basepair_distance(TConformation& c1,  TConformation& c2){


  int match = 0;
  int str1_par = 0;
  int str2_par = 0;

  for (int i = 0; i < c1.get_conf_as_point().dimension(); i++) {
    // count pairs c1
    if (c1.get_conf_as_point().cartesian(i) != 0  && c1.get_conf_as_point().cartesian(i) > i) {  //'('
      str1_par++;
      // count '(' that does match
      if (c1.get_conf_as_point().cartesian(i) == c2.get_conf_as_point().cartesian(i)) {
        match++;
      }
    }
    // count pairs c2
    if (c2.get_conf_as_point().cartesian(i)!= 0 && c2.get_conf_as_point().cartesian(i) > i) 
      str2_par++;
  }

  // return all pairs minus those that matches
  return str1_par+str2_par-(2*match);
}

// extern "C"{
// /*Adapted from utils.c of Barriers */
// extern void *space_d(size_t size)
// {
//     void *pointer;
//     if ( (pointer = (void *) calloc(1, size)) == NULL) {
//       fprintf(stderr, "SPACE allocation failure -> no memory");
//     }
//     return  pointer;
// }
// extern short *make_pair_table_d(const char *structure)
// {
//   /* returns array representation of structure.
//      table[i] is 0 if unpaired or j if (i.j) pair.  */
//   int i,j,hx;
//   int length;
//   short *stack;
//   short *table;
  
//   length = strlen(structure);
//   stack = (short *) space_d(sizeof(short)*(length+1));
//   table = (short *) space_d(sizeof(short)*(length+2));
//   table[0] = length;
  
//   for (hx=0, i=1; i<=length; i++) {
//     switch (structure[i-1]) {
//     case '(': 
//       stack[hx++]=i;
//       break;
//     case ')':
//       j = stack[--hx];
//       if (hx<0) {
// 	fprintf(stderr, "%s\n", structure);
// 	fprintf(stderr, "unbalanced brackets in make_pair_table");
//       }
// 	 table[i]=j;
// 	 table[j]=i;
// 	 break;
//        default:   /* unpaired base, usually '.' */
// 	 table[i]= 0;
// 	 break;
//       }
//    }
//    if (hx!=0) {
//       fprintf(stderr, "%s\n", structure);
//       fprintf(stderr, "unbalanced brackets in make_pair_table");
//    }
//    free(stack);
//    return(table);
// }
//  int bp_distance_d(const char *str1, const char *str2)
// {
//   /* dist = {number of base pairs in one structure but not in the other} */
//   /* same as edit distance with pair_open pair_close as move set */
//    int dist,i,l;
//    short *t1, *t2;

//    dist = 0;
//    t1 = make_pair_table_d(str1);
//    t2 = make_pair_table_d(str2);

//    l = (t1[0]<t2[0])?t1[0]:t2[0];    /* minimum of the two lengths */
   
//    for (i=1; i<=l; i++)
//       if (t1[i]!=t2[i]) {
// 	if (t1[i]>i) dist++;
// 	if (t2[i]>i) dist++;
//       }
//    free(t1); free(t2);
//    return dist;
// }
// }

template<class TConformation> 
double T_hamming_distance( TConformation& c1,  TConformation& c2){

  int no_match = 0;

  for (int i = 0; i< c1.get_conf_as_point().dimension(); i++) {

    if (c1.get_conf_as_point().cartesian(i) != c2.get_conf_as_point().cartesian(i)) 
      no_match++;
  }
  std::cout<<"Hamming distance "<<no_match<<std::endl;

  // return nb of pairs that don't match
  return no_match;
}



#endif

