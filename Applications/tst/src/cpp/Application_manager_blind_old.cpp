// template <class TreeTraits>
// void Application_manager_blind::compression_application(string typestr){
//   typedef Pruning_criterion::Representative Representative;
//   typedef Codelength_functor Codelength_f;
// //  typedef typename TreeTraits::Node_traits::Representative_type Representative;
// //  typedef typename TreeTraits::Codelength_functor_type Codelength_f;
//   
//   
//     //load the samples to be classified
//   //if(cy_name.empty()==false)
//   //  pclassify.load_point_cloud(cy_name);
// 
//   
//   T_RPTree<TreeTraits> t;
//   
//   t.bsize=split_size_threshold;
//   // build the tree
//   t.recursive_split(pc);
// /////////////////////////////////////////////
//   
//   cerr<<endl<<"Let's prune the tree..."<<endl;
//   cout<<"Precision set to "<<precision<<endl;
//   TreeTraits::Codelength_functor_type::set_precision(precision);
// 
// //  cout<<"Number of wedges for integer spherical coordinates compression set to "<<wedges<<endl;
// //  TreeTraits::Codelength_functor_type::set_M(wedges);
// 
//   TreeTraits::Codelength_functor_type::set_dim(pc.get_dim());
// 
//   FT pruned_cost=t.prune();
//   cout<<"Cost after pruning "<<CGAL::to_double(pruned_cost)<<endl;
// 
//   
//   //kludge: just to see the compression rate
// /*  typename TreeTraits::Pruning_criterion_type Cost;
//   FT nocomp=0;
//   for(Point_cloud::point_d_iterator it=pc.get_begin_point_d();it!=pc.get_end_point_d();it++){
//     nocomp+=Cost.cost((*it) - CGAL::ORIGIN);
//   }
//   cout<<"Uncompressed cost "<<nocomp<<endl;*/
// 
// 
//   cout<<"Root cost"<<CGAL::to_double(t.get_root()->leaf_cost)<<endl;
//   
//   cout<<"Compression ratio wrt root "<<100.0*CGAL::to_double(pruned_cost/t.get_root()->leaf_cost)<<"%"<<endl;
//   
//   Codelength_f codelength;
//   
//   double coordinatewise_codelength=0.0;
//   for(Point_cloud::point_d_iterator it=pc.get_begin_point_d();it!=pc.get_end_point_d();it++){
//     coordinatewise_codelength+=codelength.cost(*it - CGAL::ORIGIN);
//   }
//   
//   cout<<"Coordinatewise coding cost "<<coordinatewise_codelength<<endl;
//   cout<<"Compression ratio wrt to coordinatewise coding "<<100.0*CGAL::to_double(pruned_cost)/coordinatewise_codelength<<"%"<<endl;
//   
//   cout<<"Only leaves' cost "<<CGAL::to_double(t.total_leaf_cost())<<endl;
//   
// /*  typename Weighted_flags<Kernel_d,Codelength_f>::fw_list_type  wcodebook;
//   t.get_codebook(wcodebook);
// 
//   Weighted_flags<Kernel_d,Codelength_f> wf(wcodebook);
//   //now we compute the best possible codelength, by representing each point of the point cloud using the most convenient flag
//   FT bestFit=0;
//   for(Point_cloud::point_d_iterator it=pc.get_begin_point_d();it!=pc.get_end_point_d();it++){
//     Point_d rep;
//     FT prob;
//     bestFit+=wf.highest_prob_flag(*it,rep,prob);
// 
//   }
// 
//   cout<<"Min data cost: "<<bestFit<<endl;*/
// /////////////////////////////////////////////
// 
//   
// //  cout<<"CODEBOOK"<<endl;
// //  for(typename Weighted_flags<Kernel_d,Codelength_f>::fw_list_iterator_type it=wcodebook.begin();it!=wcodebook.end();it++)
// //    cout<<it->first<<" weight: "<<it->second<<endl;
// 
// 
//   //quantization error calculation for the input data 
// //   if(false){
// //     vector<vector<FT> > quant_errors_at_level;
// //     for(Point_cloud::point_d_iterator it=pc.get_begin_point_d();it!=pc.get_end_point_d();it++){
// //       list<Representative> rep_list;
// //       t.classify(*it,rep_list);
// // 
// //       int level=0;
// //       for(typename list<Representative>::iterator it2=rep_list.begin();it2!=rep_list.end();it2++,level++){
// // 	if(quant_errors_at_level.size()<level+1){
// // 	  quant_errors_at_level.resize(quant_errors_at_level.size()+1);
// // 	  quant_errors_at_level[level].reserve(pc.get_size());
// // 	}
// // 	quant_errors_at_level[level].push_back(it2->distance(*it));
// //       }
// //     }
// //     
// //     //STATISTICS
// //     cout<<"quantization error for training data"<<endl;
// //     cout<<endl<<"level mean_q_error stdev_est"<<endl;
// //     T_mean_estimator<Kernel_d,vector<FT>::iterator> mean_est;
// //     T_variance_estimator<Kernel_d,vector<FT>::iterator> var_est;
// //     for(int level=0;level<quant_errors_at_level.size();level++)
// //       cout<<level<<" "<<mean_est(quant_errors_at_level[level].begin(),quant_errors_at_level[level].end())<<" "<<
// //   //      sqrt(var_est(quant_errors_at_level[level].begin(),quant_errors_at_level[level].end()) / (quant_errors_at_level[level].end()-quant_errors_at_level[level].begin())) <<endl;
// // 	CGAL::sqrt(CGAL::to_double(var_est(quant_errors_at_level[level].begin(),quant_errors_at_level[level].end()))) <<endl;
// //   }  
// 
// 
// 
// //   if(cy_name.empty()==false){
// //     //TWO SAMPLE TEST
// // 	
// //     std::ofstream ofs_two((cy_name+"_VS_"+if_name+typestr+".csv").c_str());
// // 
// //     if (! ofs_two.good()){
// //       std::cerr << "Fatal error: Cannot open file <" << twosample << ">\n";
// //       exit(EXIT_FAILURE);
// //     }
// //     
// //     ofs_two<<"RedVsRed , BlueVsRed"<<endl;
// // 
// //     for(Point_cloud::point_d_iterator it=pc.get_begin_point_d(),it2=pclassify.get_begin_point_d();(it!=pc.get_end_point_d())&&(it2!=pclassify.get_end_point_d());){
// //       if(it!=pc.get_end_point_d()){
// // 	list<Representative> rep_list;
// // 	t.classify(*it,rep_list);
// // 	ofs_two<<rep_list.back().distance(*it);
// // 	it++;
// //       }
// //       ofs_two<<", ";
// //       if(it2!=pclassify.get_end_point_d()){
// // 	list<Representative> rep_list;
// // 	t.classify(*it2,rep_list);
// // 	ofs_two<<rep_list.back().distance(*it2);
// // 	it2++;
// //       }
// //       ofs_two<<endl;
// // 
// //     }
// //     
// // 	
// //   }
// 
//   
//   
//   if(xml_output){
//     // create and open a character archive for output
//     std::string extension=".xml";
//     std::ofstream ofs((if_name0+if_name1+typestr+extension).c_str());
//     boost::archive::xml_oarchive xml(ofs);
//     xml << boost::serialization::make_nvp("TREE",t);
//   }
// 
//   if(vmd_output&&(pc.get_dim()==3)){
//     std::string extension=".vmd";
//     VMD_engine<TreeTraits, Representative> vmd(if_name0+if_name1+typestr+extension);
//     vmd.generate_VMD_file(t);
//   }  
//   
// }

// //returns the p-value given by the permutation test
// template <class SplitType>
// FT Application_manager_blind::perm_test_pvalue(T_RPTree<RPTree_traits_level0<SplitType, T_Pruning_seqcodelength_functor<Point_cloud_slice> > >  & t, FT true_pruned_cost,int nperm){

//   typedef Point_cloud::size_type size_type;


//   size_type extreme_count=0;

//   for(int i=0;i<nperm;i++){
//     //reset the tree
//     //    t.reset_pruning();
//     // shuffle ids
//     t.get_whole_pc().shuffle_population_ids();
//     FT perm_pruned_cost=t.prune();
//     if(perm_pruned_cost<=true_pruned_cost)
//       extreme_count++;
//   }

//   return (FT)extreme_count/(FT)nperm;

// }

unsigned Application_manager_blind::RP_KS_iter(double alpha, unsigned iter_max,vector<double> & pvalues, double & combined_pvalue){
  typedef T_RP_splitter_functor<Point_cloud_slice> SplitType;
  typedef T_Pruning_seqcodelength_functor<Point_cloud_slice,SplitType> Pruning_criterion;

  typedef RPTree_traits_level0<SplitType, Pruning_criterion > TreeTraits;
  typedef T_RPTree<TreeTraits> RPTree;


  
  pvalues.clear();
  pvalues.reserve(iter_max);
  
  for(unsigned j=0;j<iter_max;j++){
    
    RPTree t;
    //****************SIMPLE DASGUPTA's VERSION
    //t.bsize=split_size_threshold;
    //t.recursive_split(pc);

    //****************KPOTUFE VERSION
    double delta=0.95;
    //cout<<"KPOTUFE'S RPTREE, delta: "<< delta <<endl;
    t.adaptiveRPtree(pc,delta);
  
    pvalues.push_back(t.RP_KS());
    
  }

  sort(pvalues.begin(),pvalues.end());

  cout<<"p-values"<<endl;
  for(unsigned j=0;j<iter_max;j++)
    cout<<pvalues[j]<<" ";
  cout<<endl;

  vector<double>::size_type k = pvalues.size();

  double H_k=0;
  //sum backwards to avoid catastrophic cancellation
  for(vector<double>::size_type j=k;j>=1;j--)
    H_k+=1.0/(double)j;
    
  unsigned hypothesis=0;

  for(vector<double>::size_type i=1;i<=k;i++){
    if(pvalues[i-1]<=((double)i*alpha)/((double)k*H_k)){
      hypothesis=1;
      break; //one is enough
    }
  }

  //LOU JOST'S METHOD
  //compute product
  double prod=1.0;
  for(vector<double>::size_type i=0;i<k;i++)
    prod*=pvalues[i];

  combined_pvalue=0;
  double ifact=1;
  double minus_ln_of_prod_to_the_i=1;
  double minus_ln_of_prod = -log(prod);
  for(vector<double>::size_type i=0;i<k;){
    combined_pvalue+=  minus_ln_of_prod_to_the_i / ifact ;
    i++;
    ifact*=i;
    minus_ln_of_prod_to_the_i *= minus_ln_of_prod;
  }
  combined_pvalue*=prod;

  return hypothesis;
}



void Application_manager_blind::RP_KS_application(string typestr){
  typedef T_RP_splitter_functor<Point_cloud_slice> SplitType;
  typedef T_Pruning_seqcodelength_functor<Point_cloud_slice,SplitType> Pruning_criterion;

  typedef RPTree_traits_level0<SplitType, Pruning_criterion > TreeTraits;
  typedef T_RPTree<TreeTraits> RPTree;
  typedef typename Pruning_criterion::Representative Representative;
  typedef Point_cloud::size_type size_type;
  typedef vector<size_type> CountVec; 
  typedef Point_cloud::FT FT;
  typedef Point_cloud::Point_d Point_d;

  //****************simple VERSION
  SplitType::init_random_vec_gen(pc.get_dim(),CGAL::Random(rand_seed));
  SplitType::set_constant_c(constant_c);
  SplitType::set_proj_dir(proj_dir);

  //****************KPOTUFE VERSION
  RPTree::init_random_and_dim(pc.get_dim(), rand_seed);


  double alpha=0.05;

  vector<double> pvalues;

  double combined_pvalue;//using LOU JOST's method
  unsigned accepted_hypothesis=RP_KS_iter(alpha,iter_max,pvalues,combined_pvalue);

  cout<<"RP_KS iter "<<iter_max<<" alpha "<<alpha<<" Hypothesis: "<<accepted_hypothesis<<endl;
  
  RP_KS_result res_KS;
  std::string fname0 = boost::filesystem::path(if_name0).filename().string();
  std::string fname1 = boost::filesystem::path(if_name1).filename().string();
  std::string extension=".xml";

  res_KS.file0 = fname0;
  res_KS.file1 = fname1;
  res_KS.size_0 =  pc.getCounts()[0];
  res_KS.size_1 =  pc.getCounts()[1];
  res_KS.constant_c = constant_c;
  res_KS.proj_dir = proj_dir;
  res_KS.proportional_weights = proportional_weights;
  res_KS.iterations = iter_max;

  res_KS.rand_seed = rand_seed;

  res_KS.split_size_threshold = split_size_threshold;

  res_KS.p_value = combined_pvalue ;
  res_KS.pvalues_list = pvalues  ;
  res_KS.accepted_hypothesis = accepted_hypothesis; 
  //res_KS.cpu_time=timerKS.format(2, "%t");

  
  std::ofstream ofs2((boost::filesystem::path(xml_path) /  boost::filesystem::path( "res_RP_KS_"+fname0+"_"+fname1+typestr+extension)).string().c_str());
  boost::archive::xml_oarchive xml2(ofs2);
  xml2 << boost::serialization::make_nvp("RP_KS_RESULT",res_KS);
  

  for(unsigned p=0;p<pc.get_number_of_pops();p++){
    Data_summary ds;
    Point_cloud::pop_filtered_point_d_iterator beg=pc.get_begin_pop_filtered_point_d(p);
    Point_cloud::pop_filtered_point_d_iterator end=pc.get_end_pop_filtered_point_d(p);
    
    //this doesn't make any sense here since population are sorted according to RP tree //ds.first_point=*beg;
    ds.dim=pc.get_dim();
    ds.n=pc.getCounts()[p];
    ds.spec=pc.getSpec(p);
    //dummy
    //covariance;
    T_barycenter_d<Kernel_d, Point_cloud::pop_filtered_point_d_iterator> barycentr;
    ds.mean=barycentr(beg,end);
    
    stringstream ss;//create a stringstream
    ss << "data"<<p;

    //xml << boost::serialization::make_nvp(ss.str().c_str(),ds);

    xml2 << boost::serialization::make_nvp(ss.str().c_str(),ds);
    
  }


}

void Application_manager_blind::switching_application2(string typestr){

  //This is needed just to define Cut_geometry
  typedef T_RP_splitter_functor<Point_cloud_slice> SplitType;
  typedef T_Pruning_seqcodelength_functor<Point_cloud_slice,SplitType> Pruning_criterion;

  typedef RPTree_traits_level0<SplitType, Pruning_criterion > TreeTraits;
  typedef T_RPTree<TreeTraits> RPTree;
  typedef typename Pruning_criterion::Representative Representative;
  typedef Point_cloud::size_type size_type;
  typedef vector<size_type> CountVec; 
  typedef Point_cloud::FT FT;
  typedef Point_cloud::Point_d Point_d;


  RPTree t;
  //****************PREVIOUS VERSION
  //SplitType::init_random_vec_gen(pc.get_dim(),CGAL::Random(rand_seed));
  //SplitType::set_constant_c(constant_c);
  //SplitType::set_proj_dir(proj_dir);
  //t.bsize=split_size_threshold;
  //t.recursive_split(pc);
  //cout<<"COVAR RPTREE"<<endl;
  //****************KPOTUFE VERSION
  RPTree::init_random_and_dim(pc.get_dim(), rand_seed);
  FT delta=0.95;
  cout<<"KPOTUFE'S RPTREE, delta: "<< delta <<endl;
  t.adaptiveRPtree(pc,delta);

  //let's make a copy of the population
  Point_cloud pc2(pc);
  if(shuffle){
    cout<<"Shuffling point cloud pc2..." <<endl;
    pc2.full_shuffle(RPTree::getRNG());
  }
  
  //double CTS_codelength=minuslog2(t.CTS_prob(pc2));
  //cout<<"CTS_codelength_known_root: "<< CTS_codelength<<endl;

  //double CTS_codelength_noroot=RPfilter.t.CTS_codelength(pc2,false,1);
  //cout<<"CTS_codelength_noroot: "<< CTS_codelength_noroot<<endl;
  cout<<"root KT: "<<-log2(t.get_root()->KTProb())<<endl;
  //double CTS_codelength_kpo_noroot=RPfilter.t.CTS_codelength(pc2,true,1);
  //cout<<"CTS_codelength_kpo_noroot: "<< CTS_codelength_kpo_noroot<<endl;
  cout<<"CTW     : "<<-log2(t.CTW_prob())<<endl;
  //cout<<"CTW_known_root: "<<-log2(t.CTW_prob_mpfr_known_root())<<endl;
  //cout<<"CTW_known_root_unif: "<<-log2(t.CTW_prob_mpfr_known_root_unif())<<endl;




  

}


void Application_manager_blind::switching_application(string typestr){

  //This is needed just to define Cut_geometry
  typedef T_RP_splitter_functor<Point_cloud_slice> SplitType;
  typedef T_Pruning_seqcodelength_functor<Point_cloud_slice,SplitType> Pruning_criterion;

  typedef RPTree_traits_level0<SplitType, Pruning_criterion > TreeTraits;
  typedef T_RPTree<TreeTraits> RPTree;
  typedef typename Pruning_criterion::Representative Representative;
  typedef Point_cloud::size_type size_type;
  typedef vector<size_type> CountVec; 
  typedef Point_cloud::FT FT;
  typedef Point_cloud::Point_d Point_d;

  //****************simple VERSION
  SplitType::init_random_vec_gen(pc.get_dim(),CGAL::Random(rand_seed));
  SplitType::set_constant_c(constant_c);
  SplitType::set_proj_dir(proj_dir);

  //****************KPOTUFE VERSION
  RPTree::init_random_and_dim(pc.get_dim(), rand_seed);
  FT delta=0.95;
  
  //population id {0,1}
  typedef unsigned Sym_type;
#define ALPHABET_CARD 2
  typedef Point_d Ctxt;

  typedef RPTreeContextFilter<Ctxt,RPTree> RPCtxtFltr;

  typedef Ctxt_KT< ALPHABET_CARD , Sym_type, Ctxt, UnsignedAlphabetValidity<Sym_type> , RPCtxtFltr,   std::less<RPCtxtFltr::FilteredCtxt> > Partition;

  vector<PFS<Sym_type, Ctxt>*> all_experts;
  vector<PFS<Sym_type, Ctxt>*> experts_for_mixture;

  //Be careful: this must be done before building the RPTree if we want to call CTW on the tree
  //otherwise it is not important since we only use the geometry 
  if(shuffle){
    cout<<"Shuffling point cloud..." <<endl;
    pc.full_shuffle(RPTree::getRNG());
  }

  
  RPCtxtFltr RPfilter(pc,delta);

  //let's make a copy of the population
  Point_cloud pc2(pc);
  if(shuffle){
    cout<<"Shuffling point cloud pc2..." <<endl;
    pc2.full_shuffle(RPTree::getRNG());
  }
  
  //double CTS_codelength=RPfilter.t.CTS_codelength(pc2);
  //cout<<"CTS_codelength_known_root: "<< CTS_codelength<<endl;
  //double CTS_codelength_noroot=RPfilter.t.CTS_codelength(pc2,false,1);
  //cout<<"CTS_codelength_noroot: "<< CTS_codelength_noroot<<endl;
  cout<<"root KT: "<<-log2(RPfilter.t.get_root()->prob_KT)<<endl;
  //double CTS_codelength_kpo_noroot=RPfilter.t.CTS_codelength(pc2,true,1);
  //cout<<"CTS_codelength_kpo_noroot: "<< CTS_codelength_kpo_noroot<<endl;
  cout<<"CTW     : "<<-log2(RPfilter.t.CTW_prob())<<endl;
  //cout<<"CTW_known_root_unif: "<<-log2(RPfilter.t.CTW_prob_mpfr_known_root_unif())<<endl;
  exit(0);
  
  
  for(unsigned i=0;i<RPfilter.getNumberOfPartitions();i++){
    Partition * A = new Partition(i,RPfilter);
    all_experts.push_back(A);
    experts_for_mixture.push_back(A);
  }


  BMA < Sym_type, Ctxt > bma(experts_for_mixture.begin(),experts_for_mixture.end());
  SwitchDefault < Sym_type, Ctxt > sws(experts_for_mixture.begin(),experts_for_mixture.end());

  all_experts.push_back(&bma);
  all_experts.push_back(&sws);

  BMA < Sym_type, Ctxt > bma_withoutA0(experts_for_mixture.begin()+1,experts_for_mixture.end());
  SwitchDefault < Sym_type, Ctxt > sws_withoutA0(experts_for_mixture.begin()+1,experts_for_mixture.end());

  all_experts.push_back(&bma_withoutA0);
  all_experts.push_back(&sws_withoutA0);


  BMA < Sym_type, Ctxt > bma_withoutA0A1(experts_for_mixture.begin()+2,experts_for_mixture.end());
  SwitchDefault < Sym_type, Ctxt > sws_withoutA0A1(experts_for_mixture.begin()+2,experts_for_mixture.end());

  all_experts.push_back(&bma_withoutA0A1);
  all_experts.push_back(&sws_withoutA0A1);


  //should be initialized to 0
  vector<double>  cum_losses(all_experts.size(),0.0);

  for(Point_cloud::iterator it=pc.get_begin();it!=pc.get_end();it++){
    Ctxt c=it->get<0>();
    Sym_type current=it->get<3>();

    //cout<<it->get<0>()<<" "<<it->get<1>()<<" "<<it->get<2>()<<" "<<it->get<3>()<<endl;

    for(vector<PFS<Sym_type, Ctxt>*>::size_type i=0;i<all_experts.size();i++){
      WP prob = all_experts[i]->predict_and_process(current,c);
      //cout<<" prob"<<i<<": "<<prob<<flush;
      WP loss=log2(prob);
      cum_losses[i]+=loss;
      cout<<" closs "<< -cum_losses[i]<<" ";
      //cout<<cum_logprob_expert0-cum_losses[i] <<'\t';
    }
    cout<<endl;


  }

  cout<<"BMA     : "<<-cum_losses[all_experts.size()-6]<<endl;
  cout<<"SWD     : "<<-cum_losses[all_experts.size()-5]<<endl;
  cout<<"CTW     : "<<-log2(RPfilter.t.CTW_prob())<<endl;
  cout<<"BMA-A0  : "<<-cum_losses[all_experts.size()-4]<<endl;
  cout<<"SWD-A0  : "<<-cum_losses[all_experts.size()-3]<<endl;
  cout<<"BMA-A01 : "<<-cum_losses[all_experts.size()-2]<<endl;
  cout<<"SWD-A01 : "<<-cum_losses[all_experts.size()-1]<<endl;
  //cout<<"CTW-A0  : "<<-log2(RPfilter.t.CTW_prob_mpfr_no_root())<<endl;
  //cout<<"CTWKPO  : "<<-log2(RPfilter.t.CTW_prob_mpfr_only_kpo())<<endl;
  //cout<<"CTWKPO-A0: "<<-log2(RPfilter.t.CTW_prob_mpfr_no_root_only_kpo())<<endl;
  //cout<<"CTW>=1  : "<<-log2(RPfilter.t.CTW_prob_mpfr_deeper_levels(1))<<endl;
  //cout<<"CTW>=2  : "<<-log2(RPfilter.t.CTW_prob_mpfr_deeper_levels(2))<<endl;
  //cout<<"CTW>=3  : "<<-log2(RPfilter.t.CTW_prob_mpfr_deeper_levels(3))<<endl;
  //cout<<"CTW>=4  : "<<-log2(RPfilter.t.CTW_prob_mpfr_deeper_levels(4))<<endl;
  //cout<<"CTW>=5  : "<<-log2(RPfilter.t.CTW_prob_mpfr_deeper_levels(5))<<endl;
  //cout<<"CTW>=6  : "<<-log2(RPfilter.t.CTW_prob_mpfr_deeper_levels(6))<<endl;
  cout<<"RP_KS pval: "<<RPfilter.t.RP_KS()<<endl;

  std::vector<WP> bmaw, swsw;

  bma.model_weights(bmaw);
  sws.model_weights(swsw);


  std::cout<<endl<<"BMA:"<<endl;
  std::copy(bmaw.begin(), bmaw.end(), std::ostream_iterator<WP>(std::cout, "\t"));
  std::cout<<endl<<"SWS:"<<endl;
  std::copy(swsw.begin(), swsw.end(), std::ostream_iterator<WP>(std::cout, "\t"));
  cout<<endl;


  


  //delete experts
  for( vector<PFS<Sym_type, Ctxt>*>::iterator it= experts_for_mixture.begin();it!=experts_for_mixture.end();it++)
    delete (*it);



}

template <class SplitType,class Pruning_criterion>
void Application_manager_blind::mutinfo_application(string typestr){
  //  typedef T_Pruning_seqcodelength_functor<Point_cloud_slice> Pruning_criterion;
  typedef RPTree_traits_level0<SplitType, Pruning_criterion > TreeTraits;
  typedef T_RPTree<TreeTraits> RPTree;
  typedef typename Pruning_criterion::Representative Representative;
  typedef Point_cloud::size_type size_type;
  typedef vector<size_type> CountVec; 
  typedef Point_cloud::FT FT;
  typedef typename RPTree::WP WP;

  //DEBUG
  //for(Point_cloud::iterator it=pc.get_begin();it!=pc.get_end();it++)
  //  cout<<it->get<0>()<<" "<<it->get<1>()<<" "<<it->get<2>()<<" "<<it->get<3>()<<" ***** "<<it->get<4>()<<" "<<it->get<5>()<<endl;

  RPTree::set_allowed_error_diam(allowed_error_diam);

   
  // build the tree, this tree is just used for KS test and for two-pass if performed
  RPTree t;
  //****************PREVIOUS VERSION
  t.bsize=split_size_threshold;
  t.recursive_split(pc);
  //****************KPOTUFE VERSION
  //RPTree::init_random_and_dim(pc.get_dim(), rand_seed);
  //FT delta=0.95;
  //cout<<"KPOTUFE'S RPTREE, delta: "<< delta <<endl;
  //t.adaptiveRPtree(pc,delta);
  //t.summary(delta);
  //std::string fname00="VMD_REPR.vmd";
  //VMD_engine<TreeTraits, Representative> vmd(fname00);
  //vmd.generate_VMD_file(t);
  //exit(0);

/////////////////////////////////////////////
//    cerr<<"Generating files with indexes for each populations according to RPtree sorting"<<endl;
//    std::string extension2=".indx0";
//    std::ofstream indx0((if_name0+if_name1+typestr+extension2).c_str());
//    extension2=".indx1";
//    std::ofstream indx1((if_name0+if_name1+typestr+extension2).c_str());

  //we don't count the KS part
  timerMDL.stop();
  RP_MDL_result res;
  RP_KS_result res_KS;
  res.rpt_cpu_time=timerMDL.format(2, "%t");
  res_KS.rpt_cpu_time=timerMDL.format(2, "%t");
  
  
  cout<<endl<<"KS test (two-sided) based on RP tree order"<<endl;
  
  double pvalue=t.RP_KS();

  
  timerKS.stop();
  cout<<"p-value with KS test is : "<<pvalue<<endl;
  
  //cerr<<endl<<"Let's prune the tree..."<<endl;

//  TreeTraits::Codelength_functor_type::set_dim(pc.get_dim());

  timerMDL.resume();
  
  FT conditional_cost;

  FT perm_pvalue=-1;

  if(do_prune){
    conditional_cost=t.prune();
    cout<<"pruned_cost: "<<conditional_cost<<endl;
    cout<<"Root as a leaf cost: "<<CGAL::to_double(t.get_root()->leaf_cost)<<endl;

    
    // //permutation test
    // if(nperm>0){
    //   size_type extreme_count=0;
      
    //   for(int i=0;i<nperm;i++){
    // 	//reset the tree
    // 	t.reset_pruning();
    // 	// shuffle ids
    // 	t.shuffle_population_ids();
    // 	FT perm_pruned_cost=t.prune();
    // 	if(perm_pruned_cost<=conditional_cost)
    // 	  extreme_count++;
    //   }
      
    //   //+1 suggested here: http://www.ncbi.nlm.nih.gov/pmc/articles/PMC379178/
    //   //www.stat.cmu.edu/~cshalizi/402/lectures/08-bootstrap/lecture-08.pdf
    //   //www.ncbi.nlm.nih.gov/pubmed/21044043
    //   //The valid but conservative p-value pu has been recommended by a number of authors
    //   //including Davison and Hinkley (1997), Manly (1997) and Ernst (2004).
    //   perm_pvalue= ((FT)extreme_count+1)/((FT)nperm+1);
    //   cout<<"extreme_count:"<<extreme_count<<endl;
    //   cout<<"nperm:"<<nperm<<endl;
    //   cout<<"Permutation test p-value: "<<perm_pvalue<<endl;
      
    // }



  }

  //  cout<<"DEBUG: prune, reset and prune to see if logical pruning works"<<endl;
  //t.reset_pruning();
  //FT pruned_cost2=t.prune();
  //cout<<"DEBUG:cost1: "<<pruned_cost<<" cost2: "<<pruned_cost2<<endl;
  

  else{
    
    T_CTW2_functor<RPTree> ctw2;
    //vector<WP> shufflesProbs;



  double perm_pvalue=-1;
  double ctw2_pvalue=-1;
  double cts2_pvalue=-1;
  double ctw2_cost=-1;
  double cts2_cost=-1;
  double uncond_cost=-1;

  bool do_projections_test=true;
  double projections_alpha=0.05;

  unsigned rp_ks_accepted_hypothesis=-1;
  multiset<double> rp_ks_pvalues_list;
  typename T_CTW2_functor<RPTree>::PosteriorType posterior_model;


  WP ctw2_prob = ctw2(pc,split_size_threshold,  iter_max,nperm, rand_seed2,perm_pvalue, ctw2_pvalue ,cts2_pvalue,uncond_cost,ctw2_cost,cts2_cost,0.0, false,do_projections_test,projections_alpha,rp_ks_accepted_hypothesis, rp_ks_pvalues_list, posterior_model);


    conditional_cost=-log2(ctw2_prob);
    cout<<endl<<"CTW^2 codelength mpfr: "<<conditional_cost<<endl;


    /*    //permutation test
    if(nperm>0){
      size_type extreme_count=0;
      
      for(int i=0;i<nperm;i++){

	cout<<"perm CTW^2 codelength: "<<-log2(shufflesCodelengths[i]).toDouble()<<endl;
	if(shufflesCodelengths[i]>=ctw2_prob)
	  extreme_count++;
      }
      
      //+1 suggested here: http://www.ncbi.nlm.nih.gov/pmc/articles/PMC379178/
      //www.stat.cmu.edu/~cshalizi/402/lectures/08-bootstrap/lecture-08.pdf
      //www.ncbi.nlm.nih.gov/pubmed/21044043
      //The valid but conservative p-value pu has been recommended by a number of authors
      //including Davison and Hinkley (1997), Manly (1997) and Ernst (2004).
      perm_pvalue= ((FT)extreme_count+1)/((FT)nperm+1);
      cout<<"extreme_count:"<<extreme_count<<endl;
      cout<<"nperm:"<<nperm<<endl;
      cout<<"Permutation test p-value: "<<perm_pvalue<<endl;
      
      }*/
  }
  



  //cout<<"Normalized cost after pruning "<<CGAL::to_double(pruned_cost)/pc.get_size()<<endl;

  CountVec counts=  pc.getCounts();
  size_type acc=0;
  FT uncond_cost =0.0;
  for(CountVec::iterator it=counts.begin();it!=counts.end();it++){
    FT c=(FT)(*it);
    uncond_cost+=-c*log2(c);
    acc+=*it;
  }
  FT c=(FT)acc;
  uncond_cost+=(c)*log2(c);
   
  FT pvalueBound=1.0;
  if(conditional_cost<uncond_cost)
    pvalueBound=exp2(conditional_cost-uncond_cost);

  timerMDL.stop();
  
  cout<<"Adversary: "<<uncond_cost<<endl;
  //cout<<"Adversary, normalized: "<<uncond_cost/pc.get_size()<<endl;

  cout<<"p-value bound: 2^(-"<<uncond_cost-conditional_cost<<")"<<endl;
  cout<<"p-value bound: "<<pvalueBound<<endl;

  cout<<"Conditional cost "<<CGAL::to_double(conditional_cost)<<endl;

  std::string fname0 = boost::filesystem::path(if_name0).filename().string();
  std::string fname1 = boost::filesystem::path(if_name1).filename().string();
  
  if(do_prune)
    res.ctw=false;
  else{
    res.ctw=true;
    res.max_iter=iter_max;
  }
  res.file0 = fname0;
  res.file1 = fname1;
  res.size_0 =  pc.getCounts()[0];
  res.size_1 =  pc.getCounts()[1];
  res.constant_c = constant_c;
  res.proj_dir = proj_dir;
  res.proportional_weights = proportional_weights;
  res.rand_seed = rand_seed;
  res.rand_seed2 = rand_seed2;
  res.split_size_threshold = split_size_threshold;

  res.best_conditional_cost = conditional_cost;
  res.p_value_bound = pvalueBound ;
  res.unconditional_cost = uncond_cost;

  //resolution in linux for user/system times is 10000000ns=0.01s
  res.cpu_time=timerMDL.format(2, "%t");
  
  res.perm_pvalue=perm_pvalue;
  res.nperm=nperm;
  res.precision=precision_bits;

  std::string extension=".xml";

  std::ofstream ofs((boost::filesystem::path(xml_path) /  boost::filesystem::path( "res_MDL_"+fname0+"_"+fname1+typestr+extension)).string().c_str());
  boost::archive::xml_oarchive xml(ofs);
  xml << boost::serialization::make_nvp("MDL_RESULT",res);
  
  //RP_KS_result res_KS;
  res_KS.file0 = fname0;
  res_KS.file1 = fname1;
  res_KS.size_0 =  pc.getCounts()[0];
  res_KS.size_1 =  pc.getCounts()[1];
  res_KS.constant_c = constant_c;
  res_KS.proj_dir = proj_dir;
  res_KS.proportional_weights = proportional_weights;
  res_KS.rand_seed = rand_seed;

  res_KS.split_size_threshold = split_size_threshold;

  res_KS.p_value = pvalue ;
  res_KS.cpu_time=timerKS.format(2, "%t");

  
  std::ofstream ofs2((boost::filesystem::path(xml_path) /  boost::filesystem::path( "res_RP_KS_"+fname0+"_"+fname1+typestr+extension)).string().c_str());
  boost::archive::xml_oarchive xml2(ofs2);
  xml2 << boost::serialization::make_nvp("RP_KS_RESULT",res_KS);
  
  for(unsigned p=0;p<pc.get_number_of_pops();p++){
    Data_summary ds;
    Point_cloud::pop_filtered_point_d_iterator beg=pc.get_begin_pop_filtered_point_d(p);
    Point_cloud::pop_filtered_point_d_iterator end=pc.get_end_pop_filtered_point_d(p);
    
    //this doesn't make any sense here since population are sorted according to RP tree //ds.first_point=*beg;
    ds.dim=pc.get_dim();
    ds.n=pc.getCounts()[p];
    ds.spec=pc.getSpec(p);
    //dummy
    //covariance;
    T_barycenter_d<Kernel_d, Point_cloud::pop_filtered_point_d_iterator> barycentr;
    ds.mean=barycentr(beg,end);
    
    stringstream ss;//create a stringstream
    ss << "data"<<p;

    xml << boost::serialization::make_nvp(ss.str().c_str(),ds);

    xml2 << boost::serialization::make_nvp(ss.str().c_str(),ds);
    
  }
  
  /*
  cout<<"Setting monte carlo seed to "<<rand_seed2<<endl;
  pc.setRandomSeed(rand_seed2);
  pc.shuffle_population_ids();
  cout<<"Shuffling..."<<endl;
  
  
  for(Point_cloud::iterator it=pc.get_begin();it!=pc.get_end();it++)
    cout<<it->get<0>()<<" "<<it->get<1>()<<" "<<it->get<2>()<<" "<<it->get<3>()<<endl;
  
  Point_cloud_slice sl(pc);
  vector<Point_cloud_slice::size_type> v; 
  sl.set_bounds_of_slice (2,5);

  sl.getPopIdCounts(v);

  for(vector<Point_cloud_slice::size_type>::iterator it=v.begin();it!=v.end();it++)
    cout<<*it<<" ";
  cout<<endl;*/

  
  if(xml_output){
    // create and open a character archive for output
    std::string extension=".xml";
    
    stringstream amb_dim;//create a stringstream
    amb_dim << pc.get_dim() ;//add number to the stream
   
    std::ofstream ofs((boost::filesystem::path(xml_path) /  boost::filesystem::path( "RPTREE_"+fname0+"_"+fname1+typestr+"_D"+amb_dim.str() +"_"+extension)).string().c_str());
  
    //std::ofstream ofs((fname0+fname1+typestr+extension).c_str());
    boost::archive::xml_oarchive xml(ofs);
    xml << boost::serialization::make_nvp("TREE",t);
  }

  if(vmd_output&&(pc.get_dim()==3)){
    std::string extension=".vmd";
    VMD_engine<TreeTraits, Representative> vmd(fname0+fname1+typestr+extension);
    vmd.generate_VMD_file(t);
  }  
  
}


// template <class TreeTraits>
// void Application_manager_blind::mutinfo_application2(string typestr){
//   typedef Pruning_criterion::Representative Representative;
//   typedef Point_cloud::size_type size_type;
//   typedef vector<size_type> CountVec; 
//   //DEBUG
//   //for(Point_cloud::iterator it=pc.get_begin();it!=pc.get_end();it++)
//   //  cout<<it->get<0>()<<" "<<it->get<1>()<<" "<<it->get<2>()<<" "<<it->get<3>()<<endl;
// 
//   cout<<"shuffling point cloud..." <<endl;
//   pc.full_shuffle();
// 
//   // sequentially build the tree 
//   Point_cloud pc2(pc.get_number_of_pops());
// 
//   
//   T_RPTree<TreeTraits>* t=new T_RPTree<TreeTraits>;
//   t->bsize=split_size_threshold; 
//   t->recursive_split(pc2);
//   t->prune(); //this is necessary to build the representative
// 
//   FT strategy_cost=0.0;
//   size_type i=1;
//   for(Point_cloud::iterator it=pc.get_begin();it!=pc.get_end();it++){
//     //representative should be the probability vector, classify should return this
//     list<Representative*> rep_list;
//     t->classify(it->template get<0>(),rep_list);//classify according to side information and get representative= learned distribution
//     FT prob=(rep_list.back()->get_rep())[it->template get<3>()]; //get prob given side info
//     strategy_cost+=-log2(prob); 
//     delete t;
//     t=new T_RPTree<TreeTraits>;
//     pc2.add_tuple(*it);
//     t->bsize=split_size_threshold; 
//     t->recursive_split(pc2);
//     FT pruned_cost=t->prune();//prune according to kt codelength
//     if(!(i%100))
//       cerr<<".";
//     i++;
//     //cout<<"Cost after pruning "<<CGAL::to_double(pruned_cost)<<endl;
//   }  
//   cerr<<endl;
//  
//     FT globalProbLength=0.0;
// 
//     const CountVec & globalCounts=pc.getCounts();
//     
//     size_type totalGlobalCounts=0;
// 
//     for(CountVec::const_iterator it=globalCounts.begin();it!=globalCounts.end();it++) 
//       totalGlobalCounts+=*it;
//     
//     
//     for(int i=0; i<globalCounts.size();i++) {
//       FT p_i=(FT)globalCounts[i]/(FT)totalGlobalCounts;
//       FT log2_p_i = log2(p_i);
//       FT g_i=globalCounts[i];
//       globalProbLength+=-g_i*log2_p_i;
//     }
// 
//   cout<<"strategy_cost "<<strategy_cost<<endl;
//   cout<<"globalProb Length "<<globalProbLength<<endl;
//   //GAIN wrt to ODDS: total_cost  - odd_cost 
//   cout<<"GAIN: "<<globalProbLength - strategy_cost<<endl;
// /////////////////////////////////////////////
//   
// 
// 
// 
// 
//   //cout<<"Root cost"<<CGAL::to_double(t.get_root()->leaf_cost)<<endl;
// 
//   
//   /*
//   cout<<"Setting monte carlo seed to "<<rand_seed2<<endl;
//   pc.setRandomSeed(rand_seed2);
//   pc.shuffle_population_ids();
//   cout<<"Shuffling..."<<endl;
//   
//   
//   for(Point_cloud::iterator it=pc.get_begin();it!=pc.get_end();it++)
//     cout<<it->get<0>()<<" "<<it->get<1>()<<" "<<it->get<2>()<<" "<<it->get<3>()<<endl;
//   
//   Point_cloud_slice sl(pc);
//   vector<Point_cloud_slice::size_type> v; 
//   sl.set_bounds_of_slice (2,5);
// 
//   sl.getPopIdCounts(v);
// 
//   for(vector<Point_cloud_slice::size_type>::iterator it=v.begin();it!=v.end();it++)
//     cout<<*it<<" ";
//   cout<<endl;*/
// 
//   
//   if(xml_output){
//     // create and open a character archive for output
//     std::string extension=".xml";
//     std::ofstream ofs((if_name0+if_name1+typestr+extension).c_str());
//     boost::archive::xml_oarchive xml(ofs);
//     xml << boost::serialization::make_nvp("TREE",*t);
//   }
// 
//   if(vmd_output&&(pc.get_dim()==3)){
//     std::string extension=".vmd";
//     VMD_engine<TreeTraits, Representative> vmd(if_name0+if_name1+typestr+extension);
//     vmd.generate_VMD_file(*t);
//   }  
//  
//  
//    delete t;
// 
// }


template <class SplitType>
void Application_manager_blind::mutinfo_applicationNN(string typestr){
  typedef T_NOPruning_functor<Point_cloud_slice> Pruning_criterion;
  typedef RPTree_traits_level0<SplitType, Pruning_criterion > TreeTraits;
  typedef T_RPTree<TreeTraits> RPTree;
  typedef Pruning_criterion::Representative Representative;
  typedef Point_cloud::size_type size_type;
  typedef vector<size_type> CountVec; 
  typedef Point_cloud::FT FT;
  
  cout<<"max_k "<<maxK<<endl;

  RPTree t;
  
  t.bsize=split_size_threshold;
  // build the tree
   t.recursive_split(pc);
 
  FT strategy_cost=0.0;
  size_type dispCounter=1;
  for(Point_cloud::iterator it=pc.get_begin();it!=pc.get_end();it++){
    
    list<Representative*> rep_list;
    t.classify(it->template get<0>(),rep_list);//classify according to tree
    
    list<Representative*>::reverse_iterator rit=rep_list.rbegin();
    //climb the tree if there are not enough seen points at a level
    size_type siz=(**rit).get_rep()->get_size();
    while((rit!= rep_list.rend())&&(siz<maxK)){
      rit++; 
      if(rit!=rep_list.rend())
	siz=((**rit).get_rep())->get_size();
    }
    Point_cloud* seenPointsPtr;
    if(rit==rep_list.rend()) //there are not enough samples i.e. #samples<maxK
      seenPointsPtr=rep_list.front()->get_rep();
    else
      seenPointsPtr=(**rit).get_rep();
    
    //distance to new point
    for(Point_cloud::iterator i=seenPointsPtr->get_begin();i!=seenPointsPtr->get_end();i++)
	(*i).template get<1>() = CGAL::squared_distance((*i).template get<0>() , (*it).template get<0>());

    std::sort(seenPointsPtr->get_begin(), seenPointsPtr->get_end(), lessTuple<Point_cloud::tuple,1> );

    int Kbound=std::min((size_type)maxK,seenPointsPtr->get_size());
    //cerr<<"Kbound: "<<Kbound<<endl; 

    //look for the k giving the best normalized codelength
    FT bestNormalizedKT=1;
    CountVec bestNeighbCounts(pc.get_number_of_pops());
    std::fill(bestNeighbCounts.begin(),bestNeighbCounts.end(),0);

    CountVec neighbCounts(pc.get_number_of_pops());
    std::fill(neighbCounts.begin(),neighbCounts.end(),0);

    int bestk=-1;
    //Point_cloud_slice ps(*seenPointsPtr);
    for(int k=0;k<Kbound;k++){
//      ps.set_bounds_of_slice(0,k);
//      CountVec neighbCounts;
      neighbCounts[seenPointsPtr->at(k).template get<3>()]++;
      //ps.getPopIdCounts(neighbCounts);
      FT normKT=KTEstimator<CountVec,FT>(neighbCounts, neighbCounts.size())/(k+1);
      if(normKT<bestNormalizedKT){
	bestNormalizedKT=normKT;
	bestNeighbCounts=neighbCounts;
	bestk=k+1;
      }
    }

    //cout<<"best k: "<<bestk<<endl;

    size_type totalbestNeighbCounts=0;
    for(CountVec::const_iterator i=bestNeighbCounts.begin();i!=bestNeighbCounts.end();i++) 
      totalbestNeighbCounts+=*i;

    //calculate KT prob assigment for the best k found
    FT KTprob = ((FT)bestNeighbCounts[it->template get<3>()]+0.5)/((FT)totalbestNeighbCounts + pc.get_number_of_pops()/2.0);
    //code
    strategy_cost+=-log2(KTprob); 
    
    //finally, add the new point to each seen-list
    for(list<Representative*>::iterator lit=rep_list.begin();lit!=rep_list.end();lit++){
      (**lit).get_rep()->add_tuple(*it);
    //  assert((**lit).get_slice_ptr()->isPoint_dPresent(it->template get<0>()));
    }
    
    if(!(dispCounter%100))
      cerr<<".";
    dispCounter++;
    //cout<<"Cost after pruning "<<CGAL::to_double(pruned_cost)<<endl;
  }  
  cerr<<endl;
 
  FT globalProbLength=0.0;

  const CountVec & globalCounts=pc.getCounts();
  
  size_type totalGlobalCounts=0;

  for(CountVec::const_iterator it=globalCounts.begin();it!=globalCounts.end();it++) 
    totalGlobalCounts+=*it;
  
  
  for(int i=0; i<globalCounts.size();i++) {
    FT p_i=(FT)globalCounts[i]/(FT)totalGlobalCounts;
    FT log2_p_i = log2(p_i);
    FT g_i=globalCounts[i];
    globalProbLength+=-g_i*log2_p_i;
  }

  cout<<"NN strategy length "<<strategy_cost<<endl;
  cout<<"globalProb length "<<globalProbLength<<endl;
  //GAIN wrt to ODDS: total_cost  - odd_cost 
  cout<<"GAIN: "<<globalProbLength - strategy_cost<<endl;
/////////////////////////////////////////////
  FT pvalueBound=exp2(strategy_cost-globalProbLength);
  cout<<"p-value bound: "<<pvalueBound<<endl;
  cout<<"p-value bound: 2^(-"<<globalProbLength-strategy_cost<<")"<<endl;





  //cout<<"Root cost"<<CGAL::to_double(t.get_root()->leaf_cost)<<endl;

  
  /*
  cout<<"Setting monte carlo seed to "<<rand_seed2<<endl;
  pc.setRandomSeed(rand_seed2);
  pc.shuffle_population_ids();
  cout<<"Shuffling..."<<endl;
  
  
  for(Point_cloud::iterator it=pc.get_begin();it!=pc.get_end();it++)
    cout<<it->get<0>()<<" "<<it->get<1>()<<" "<<it->get<2>()<<" "<<it->get<3>()<<endl;
  
  Point_cloud_slice sl(pc);
  vector<Point_cloud_slice::size_type> v; 
  sl.set_bounds_of_slice (2,5);

  sl.getPopIdCounts(v);

  for(vector<Point_cloud_slice::size_type>::iterator it=v.begin();it!=v.end();it++)
    cout<<*it<<" ";
  cout<<endl;*/

  
/*  if(xml_output){
    // create and open a character archive for output
    std::string extension=".xml";
    std::ofstream ofs((if_name0+if_name1+typestr+extension).c_str());
    boost::archive::xml_oarchive xml(ofs);
    xml << boost::serialization::make_nvp("TREE",t);
  }

  if(vmd_output&&(pc.get_dim()==3)){
    std::string extension=".vmd";
    VMD_engine<TreeTraits, Representative> vmd(if_name0+if_name1+typestr+extension);
    vmd.generate_VMD_file(t);
  }  */
 
 

}


///IN run_application()
void Application_manager_blind::run_application()
{

  timerKS.start();
    
  if(!kd_tree){
    //cout<<"Setting random projection seed to "<<rand_seed<<endl;
    T_RP_splitter_functor<Point_cloud_slice>::init_random_vec_gen(pc.get_dim(),CGAL::Random(rand_seed));
    //cout<<"Setting constant_c to "<<constant_c<<endl;
 
    T_RP_splitter_functor<Point_cloud_slice>::set_constant_c(constant_c);
    T_RP_splitter_functor<Point_cloud_slice>::set_proj_dir(proj_dir);
    

//    oss << "precision"<<precision<<"_c"<<constant_c<<"_"<<rand_seed<<".RPT";
   //   oss << "_c"<<constant_c<<"_"<<rand_seed<<".RPT";
    oss << "_c"<<constant_c<< "_p"<<proj_dir<<"_w"<<proportional_weights<<".RPT";
    
    //if(nearest_neighbors)
    //  mutinfo_applicationNN<T_RP_splitter_functor<Point_cloud_slice> >(oss.str());
    //else
    typedef T_RP_splitter_functor<Point_cloud_slice> SplitType;
    mutinfo_application< SplitType,T_Pruning_seqcodelength_functor<Point_cloud_slice,SplitType> >(oss.str());
    
      
  }else{

    //if(nearest_neighbors)
    //  mutinfo_applicationNN<T_KD_splitter_functor<Point_cloud_slice> >(".KDT");
    //else{ 
      if(!color_optimized){
	oss << "kd_w"<<proportional_weights<<".RPT";

	typedef T_KD_splitter_functor<Point_cloud_slice> SplitType;
	mutinfo_application< SplitType,T_Pruning_seqcodelength_functor<Point_cloud_slice,SplitType> >(oss.str());
      }else{ //color_optimized
	oss << "_p"<<proj_dir<< "_color_opt.RPT";
	//cout<<" processing "<<oss.str()<<endl;
	T_color_opt_splitter_functor<Point_cloud_slice>::set_proj_dir(proj_dir);
	T_color_opt_splitter_functor<Point_cloud_slice>::init_random_vec_gen(pc.get_dim(),CGAL::Random(rand_seed));
	typedef T_color_opt_splitter_functor<Point_cloud_slice> SplitType;
	mutinfo_application< SplitType,T_Pruning_seqcodelength_color_opt_functor<Point_cloud_slice,SplitType> > (oss.str());
      }
      //}
  }
}
