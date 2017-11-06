// Copyright (c) 2008-2016 Inria Sophia Antipolis - Méditerranée (France).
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
// Author(s)     : Noel Malod-Dognin
//                 Rumen Andonov
// Contact       : sbl-contact@inria.fr
//                
//

#ifndef PARAMETERS_1
#define PARAMETERS_1


#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif

#ifndef _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#include <boost/archive/xml_iarchive.hpp>
#endif


#include <limits>

using namespace std;

/**
* Parameters Class.
* Contain all parameters needed to run a Branch and bound solver.
*/

class parameters
{
    public :
        /**
        * Maximum iteration number of sub-gradient descent for each problem / sub-problem.
        */
        int max_iteration;
        /**
        * Maximum visited node number during the Branch and Bound process.
        */
        int max_node;
        /**
        * Maximum computation time allowed for the Branch and Bound process.
        */
        double time_limit;
        /**
        * Relative gap value allowed. For exact solving, epsilon = 0 (default).
        */
        double epsilon;

        /**
        * not used anymore, should be removed
        */
        float limit_lb;

        /**
        * Gamma parameters, needed for the computation of the lambda update step
        */
        float gamma;
        /**
        * Theta parameters, used to dynamicaly change Gamma during Sub-Gradient Descent process.
        */
        float theta;

  //DEBUG
  //XRT: KEPT HERE IN CASE
  /* unsigned call_number; */

        /**
        * Default Constructor, usualy for root problem
        */
        parameters():
                   max_iteration(4000),
                   max_node(1000000),
                   time_limit(1800.0),
                   epsilon(0.0),
		     limit_lb(SBL_APURVA_INFINITY),
                   gamma(1.),
                   theta(0.9) /*0.5*/
                   {};

        /**
        * Constructor not used anymore, should be removed...
        */
        parameters(int iter, int node, double time, double eps, float ub=SBL_APURVA_INFINITY) :
                max_iteration(iter),
                max_node(node),
                time_limit(time),
                epsilon(eps),
                limit_lb(ub),
                gamma(1.),
                theta(0.5)
                {};

        /**
        * Destructor
        */
        ~parameters(){};


  //DEBUG
  //KEPT HERE IN CASE
  /* void set_call(unsigned call) {this->call_number = call;}; */

  template <class Archive>
  void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    // KEPT HERE IN CASE
    /* ar & boost::serialization::make_nvp("call", this->call_number); */
    ar & boost::serialization::make_nvp("max_iteration", this->max_iteration);
    ar & boost::serialization::make_nvp("max_node", this->max_node);
    ar & boost::serialization::make_nvp("time_limit", this->time_limit);
    ar & boost::serialization::make_nvp("epsilon", this->epsilon);
    ar & boost::serialization::make_nvp("limit_lb", this->limit_lb);
    ar & boost::serialization::make_nvp("gamma", this->gamma);
    ar & boost::serialization::make_nvp("theta", this->theta);
  };

};

#endif
