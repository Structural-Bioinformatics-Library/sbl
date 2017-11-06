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

#ifndef __B_AND_B__
#define __B_AND_B__

#include <limits>
#include <algorithm>

#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif

#ifndef _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#include <boost/archive/xml_iarchive.hpp>
#endif


using namespace std;

/**
* Service Class Branch_and_Bound.
* A branch_and_bound object apply a Branch and Bound strategy to solve
* a given problem object.
*
* A branch_and_bound object can only be used to solve one problem !
*/

template<class problem> class branch_and_bound
{
public:

   typedef boost::archive::xml_oarchive Archive;

    private :

        /**
        * List of sub-problem, ordered by decreasing lowerbound.
        */
        list <problem*> problem_list;

        /**
        * Size of a solution (Columns number in the graph).
        */
        int solution_size;

        /**
        * Status of the branch_and_bound object.
        */
        int status;
        /**
        * Time taken by the resolution process.
        */
        double solve_time;
        /**
        * Should be removed, still possibly used in the branch and bound but not needed...
        */
        int max_visited_depth;
        /**
        * Number of node visited during the resolution process.
        */
        int visited_nodes;
        /**
        * Status of the solution (see symbols.h).
        */
        int solution_status;

        /**
        * best upperbound obtained during the Branch and Bound process.
        */
        float ub;
        /**
        * best lowerbound obtained during the Branch and Bound process.
        */
        float lb;
        /**
        * best feasible solution obtained during the Branch and Bound process.
        */
        vector<int> best_solution;

        /**
        * private functions
        */

        /**
        * Insert a sub-problem into the sub-problem list, respecting the lowerbound order.
        */
        void insert_prb_in_list(problem * my_problem)
        {
            int inserted(0);
            float new_lb(my_problem->get_lb_father());

            //easy case, empty list
            if(problem_list.empty())
                problem_list.push_front(my_problem);

            //general case
            else
            {
                typename list<problem*>::iterator it_list = problem_list.begin();

                while(it_list != problem_list.end())
                {
                    float current_lb((*it_list)->get_lb_father());

                    if(new_lb <= current_lb)
                    {
                        //place found
                        problem_list.insert(it_list,my_problem);
                        it_list=problem_list.end();
                        inserted = 1;
                    }
                    else
                        ++it_list;
                }
                if(inserted == 0) problem_list.push_back(my_problem);
            }
        };

        /**
        * Remove from the sub-problem list all sub-problem with a lowerbound bigger than the current best upperbound :
        * ie, fathom sub-problems by value dominance.
        */
        int sparse_list()
        {
            /* To be done */
            return(0);
        };

        /**
        * Update the best upperbound value, taking into account the results found in local_problem.
        * If the local_problem contain a better feasible solution, also update solution.
        */
        void update_ub(problem * local_problem)
        {
            float local_ub(local_problem->get_ub());
            vector<int> & local_solution(local_problem->get_solution());

            //If the subproblem contain a better solution
            if(local_ub < ub)
            {
                //Save the new best solution
                ub = local_ub;
                for(int s(0); s != solution_size; ++s)
                    best_solution[s] = local_solution[s];
            }
        };

        /**
        * Update the best lowerbound value, taking into account the results found in local_problem
        */
        void update_lb(problem * local_problem)
        {
            float local_lb(local_problem->get_lb());
            float stack_lb;     //LB in the problem_list

            //Update Lowerbound
            if(problem_list.empty())
            {
                if(local_lb > ub)         //fix : when the ub is not found on the last node
                    stack_lb = ub;
                else
                    stack_lb = local_lb;
            }
            else
            {
                problem * best_problem = problem_list.front();
                stack_lb = best_problem->get_lb_father();
            }
            if(MIN(stack_lb, local_lb) > lb)
            {
                lb = MIN(stack_lb, local_lb);
            }
        };


    public :

        /**
        * Constructors
        */
        branch_and_bound()
        {
            solution_size = 0;
            status = NOT_INITIALIZED;
            solution_status = NOT_INITIALIZED;
            solve_time = 0.;
            max_visited_depth = 0;
            visited_nodes = 0;
            ub =  SBL_APURVA_INFINITY;
            lb = -SBL_APURVA_INFINITY;
            best_solution.clear();
        };

        /**
        * Destructor
        */
        ~branch_and_bound()
        {
        	//should clear the list of problem
        };

        /**
        * Accessor
        */

        /**
        * Return the best upperbound found during the Branch and Bound process
        */
        float get_ub(){ return(ub); };
        /**
        * Return the best lowerbound found during the Branch and Bound process
        */
        float get_lb(){ return(lb); };
        /**
        * Return the best feasible solution found during the Branch and Bound process
        */
        vector<int> & get_solution(){ return(best_solution);};
        /**
        *
        */
        int get_status(){ return(status); };
        
        /**
        *
        **/
        int get_solution_status(){ return(solution_status); };
        
        /**
        * Return the number of sub-problem in the sub-problem list
        */
        int get_nb_prb_in_list(){ return(problem_list.size()); };
        /**
        * Return the time needed by the branch and bound resolution process.
        */
        double get_solve_time(){ return(solve_time); };

        /**
        * Solve the root problem, using a Branch and Bound strategy, accordingly to the given parameters
        */
        void solve(problem & root, parameters & my_param)
        {
            long tic_per_sec = sysconf(_SC_CLK_TCK);
            struct tms start, end;
            int tic1(times(&start));

            solution_size = root.get_size();
            best_solution=vector<int>(solution_size, -1);

            if(status == 3)
            {
                cout << "Branch and Bound already solved\n";
                exit(0);
            }

            /**************************************
            * Step 1 : Root                       *
            *                                     *
            **************************************/


            //XRT: KEEPING THIS IN CASE... 
	    /* //DEBUG */
	    /* unsigned call = 1; */
	    /* std::ofstream out ("parameters.xml"); */
	    /* Archive ar(out); */

	    /* //DEBUG */
	    /* my_param.set_call(call); */
	    /* ar & boost::serialization::make_nvp("lr_sgd_call", my_param); */
	    /* call++; */

            root.lr_sgd_solve(my_param);

            //update BandB informations
            ub = root.get_ub();
            lb = root.get_lb();

            vector<int> & root_solution(root.get_solution());
            for(int l(0); l != solution_size; ++l)
                best_solution[l] = root_solution[l];

            int tic2 = times(&end);
            solve_time = ((double)tic2 - (double)tic1) / (double)tic_per_sec;

            if(root.get_status() == OPTIMAL || root.get_status() == EPSILON)
            {
                //cout << "Solution found in Root : v(CMO) = " << -lb << ", found in " << root.get_solve_time() << "(sec), " << root.get_iter() << "(iter).\n";
                solution_status = status;
                return;
            }
            if(solve_time > my_param.time_limit)
            {
                //cout << "RP ub = " << ub << ", lb = " << lb << ", in " << root.get_solve_time() << " (s), " << root.get_iter() << "(iter)\n";
                solution_status = status;
                return;
            }
            if(my_param.max_node == 0)
            {
                //cout << "RP ub = " << ub << ", lb = " << lb << ", in " << root.get_solve_time() << " (s), " << root.get_iter() << "(iter)\n";
                solution_status = status;
                return;
            }

            /**************************************
            * Step 2 : Branch and Bound           *
            *                                     *
            **************************************/

            vector<int> up1(solution_size);
            vector<int> lo1(solution_size);
            vector<int> up2(solution_size);
            vector<int> lo2(solution_size);

            //cout << "RP ub = " << ub << ", lb = " << lb << ", in " << root.get_solve_time() << " (s), " << root.get_iter() << "(iter)\n";

            root.split(lo1, up1, lo2, up2);
            if(!root.is_splitted())
            {
                cout << "unable to split Root problem\n !";
                exit(0);
            }

            problem * subp1(root.create_subproblem(lo1, up1));
            problem * subp2(root.create_subproblem(lo2, up2));

            subp1->split(lo1, up1, lo2, up2);
            if(!subp1->is_splitted())
            {
                cout << "unable to split subp1 problem\n !";
                exit(0);
            }
            problem * subpA(subp1->create_subproblem(lo1, up1));
            problem * subpB(subp1->create_subproblem(lo2, up2));

            subp2->split(lo1, up1, lo2, up2);
            if(!subp2->is_splitted())
            {
                cout << "unable to split subp2 problem\n !";
                exit(0);
            }
            problem * subpC(subp2->create_subproblem(lo1, up1));
            problem * subpD(subp2->create_subproblem(lo2, up2));


            insert_prb_in_list(subpA);
            insert_prb_in_list(subpB);
            insert_prb_in_list(subpC);
            insert_prb_in_list(subpD);

            delete subp1;
            delete subp2;

            while(solution_status == 0)
            {
                /**************************************
                * Step 2.1 : Solve best sub-problem   *
                *                                     *
                **************************************/
            	//cout << "RP ub = " << ub << ", lb = " << lb << "\n";

                my_param.limit_lb = ub;     //to avoid spending to much time into useless subproblems

                problem * current_problem(problem_list.front());
                problem_list.pop_front();

                //XRT: KEPT HERE JUST IN CASE... 
		/* //DEBUG */
		/* my_param.set_call(call); */
		/* ar & boost::serialization::make_nvp("lr_sgd_call", my_param); */
		/* call++; */
		
                current_problem->lr_sgd_solve(my_param);

                //update upper_bound (and possibly get a new best solution) and lower_bound
                update_ub(current_problem);
                update_lb(current_problem);

                /**************************************
                * Step 2.2 : Divide into subproblem   *
                *            (if needed)              *
                **************************************/
                if( (ub-lb) > my_param.epsilon && (current_problem->get_lb() < ub) && (current_problem->get_status() != OPTIMAL)  )
                {
                    //cout << "BB -- Split  --> local ub = " << current_problem->get_ub() << ", local lb = " << current_problem->get_lb() << ", in " << current_problem->get_solve_time() << " (s), " << current_problem->get_iter() << "(iter)\n";
                    current_problem->split(lo1, up1, lo2, up2);
                    //if(!current_problem->is_splitted())
                    //{
                    //    cout << "unable to split sub-problem\n !";
                    //    cout << "Launch brut force solver !\n";
                    //    int tic3 = times(&end);
                    //    solve_time = ((double)tic3 - (double)tic1) / (double)tic_per_sec;
                    //    cout << "ub = " << -lb << " lb=" << -ub << " gap = " << (lb - ub)/ lb << " time_mip = " << solve_time << " n1= " << 0 << " n2= " << 0 << " narcs1= " << 0 << ", narcs2= " << 0 << ", iter= 0" << "\n";
                    //    current_problem->brut_solve();
                    //    update_ub(current_problem);
                    //    update_lb(current_problem);
                    //}
                    //else
                    //{
                     subp1 = current_problem->create_subproblem(lo1, up1);
                     subp2 = current_problem->create_subproblem(lo2, up2);

                     subp1->split(lo1, up1, lo2, up2);
                     if(!subp1->is_splitted())
                     {
                         cout << "unable to split subp1 problem\n !";
                         exit(0);
                     }
                     subpA = subp1->create_subproblem(lo1, up1);
                     subpB = subp1->create_subproblem(lo2, up2);

                     subp2->split(lo1, up1, lo2, up2);
                     if(!subp2->is_splitted())
                     {
                         cout << "unable to split subp2 problem\n !";
                         exit(0);
                     }
                     subpC = subp2->create_subproblem(lo1, up1);
                     subpD = subp2->create_subproblem(lo2, up2);


                     insert_prb_in_list(subpA);
                     insert_prb_in_list(subpB);
                     insert_prb_in_list(subpC);
                     insert_prb_in_list(subpD);

                     delete subp1;
                     delete subp2;
                    //}
                }
                else
                {
                    //cout << "BB -- fathom --> local ub = " << current_problem->get_ub() << ", local lb = " << current_problem->get_lb() << ", in " << current_problem->get_solve_time() << " (s), " << current_problem->get_iter() << "(iter)\n";
                }

                delete current_problem;

                int tic3 = times(&end);
                solve_time = ((double)tic3 - (double)tic1) / (double)tic_per_sec;

                visited_nodes++;

                /**************************************
                * Step 2.3 : Check end conditions     *
                *                                     *
                **************************************/
                if(lb == ub)
                {
                    lb = ub;
                    //cout << "Optimal Solution found\n";
                    solution_status = OPTIMAL;
                }
                else if((ub-lb) <= my_param.epsilon)
                {
                    //cout << "Solution found is in Epsilon range\n";
                    solution_status = EPSILON;
                }
                else if(solve_time >= my_param.time_limit)
                {
                    //cout << "Time-limit : Solve process ended\n";
                    solution_status = APPROXIMATE;
                }
                else if(visited_nodes >= my_param.max_node)
                {
                    //cout << "Node-limit : Solve process ended\n";
                    solution_status = APPROXIMATE;
                }
            }
        }





        /**
        * Print some stats about the run...
        */
        void print_stats(){;};
};

#endif
