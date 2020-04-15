
# -*- coding: utf-8 -*-
"""
Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
All rights reserved.

This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
to use this file for non-commercial research purposes only.
This file remains at your institution and is not published, distributed, 
or otherwise transferred or made available to other than institution employees
and students involved in research under your supervision.

NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).

This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
and fitness for a particular purpose are disclaimed.

You should have received a copy of the license along with SBL (see LICENSE.txt). 
If not, see <http://sbl.inria.fr/license>

Author(s)     : Deepesh Agarwal <ag.deepesh@gmail.com> 
                Coudert David <David.Coudert@inria.fr>
                Molle-caillouet Christelle <Christelle.Molle-Caillouet@inria.fr>
                Frederic Cazals <Frederic.Cazals@inria.fr>
              
"""
# -*- coding: utf-8 -*-


"""

References:
===========

- Agarwal, D., Araujo, J., Caillouet, C., Cazals, F., Coudert, D., Pérennes, S.:
  Connectivity inference in mass spectrometry based structure
  determination. Technical Report 8320, Inria (2013),
  http://hal.inria.fr/hal-00837496

- Agarwal, D., Araujo, J., Caillouet, C., Cazals, F., Coudert, D., Pérennes, S.:
  Connectivity inference in mass spectrometry based structure determination. In
  European Symposium on Algorithms (ESA), volume 8125 of Lecture Notes in
  Computer Science, Sophia Antipolis, France, pages 289-300, September 2013.

- Stein et al.: Sage Mathematics Software (Version 5.10), The Sage Development
  Team, 2013, http://www.sagemath.org.


TODO:
=====

- Add reduction rules with pre- and post-processing to speedup computations

- Add generator of random instances

"""

################################################################################
#
#          Copyright (C) 2013 David Coudert <david.coudert@inria.fr>
#                             and Deepesh Agarwal
#                             and Julio-Cesar Silva Araujo
#                             and Christelle Caillouet
#                             and Frederic Cazals
#                             and Stephane Pérennes
#
# Distributed  under  the  terms  of  the  GNU  General  Public  License (GPL)
#                         http://www.gnu.org/licenses/
################################################################################

#OS
import os,sys
from copy import copy
#import pdb

# import from Sage library
from sage.all import *
from sage.numerical.mip import MixedIntegerLinearProgram, MIPSolverException
from sage.rings.infinity import Infinity
from sage.graphs.spanning_tree import kruskal
from sage.misc.misc import cputime

from Connectivity_inference_data_structures import *



##\sbl_add_package_main_class{Connectivity_inference, SBL::Connectivity_inference_engine::MCI_MILP_engine,
##  A class implementing the  Mixed Integer Linear Program (MILP) to solve
##  Connectivity inference problems.,
##  A class implementing the  Mixed Integer Linear Program (MILP) to solve
##  Connectivity inference problems.
## xfc: grouping \n
## dagarwal: small classes..no need of grouping?
##  }
class MCI_MILP_engine:

    ## \name Group name: Deepesh, please propose
    ## @{
    ## @}


    def __init__(self, specification, alpha=1, solver=None, verbose=0):
        """
        Initialize the MILP engine according the problem specification.


        INPUTS:

        - specification -- Object of type MCI_specification specifying the input
          of a connectivity inference problem.

        - alpha -- (default: 1) Tradeoff parameter for the solutions. `alpha in
          [0..1]`. When `alpha==1`, we minimize the number of edges
          independently of edge weights. When `alpha==0`, we minimize the sum
          over selected edges of (1-weight[e]).

        - solver -- (default: None) Allows for specifying the MILP solver (GLPK,
          CPLEX, etc.). By default, it uses the default solver of your Sage
           installation.
        
        - verbose -- (default: False) Displays some informations when set to
          True.
        """
        self.mci_spec = specification
        self._alpha   = alpha
        self._mcc     = None
        self.__solver = solver
        self.__timer = MCI_timer()
        
        #
        # ==> Prepare data for the MILP engine
        #
        
        # By default all contacts between the proteins of an oligomer are
        # possible. So we have a clique between these proteins.
        oligomers = self.mci_spec.get_oligomers()
        self.__graph = Graph()
        for oligo in oligomers:
            self.__graph.add_edges(e for e in Combinations(oligomers[oligo],2) )
        #print "nb possible edges: ", self.__graph.num_edges()
        self.__enforced_contacts = set()
        self.__forbidden_contacts = set()
        self.__weight = dict(zip(self.__graph.edges(labels=None),[MCI_contact.default_weight]*self.__graph.num_edges()))
        
        
        # If edge labels or edge weights are provided
        for contact in self.mci_spec.get_annotated_contacts():
            e = contact.get_pair()
            if not self.__graph.has_edge(e) and not e in self.__forbidden_contacts:
                raise ValueError("Label or weight specified for unknown contact "+str(contact)+".")
#"+str(contact.get_FEP_label())+" "+str(contact.get_weight())+".\n"+str(self.__graph.edges(labels=None)))

            l = contact.get_FEP_label()
            if l=='F': # Remove forbidden edges/contacts from the graph
                self.__graph.delete_edge(e)
                self.__forbidden_contacts.add(e)
            elif l=='E': # Store enforced edges/contacts
                self.__enforced_contacts.add(e)
            elif l!='P': # This should never happen
                raise ValueError("The label of contact "+str(contact)+" must be in ['F', 'E', 'P'].")
            
            w = contact.get_weight()
            # Weights must be in [0..1]
            if (0<=w) and (w<=1):
                self.__weight[e] = w
            elif w!=1:
                raise ValueError('The weight of contact '+str(contact)+' must be in [0..1].')
        
        # Check if the graph of possible contacts is connected. If not, then the
        # problem is infeasible and so we raise an error
        if not self.__graph.is_connected():
            raise ValueError("Infeasible problem: the input set of possible contacts is not connected.")
        
        
        # Update enforced contacts w.r.t. oligomers and forbidden contacts.  If
        # an oligomer has only |oligomer|-1 possible edges, we force them
        for oligo in oligomers:
            E = []
            for u,v in Combinations(oligomers[oligo],2):
                contact = MCI_contact(u,v).get_pair()
                if not contact in self.__forbidden_contacts:
                    E.append(contact)
            if len(E)==len(oligomers[oligo])-1:
                self.__enforced_contacts.update(E)
            elif len(E)<len(oligomers[oligo])-1:
                raise ValueError("Not enough allowed contacts for oligomer "+str(oligomers[oligo]))
        
        # We then initialize methods for evaluating the cost of a solution
        # either by weights or by the number of edges or some tradeoff
        self._init_opt           = +Infinity
        self._update_opt         = min
        self._in_optimality_ball = lambda _thiscost,_thisopt,_thisgap: _thiscost<=_thisopt+_thisgap
        if self._alpha==1: # To optimize the number of edges only
            self._cost_of_contact = lambda _contact: 1
            self._compute_solution_cost = lambda _lcontacts: len(_lcontacts)
            
            # dagarwal: temporarily introducing following two lambda funcs
            self._compute_cost_edge_size = self._compute_solution_cost
            self._compute_cost_due_to_weights = lambda _lcontacts: 0
            
        else: # General method
            # alpha*len(_lcontacts) + (1-alpha)*sum( (1-weight[e]) for e in _lcontacts )
            #    = alpha*len(_lcontacts) + (1-alpha)*( len(_lcontacts) - sum( weight[e] for e in _lcontacts ) )
            #    = len(_lcontacts) - (1-alpha)*sum( weight[e] for e in _lcontacts )
            # self._compute_solution_cost = lambda _lcontacts: (len(_lcontacts) - (1-self._alpha)*sum( self.__weight[_e] for _e in _lcontacts ))
            self._cost_of_contact = lambda _contact: ( self._alpha + (1-self._alpha)*(MCI_contact.default_weight-self.__weight[_contact]) )
            self._compute_solution_cost = lambda _lcontacts: sum( self._cost_of_contact(_e) for _e in _lcontacts )
            # dagarwal: temporarily introducing following two lambda funcs
            self._compute_cost_edge_size = lambda _lcontacts: 0.5*(self._alpha + 1)*(len(_lcontacts))
            self._compute_cost_due_to_weights = lambda _lcontacts: (self._alpha -1)*sum(self.__weight[_e] for _e in _lcontacts)

        if verbose > 1:
            print "Number of edges",self.__graph.size()
            print "Enforced contacts",list(self.__enforced_contacts)
            print "Forbidden contacts",list(self.__forbidden_contacts)
            
        #print "Number of contacts explored: ",self.__graph.size()
        #print "list of contacts explored: ", self.__graph.edges()
        
        # xfc: a contact contains the label/weight information if any
        # xfc: self.mci_spec.get_annotated_contacts()
        #test run for annotated contacts:
        #########################################################
        #print "set of ann. contacts: ", self.mci_spec.get_annotated_contacts()
        #for contact in  self.mci_spec.get_annotated_contacts():
            #print "contact: label --", contact, ": ", contact.get_FEP_label()
            #print "contact: weight --", contact, ": ", contact.get_weight()
        ############################################################


    def get_number_of_contacts_explored(self):
        return self.__graph.size()
        
    #===============================================================================
    #===== MILP formulation ========================================================
    #===============================================================================

    def MCI_MILP(self, algorithm='flow', optimality_gap=0, max_degree=None,
                 known_solutions=None, time_limit=None, verbose=0):
        """
        Mixed Integer Linear Programming formulation for the MCI problem.

        This method is a front-end to the resolution methods. It calls the most
        appropriate method for the couple (instance, algorithm).

        By default, we use the flow formulation to ensure connectivity of the
        oligomers (i.e., the subgraph induced by a oligomer must be connected). When
        the algorithm parameter starts with 'mad', we use the maximum average degree
        (mad) formulation instead of the flow formulation to ensure the connectivity
        of the oligomers. 

        This method can be used either to compute an optimal solution, or to
        enumerate all optimal solutions, or to enumerate all solutions with cost at
        most OPT+optimality_gap.

        It is possible to bound the number of incident edges per vertex using the
        max_degree parameter. This is independent of the chosen formulation (mad or
        flow).

        INPUTS:

        - algorithm -- (default: 'flow') name of the algorithm to be executed among:

            - 'flow': returns an optimal solution using the flow formulation.

            - 'mad': returns an optimal solution using the mad formulation.

            - 'flow_all' and 'mad_all': return all optimal solutions using either
              the flow or the mad formulation.

            - 'flow_gap' and 'mad_gap': return all solutions whose cost differ by at
              most optimality_gap of the optimal one, using either the flow or the
              mad formulation.

        - optimality_gap -- (default: 0) this parameter is used only when the
          specified algorithm ends with 'gap' to return all solutions whose cost
          differ by at most optimality_gap of the optimal one.

        - max_degree -- (default: None) integral value upper bounding the degree of
          the vertices in the solutions (number of edges incident to a single
          vertex).

        - known_solutions -- (default: None) list of known solutions. New
          solutions, if any, must be different from already known solutions.

        - time_limit -- (default: None) This parameter is used only when the
          specified algorithm ends with `all` or `gap`. When set to a strictly
          positive value, the search for new valid solutions ends as soon as the
          specified computation time is exceeded.

        - verbose -- (default: False) display some informations when sets to True.

        OUTPUT:

        An object of class MCI_solutions containing the list of found
        solutions. Each solution is a tuple (cost, list of contacts, computation
        time). The later parameter is indicative only and may not be set
        correctly.

        """
        self.__timer.set_time_limit(time_limit)

        if self.__graph.order()<2:
            # No solution can be found
            return MCI_solutions()

        if max_degree is not None:

            if self.__graph.order()==2 and max_degree==1:
                # We have a unique candidate solution. We return it if it is valid.
                return self.__check_unique_candidate_solution(max_degree=max_degree)

            elif max_degree<2:
                raise ValueError('The max_degree parameter must be >= 2.')

        optimality_gap = optimality_gap if algorithm.endswith('gap') else 0
        if optimality_gap<0:
            raise ValueError('Parameter optimality_gap must be >= 0.')
        elif optimality_gap<10**-9: # to prevent numerical instabilities
            optimality_gap = 10**-9


        if self.__graph.size()<self.__graph.order()-1:
            # If the number of possible+enforced contacts is less than the
            # number of vertices-1, no solution can be found.
            return MCI_solutions()

        elif self.__graph.size()==self.__graph.order()-1:
            # We have a unique candidate solution. We return it if it is valid.
            return self.__check_unique_candidate_solution(max_degree=max_degree)


        if algorithm.startswith('flow') or algorithm.startswith('mad'):

            if (algorithm.endswith('all') or algorithm.endswith('gap')) and self._alpha==1 \
                    and not self.__timer.time_is_limited():
                # We compute solutions minimizing the number of edges. We use
                # the decomposition method since it may speed up the resolution.
                solutions = self.__MCI_MILP_with_decomposition(algorithm=algorithm, max_degree=max_degree,
                                                               optimality_gap=optimality_gap,
                                                               verbose=verbose)
                if known_solutions is None:
                    known_solutions = solutions
                else:
                    known_solutions.add_known_solutions(solutions)

            # We use the standard method
            return self.__MCI_MILP(algorithm=algorithm, max_degree=max_degree,
                                   optimality_gap=optimality_gap, verbose=verbose,
                                   known_solutions=known_solutions)

        raise ValueError('Algorithm '+algorithm+' not yet implemented.')



    def __check_unique_candidate_solution(self, max_degree=None):
        """
        Return the unique candidate solution if it is valid.
        """
        solution = MCI_solutions()
        if (max_degree is None) or (max(self.__graph.degree())<=max_degree):
            list_of_contacts = [MCI_contact(u,v).get_pair() for u,v in self.__graph.edge_iterator(labels=None)]
            sol = MCI_set_of_contacts( list_of_contacts )
            if sol.is_valid_solution(self.mci_spec.get_oligomers()):
                cost = self._compute_solution_cost( list_of_contacts )
                solution.append_solution_tuple( (cost, sol, 0) )

        return solution



    def __MCI_MILP(self, algorithm='flow', max_degree=None,
                   optimality_gap=0, known_solutions=None, verbose=0):
        """
        Mixed Integer Linear Programming formulation for the MCI problem.

        This method implements the MILP formulation for the MCI problem. It
        takes as input all the parameters of the method 'MCI_MILP', and has the
        same output.
        """
        # Initialize set of solutions and optimal cost
        if known_solutions is None:
            known_solutions = list()
            opt = self._init_opt
        else:
            opt = self._update_opt( cost for cost,_,_ in known_solutions )
        solutions = MCI_solutions()
        solutions.add_known_solutions(known_solutions)

        possible_contacts = [MCI_contact(u,v).get_pair() for u,v in self.__graph.edge_iterator(labels=None)]

        # Write the MILP
        self.__MCI_MILP_reset()
        self.__MCI_MILP_add_common_constraints(algorithm=algorithm, max_degree=max_degree,
                                               known_solutions=known_solutions)
        self.__MCI_MILP_set_objective()

        if verbose > 1:
            print "MILP written"

        while True:
            
            try:
                # Launch the solver
                obj = self._mcc.solve(log=1 if verbose > 0 else 0)
                yy = self._mcc.get_values(self._y)

                # Extract the solution (list of selected contacts) and compute its cost
                list_of_contacts = sorted([e for e in possible_contacts if yy[e]==1])
                sol = MCI_set_of_contacts( list_of_contacts )
                cost = self._compute_solution_cost(sol)

                # We double check the solution
                if sol.is_valid_solution(self.mci_spec.get_oligomers()):
                    sol.store_cost_components(self._compute_cost_edge_size,self._compute_cost_due_to_weights)
                    if algorithm in ['mad', 'flow']:
                        solutions.append_solution_tuple( (cost,sol,self.__timer.get_time_diff()) )
                        break

                    # Else, we want to enumerate solutions
                    opt = self._update_opt(opt, cost)
                    #print len(solutions), len(sol),cost,opt,optimality_gap,self._in_optimality_ball(cost, opt, optimality_gap),str(list(sol))
                    if self._in_optimality_ball(cost, opt, optimality_gap):
                        solutions.append_solution_tuple( (cost,sol,self.__timer.get_time_diff()) )
                        if verbose > 0:
                            print cost,str(list(sol))
                        
                        # We add this constraint to avoid finding twice the same solution
                        self._mcc.add_constraint( self._mcc.sum( self._y[e] for e in sol ) <= len(sol)-1 )
                    else:
                        break
                #nb = raw_input('---- Press return ----')
                if self.__timer.time_is_up():
                    break

            except MIPSolverException:
                if not solutions and verbose > 0:
                    print 'No solution found (infeasible problem).'
                break

        if ( algorithm.endswith('all') or algorithm.endswith('gap') ) \
                and len(solutions)>len(known_solutions) and not self.__timer.time_is_up():
            # The constraint generation method we use to compute all the solutions
            # is fast, but the solver may be trapped in a branch of the search tree
            # and so some solutions cannot be found. To cope with this situation, it
            # is sometimes necessary to fully regenerate the MILP. This is done with
            # a new call to the function. This ensures that all solutions will be
            # found.
            solutions = self.__MCI_MILP(max_degree=max_degree, algorithm=algorithm,
                                        optimality_gap=optimality_gap,
                                        known_solutions=solutions, verbose=verbose)

        return solutions



    def __MCI_MILP_reset(self):
        """
        Reset the MILP solver and the variables
        """
        if not self._mcc is None:
            del self._mcc
        try:
            self._mcc = MixedIntegerLinearProgram(maximization=False, solver=self.__solver)
        except:
            print "Warning: the specified solver ("+self.__solver+") is not available."
            print "\tThe default solver will be used instead."
            self._mcc = MixedIntegerLinearProgram(maximization=False)
                

        self._f = self._mcc.new_variable(dim=1, nonnegative=True) # flow variables
        #self._f = self._mcc.new_variable(dim=1) # flow variables
        self._y = self._mcc.new_variable(dim=1, integer=True, nonnegative=True) # binary variables per edges
        #self._y = self._mcc.new_variable(dim=1, integer=True) # binary variables per edges


    def __MCI_MILP_add_common_constraints(self, algorithm='flow', max_degree=None, known_solutions=None):
        """
        Add connectivity and max_degree constraints. Also add constraints to
        prevent finding again a known solution.
        """
        # We copy the set of oligomers to speed up operations
        my_oligomers = copy(self.mci_spec.get_oligomers())
        my_oligomers['_global_'] = set(self.__graph.vertices())

        N = self.__graph.order()
        
        if algorithm.startswith('mad'):
            # We use the maximum average degree (mad) formulation to ensure
            # connectivity of the induced subgraphs. With this formulation, we get a
            # spanning tree over the edges of the oligomer. We then link
            # corresponding edges with global edges.
            for O in my_oligomers:
                H = self.__graph.subgraph(my_oligomers[O])

                # Each edge distributes a potential of 1 to its end vertices
                for u,v in H.edge_iterator(labels=None):
                    self._mcc.add_constraint( self._f[O,u,v] + self._f[O,v,u] == self._y[O,MCI_contact(u,v).get_pair()] )

                # The sum of the potentials collected by a vertex is less than one
                for u in H.vertex_iterator():
                    self._mcc.add_constraint( self._mcc.sum( self._f[O,u,v] for v in H.neighbor_iterator(u) ) <= 1 - 1.0/H.order() )

                # The spanning tree has H.order()-1 edges
                self._mcc.add_constraint( self._mcc.sum( self._y[O,MCI_contact(u,v).get_pair()] for u,v in H.edge_iterator(labels=None) ) == H.order()-1 )

                # We link the spanning tree edges with global edges
                for u,v in H.edge_iterator(labels=None):
                    self._mcc.add_constraint( self._y[O,MCI_contact(u,v).get_pair()] - self._y[MCI_contact(u,v).get_pair()] <= 0 )

        elif algorithm.startswith('flow'):
            # We use one flow per oligomer to force connectivity of the induced
            # subgraphs
            for O in my_oligomers:
                H = self.__graph.subgraph(my_oligomers[O])
                source = H.random_vertex()

                for u in H.vertex_iterator():
                    # Flow conservation constraints
                    tmp = (-(H.order()-1)) if u==source else 1
                    self._mcc.add_constraint( self._mcc.sum( self._f[O,v,u]-self._f[O,u,v] for v in H.neighbor_iterator(u) ) ==  tmp)

                    # An edge is selected if it carries some flow
                    for v in H.neighbor_iterator(u):
                        self._mcc.add_constraint( self._f[O,u,v] - N*self._y[MCI_contact(u,v).get_pair()] <= 0 )
                        self._mcc.add_constraint( self._f[O,v,u] - N*self._y[MCI_contact(u,v).get_pair()] <= 0 )

        else:
            raise ValueError('Algorithm '+algorithm+' not yet implemented.')

        # Add constraints on the maximum degree of vertices in solutions
        if max_degree is not None:
            for u in self.__graph.vertex_iterator():
                self._mcc.add_constraint( self._mcc.sum( self._y[MCI_contact(u,v).get_pair()] for v in self.__graph.neighbor_iterator(u) ) <= max_degree )

        # Specify enforced contacts
        for u,v in self.__enforced_contacts:
            self._mcc.add_constraint( self._y[MCI_contact(u,v).get_pair()] == 1 )


        # Add constraints to avoid finding twice the same solution
        if known_solutions:
            for sol in known_solutions:
                self._mcc.add_constraint( self._mcc.sum( self._y[contact] for contact in sol[1]) <= len(sol[1]) -1 )


        # Set y variables as binary
        self._mcc.set_binary(self._y)



    def __MCI_MILP_set_objective(self, alpha=1):
        """
        Set objective function to minimize either the number of edges or the sum
        of the weights or a tradeoff.
        """
        # Count the number of selected edges, and the sum overall selected edges
        # of (1-weight[e])
        possible_contacts = [MCI_contact(u,v).get_pair() for u,v in self.__graph.edge_iterator(labels=None)]
        #self._mcc.add_constraint( self._mcc.sum( self._y[e] for e in possible_contacts ) - self._f['number_of_edges'] <= 0)
        #self._mcc.add_constraint( self._mcc.sum( (MCI_contact.default_weight-self.__weight[e])*self._y[e] for e in possible_contacts ) - self._f['sum_weights'] <= 0 )

        # Set the tradeoff constraint
        #self._mcc.add_constraint( self._alpha*self._f['number_of_edges'] + (1-self._alpha)*self._f['sum_weights'] - self._f['myobj'] <= 0)
        
        self._mcc.add_constraint( self._mcc.sum( self._cost_of_contact(e)*self._y[e] for e in possible_contacts ) - self._f['myobj'] <= 0)
        
        # We allow negative value for the objective
        self._mcc.set_min(self._f['myobj'], -self.__graph.size())

        # Set the objective
        self._mcc.set_objective(self._f['myobj'])



    def __make_new_MCI_MILP_engine_from_parameters(self, oligomers, vertices, verbose=0):
        """
        Return a new instance of MCI_MILP_engine with given specifications
        """
        other_spec = MCI_specification(None)
        other_spec.update_vertices(vertices)
        for O in oligomers:
            other_spec.update_oligomers(O, oligomers[O])

        other = MCI_MILP_engine(other_spec, alpha=self._alpha, solver=self.__solver, verbose=verbose)
        
        # We now cope with annotations. In particular, some contacts may have
        # been forced to be enforced by the constructor while they should be
        # forbidden.
        for u,v in other.__graph.edge_iterator(labels=None):
            e = MCI_contact(u,v).get_pair()
            if e in self.__weight:
                other.__weight[e] = self.__weight[e]

            if e in self.__enforced_contacts:
                other.__enforced_contacts.add(e)
            elif e in self.__forbidden_contacts:
                other.__forbidden_contacts.add(e)
                other.__enforced_contacts.discard(e)
                del other.__weight[e]

        if other.__forbidden_contacts: # it is not possible to delete edges during the for loop.
            other.__graph.delete_edges(other.__forbidden_contacts)

        return other



    def __MCI_MILP_with_decomposition(self, max_degree=None, algorithm='flow_all',
                                      optimality_gap=0, verbose=0):
        """
        This method decomposes the problem into smaller problems to speed up
        resolution. This is particularly useful for generating all solutions.
        """
        oligomers = copy(self.mci_spec.get_oligomers())

        # We search for a subset of vertices that are in all oligomers
        Sidem = set(self.__graph.vertices())
        for O in oligomers:
            Sidem = Sidem&oligomers[O]

        if len(Sidem)<2 or len(Sidem)>self.__graph.order()-2:
            # The direct method is sufficient for this case
            return self.__MCI_MILP(max_degree=max_degree, algorithm=algorithm,
                                   optimality_gap=optimality_gap, verbose=verbose)


        # We now decompose the instance into two smaller instances
        oligo = {'A': MCI_oligomers(), 'B': MCI_oligomers()}
        oligo['A'][0] = set(Sidem)
        for O in oligomers:
            x = oligomers[O]-Sidem
            if x:
                oligo['B'][O] = x

        cpt_valid = 0
        cpt_invalid = 0
        solutions = MCI_solutions()
        opt = self._init_opt
        new_vertex = 'O_o - '+str(Sidem) # a unique identifier

        for A,B in Permutations(['A','B']):

            # We compute all the solutions for oligo[A]
            VA = oligo[A].get_vertices_from_oligomers()
            other = self.__make_new_MCI_MILP_engine_from_parameters(oligo[A], VA, verbose=verbose)
            res_A = other.__MCI_MILP_with_decomposition(max_degree=max_degree, algorithm=algorithm,
                                                        optimality_gap=optimality_gap, verbose=verbose)

            if not res_A: # We need solutions for A => go to next iteration
                continue

            # We compute all the solutions between the vertices of oligo[B] plus
            # a vertex replacing oligo[A]. So we have at least 1 solution, a
            # star with center 'O_o'
            oligo_tmp = copy(oligo[B])
            for O in oligo_tmp:
                oligo_tmp[O].add(new_vertex)
            VB = oligo_tmp.get_vertices_from_oligomers() # set.union(*[set(oligo_tmp[O]) for O in oligo_tmp])
            other = self.__make_new_MCI_MILP_engine_from_parameters(oligo_tmp, VB, verbose=verbose)
            res_B = other.__MCI_MILP_with_decomposition(max_degree=max_degree, algorithm=algorithm,
                                                        optimality_gap=optimality_gap, verbose=verbose)

            if verbose > 1:
                print len(res_A),'and',len(res_B),'blocks for building solutions.'

            # We combine the solutions
            for sol in res_B:
                # For all solutions in res_B, we build the graph, store the
                # neighbors of 'O_o' and remove that vertex from the graph
                G = Graph()
                G.add_edges(sol[1])
                NO = G.neighbors(new_vertex)
                G.delete_vertex(new_vertex)
                E = [MCI_contact(u,v).get_pair() for u,v in G.edge_iterator(labels=None)]

                # For all possible manner of connecting the edges between 'O_o' and
                # vertices of oligo[B] to vertices of oligo[A]
                Z = list(VA)*len(NO)
                for l in Arrangements(Z, len(NO)):
                    # We take a copy of G and add edges between vertices in oligo[A]
                    # and vertices in oligo[B]
                    Ep = [MCI_contact(u,v).get_pair() for u,v in zip(l,NO)]
                    if any(e in self.__forbidden_contacts for e in Ep):
                        continue
                    H = E+Ep

                    # For all spanning tree over the vertices of VA, we add
                    # corresponding edges to the solution
                    for sola in res_A:
                        list_of_contacts = H+list(sola[1])
                        new_sol = MCI_set_of_contacts( list_of_contacts )

                        # We store the solution if it is valid
                        if new_sol.is_valid_solution(oligomers):
                            new_cost = self._compute_solution_cost( new_sol )
                            opt = self._update_opt(new_cost, opt)
                            if self._in_optimality_ball(new_cost, opt, optimality_gap) and not (new_cost, new_sol, 0) in solutions:
                                solutions.append_solution_tuple( (new_cost, new_sol, 0) )
                                cpt_valid += 1

            if verbose > 1:
                print 'Current count:',cpt_valid,'solutions.'

        if verbose > 1:
            print cpt_valid,'solutions have been constructed.'

        return solutions # self.__prune_solutions(solutions, optimality_gap=optimality_gap)
    

    #===============================================================================
    #===== Methods to control computation time limit ===============================
    #===============================================================================


class MCI_timer:

    def __init__(self):
        self.reset()

    def reset(self):
        """
        Reset the timer.
        """
        self.__time_zero = cputime()
        self.__previous = self.__time_zero
        self.__deadline = +Infinity

    def set_time_limit(self, time_limit):
        """
        Set the time limit to the specified parameter.
        """
        if time_limit is not None:
            if time_limit>0:
                self.__deadline = cputime()+time_limit
            else:
                raise ValueError("The maximum computation time must be positive.")

    def time_is_limited(self):
        """
        Return True if a time limit has been specified.
        """
        return self.__deadline is not Infinity

    def time_is_up(self):
        """
        Return True is the allowed computation time is over.
        """
        return self.__deadline<cputime()

    def get_time_diff(self):
        """
        Return the laps of time since previous call to this method.
        """
        res = cputime()-self.__previous
        self.__previous = cputime()
        return res
