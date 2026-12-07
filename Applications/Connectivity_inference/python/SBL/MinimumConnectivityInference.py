
#! sage -python3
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
"""
Minimum Connectivity Inference
==============================

This file implements a Mixed Integer Linear Programming (MILP) exact formulation
and a greedy heuristic algorithm for solving the Minimum Connectivity Inference
(MCI) problem. See references for detailled explanation of the problem and of
the algorithms.

The MILP formulation can be used either to compute an optimal solution, or to
enumerate all optimal solutions, or to enumerate all solutions with cost at most
OPT+optimality_gap.


Implementation notes:
=====================

- This code is to be used with the Sage open source mathematics software system
  (version 5.10 or higher). See http://www.sagemath.org

- This code requires the HeapDict data structure (version 1.0.0 or higher). See
  https://pypi.python3.org/pypi/HeapDict


Usage:
======

Assuming an example data file containing:

BEGINCOLORS:
3
Deepesh Julio Christelle Frederic
Deepesh Frederic David Stephane
Julio Christelle David Stephane
ENDCOLORS

   sage: %runfile MinimumConnectivityInference.py        # load code

   sage: complexes = read_complexes_from_file('some-path/to/example.txt')
   sage: complexes
   {0: set(['Julio', 'Deepesh', 'Frederic', 'Christelle']),
   1: set(['Deepesh', 'Frederic', 'Stephane', 'David']),
   2: set(['Julio', 'Christelle', 'Stephane', 'David'])}

   sage: res = MCI_Greedy(complexes)                     # a greedy solution
   sage: res
   (6,
    [('David', 'Stephane'),
     ('Deepesh', 'Frederic'),
     ('Christelle', 'Julio'),
     ('Christelle', 'Frederic'),
     ('Deepesh', 'Stephane'),
     ('Christelle', 'Stephane')],
    0.004439999999931388)

   sage: res = MCI_MILP(complexes, algorithm='flow')     # an optimal solution
   sage: res
   [(6.0,
    [('Christelle', 'Julio'),
     ('David', 'Frederic'),
     ('David', 'Stephane'),
     ('Deepesh', 'Frederic'),
     ('Frederic', 'Julio'),
     ('Julio', 'Stephane')],
    0.07952599999999954)]

   sage: res = MCI_MILP(complexes, algorithm='flow_all') # all optimal solutions
   sage: len(res)
   64
   sage: rex = MCI_MILP(complexes, algorithm='mad_all')  # using mad formulation
   sage: len(rex)
   64
   sage: compare_solution_sets(res,rex)
   True

   sage: pretty_print_solutions(complexes, res[:2])  # print the first 2 solutions
   *********************************
   Unnamed instance : 6 nodes, 30 flow links, 15 select links.
   OPT SOL 1
   OPT MCC-Inferrence : 6.0
   Active Links : (Christelle,Julio) (David,Deepesh) (David,Julio) (David,Stephane) (Deepesh,Frederic) (Deepesh,Julio)
   *********************************
   Tree in Color Set 0 : (Christelle,Julio) (Deepesh,Frederic) (Deepesh,Julio)
   Tree in Color Set 1 : (David,Deepesh) (David,Stephane) (Deepesh,Frederic)
   Tree in Color Set 2 : (Christelle,Julio) (David,Julio) (David,Stephane)
   Global flow : (Christelle,Julio) (David,Deepesh) (David,Julio) (David,Stephane) (Deepesh,Frederic)
   *********************************
   0.0260280000001
   *********************************
   OPT SOL 2
   OPT MCC-Inferrence : 6.0
   Active Links : (Christelle,David) (Christelle,Julio) (David,Deepesh) (David,Stephane) (Deepesh,Frederic) (Deepesh,Julio)
   *********************************
   Tree in Color Set 0 : (Christelle,Julio) (Deepesh,Frederic) (Deepesh,Julio)
   Tree in Color Set 1 : (David,Deepesh) (David,Stephane) (Deepesh,Frederic)
   Tree in Color Set 2 : (Christelle,David) (Christelle,Julio) (David,Stephane)
   Global flow : (Christelle,David) (Christelle,Julio) (David,Deepesh) (David,Stephane) (Deepesh,Frederic)
   *********************************
   0.00307699999996
   *********************************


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

# import from Sage library
from sage.all import *
from sage.numerical.mip import MixedIntegerLinearProgram, MIPSolverException
from sage.rings.infinity import Infinity
from sage.graphs.spanning_tree import kruskal
from sage.misc.misc import cputime



# We use headdict (instead of heapq) because it supports increase/decrease-key
# operations
#from heapdict import heapdict


#===============================================================================
#===== Miscelaneous functions ==================================================
#===============================================================================

class MCI_tools:
    @staticmethod
    def _e_(u,v):
        """
        This private method is to be consistent with global assumption that for an
        edge e=(u,v) we have u<v.
        """
        return (u,v) if u<v else (v,u)

    @staticmethod
    def get_vertices_from_complexes(complexes):
        """
        Returns the set of vertices involved in the complexes.
        """
        V = set()
        for C in complexes:
            V.update(complexes[C])
        return V

    @staticmethod
    def get_dict_of_complexes_per_vertex(complexes):
        """
        Returns a dictionary keyed by vertices associating to each vertex the set of
        complexes it belongs to.
        """
        set_of_complexes = {}
        for C in complexes:
            for u in complexes[C]:
                if not u in set_of_complexes:
                    set_of_complexes[u] = set()
                set_of_complexes[u].add(C)
        return set_of_complexes

    @staticmethod
    def __check__entries__(complexes, G=None, weight=None, max_degree=None):
        """
        This private method is to be used by the MCI_MILP and MCI_Greedy methods.
        It ensures that the graph G and the weight dictionary contains all necessary
        values.
        """
        if max_degree is not None and max_degree<2:
                raise ValueError('The max_degree parameter msut be >= 2.')

        V = MCI_tools.get_vertices_from_complexes(complexes)
        N = len(V)
        if G is None:
            # By default the graph is a clique
            G = graphs.CompleteGraph(N)
            G.relabel(perm=list(V), inplace=True)
        elif not V == set(G.vertices()):
            raise ValueError('The graph and the complexes cover different sets of vertices.')

        if weight is None:
            weight = dict(zip(G.edges(labels=None),[1]*G.num_edges()))
        else:
            # We ensure that we have a positive or null weight for all edges
            for e in G.edge_iterator(labels=None):
                if not e in weight:
                    raise ValueError('Edge '+str(e)+' must be given a weight.')
                elif weight[e] < 0:
                    raise ValueError('The weight of edge '+str(e)+' must be >= 0.')

        return G, weight

    @staticmethod
    def is_valid_solution(complexes, solution, V=None):
        """
        Return True if the solution is valid.

        A solution is a pair (cost, list of edges) or a triple (cost, list of edges,
        time). A solution is valid if for each complexe, the subgraph induced by
        that complexe over the list of edges is connected.
        """
        G = Graph()
        if V is None:
            V = MCI_tools.get_vertices_from_complexes(complexes)
        G.add_vertices(V)
        G.add_edges(solution[1])
        if not G.is_connected():
            return False
        for C in complexes:
            H = G.subgraph(complexes[C])
            if not H.is_connected():
                return False
        return True

    @staticmethod
    def is_known_solution(solutions, new_solution):
        """
        Return True if the new_solution is already in the list of solutions.
        """
        SE = set(new_solution[1])
        for sol in solutions:
            if set(sol[1]) == SE:
                return True
        return False


    @staticmethod
    def compare_solution_sets(A, B):
        """
        Given two lists of pairs (cost, list of edges) or triples (cost, list of
        edges, time), returns True if the two lists contains the same solutions.
        """
        if len(A) != len(B):
            return False
        X = sorted(A)
        Y = sorted(B)
        while X:
            sx = set(X.pop()[1])
            sy = set(Y.pop()[1])
            if len(sx) != len(sx.intersection(sy)):
                return False
        return True

    @staticmethod
    def __clean_string__(st):
        """
        Put the string in a parsable format
        """
        # We remove the final '\n' character if any
        ch = st.replace('\n','')
        # Replace tab with space
        while ch.find('\t')!=-1:
            ch = ch.replace('\t',' ')
        # Remove double spaces
        while ch.find('  ')!=-1:
            ch = ch.replace('  ',' ')
        # Remove possible space at the end of the line
        if len(ch)>0 and ch[-1]==' ':
            ch = ch[:-1]
        # Remove possible space at the begining of the line
        if len(ch)>0 and ch[0]==' ':
            ch = ch[1:]
        return ch

    @staticmethod
    def read_complexes_from_file(filename):
        """
        Read complexes from input file assuming that the sets are given between a
        'BEGIN-OLIGOMERS' tag and a 'END-OLIGOMERS' tag.

        BEGIN-OLIGOMERS
        15               # some number indicating the number of complexe sets
        Csn1 Csn2 Csn3 Csn4 Csn6 Csn7 Csn8
        Csn1 Csn3 Csn4 Csn5 Csn6 Csn7 Csn8
        ...
        Csn4 Csn6 Csn7
        Csn3 Csn8
        END-OLIGOMERS
        """
        try:
            net_file = open(filename, 'r')
        except:
            raise ValueError('Unable to open file '+filename)

        for ch in net_file:
            if ch.startswith('BEGIN-OLIGOMERS'):
                break
        else:
            net_file.close()
            raise ValueError('No BEGIN-OLIGOMERS tag found in file '+filename)

        ch = net_file.next() # because first line contains the number of complexe sets
        complexes = {}
        cindex = 0
        for ch in net_file:
            ch = MCI_tools.__clean_string__(ch) # a line with a complexe set
            if ch.startswith('END-OLIGOMERS'):
                break
            elif ch=='': # if we have an emptyline, we continue
                continue

            # We extract the vertices from the string
            complexes[cindex] = set(ch.split())
            cindex += 1
        else:
            net_file.close()
            raise ValueError('No END-OLIGOMERS tag found in file '+filename)

        net_file.close()
        return complexes


    @staticmethod
    def __list_of_edges_to_string__(edges):
        st = ''
        for e in edges:
            st += ' ('+str(e[0])+','+str(e[1])+')'
        return st

    @staticmethod
    def pretty_print_one_sol(complexes, cost, edges, sol_number=None, trees=True):
        st = ''
        if sol_number is not None:
            st += 'OPT SOL '+str(sol_number)+'\n'
        st += 'OPT MCC-Inferrence : '+str(cost)+'\n'
        st += 'Active Links :'+MCI_tools.__list_of_edges_to_string__(edges)
        st += '\n*********************************\n'
        if trees:
            G = Graph(edges)
            for C in complexes:
                H = G.subgraph(complexes[C])
                st += 'Tree in Color Set '+str(C)+' :'+MCI_tools.__list_of_edges_to_string__(kruskal(G.subgraph(complexes[C])))+'\n'
            st += 'Global flow :'+MCI_tools.__list_of_edges_to_string__(kruskal(G))+'\n'
            st += '*********************************'
        return st

    @staticmethod
    def pretty_print_solutions(complexes, solutions, in_filename='Unnamed instance', out_filename=None, G=None, algorithm=None):
        """
        Print the results either in the standard output (default) or in the
        specified file (out_filename).
        """
        try:
            f = sys.stdout if out_filename is None else open(out_filename, 'w')
        except:
            raise ValueError('Unexpected error when opening file '+out_filename)

        if G is None:
            # By default the graph is a clique
            V = MCI_tools.get_vertices_from_complexes(complexes)
            G = graphs.CompleteGraph(len(V))
            G.relabel(perm=list(V), inplace=True)

        st = '*********************************'
        st += '\n'+in_filename+' : '+str(G.order())+' nodes, '+str(2*G.size())+' flow links, '+str(G.size())+' select links.'
        if algorithm is not None:
            st += '\nAlgorithm : '+algorithm
        f.write(st)

        for i, sol in enumerate(solutions):
            st = '\n'+MCI_tools.pretty_print_one_sol(complexes, sol[0], sol[1], sol_number=i+1, trees=True)
            if len(sol)>2:
                st += '\n'+str(sol[2])+'\n*********************************'
            f.write(st)
        f.write('\n')

        if out_filename is not None:
            f.close()


#===============================================================================
#===== MILP formulation ========================================================
#===============================================================================
class MCI_MILP_algo:

    @staticmethod
    def MCI_MILP(complexes, G=None, weight=None, max_degree=None, algorithm='flow',
                 optimality_gap=0, known_solutions=None, solver=None, verbose=False):
        """
        Mixed Integer Linear Programming formulation for the MCI problem.

        By default, we use the flow formulation to ensure connectivity of the
        complexes (i.e., the subgraph induced by a complexe must be connected). When
        the algorithm parameter starts with 'mad', we use the maximum average degree
        (mad) formulation instead of the flow formulation to ensure the connectivity
        of the complexes. We use a special complexe covering all vertices to ensure
        global connectivity of the solutions.

        This method can be used either to compute an optimal solution, or to
        enumerate all optimal solutions, or to enumerate all solutions with cost at
        most OPT+optimality_gap.

        It is possible to bound the number of incident edges per vertex using the
        max_degree parameter. This is independent of the chosen formulation (mad or
        flow).

        INPUTS:

        - complexes -- dictionary keyed by the label of the complexes. Each item is
          a subset of proteins forming a complexe.

        - G -- (default: None) undirected graph containing all potential edges. By
          default, G is the complete undirected graph without loops or multiple
          edges.

        - weight -- (default: None) dictionary associating to edge e a weigth. We
          must have weight[e]>=0. By default, a unit weight is assumed.

        - max_degree -- (default: None) integral value upper bounding the degree of
          the vertices in the solution (number of edges incident to a single
          vertex).

        - algorithm -- (default: 'flow') name of the algorithm to be executed among:

            - 'flow': returns an optimal solution using the flow formulation.

            - 'mad': returns an optimal solution using the mad formulation.

            - 'flow_all' and 'mad_all': return all optimal solutions using either
              the flow or the mad formulation.

            - 'flow_gap' and 'mad_gap': return all solutions whose cost differ by at
              most optimality_gap of the optimal one, using either the flow or the
              mad formulation.

        - optimality_gap -- (default: 0) this parameter is used only when the
          specified algorithm ends with '_gap' to return all solutions whose cost
          differ by at most optimality_gap of the optimal one.

        - known_solutions -- (default: []) computed solutions must be different from
          already known solutions.

        - solver -- (default: None) Allows for specifying the MILP solver (GLPK,
          Cplex, etc.)

        - verbose -- (default: False) display some informations when sets to True.

        OUTPUT:

        A list of triples (cost, list of edges, computation time).

        """
        tt = cputime()
        G, weight = MCI_tools.__check__entries__(complexes, G, weight, max_degree)
        known_solutions = [] if known_solutions is None else sorted(known_solutions)
        N = G.order()

        # We initialize the MILP
        if solver is None:
            mcc = MixedIntegerLinearProgram(maximization=False)
        else:
            mcc = MixedIntegerLinearProgram(maximization=False, solver=solver)
        f = mcc.new_variable(dim=1)               # flow variables
        y = mcc.new_variable(dim=1, integer=True) # binary variables per edges

        # We add one complexe containing all vertices to ensure global connectivity
        my_complexes = complexes.copy()
        my_complexes['_global_'] = set(G.vertices())

        if algorithm.startswith('mad'):
            # We use the maximum average degree (mad) formulation to ensure
            # connectivity of the induced subgraphs. With this formulation, we get a
            # spanning tree over the edges of the complexe. We then link
            # corresponding edges with global edges.
            for C in my_complexes:
                H = G.subgraph(my_complexes[C])

                # Each edge distributes a potential of 1 to its end vertices
                for u,v in H.edge_iterator(labels=None):
                    mcc.add_constraint( f[C,u,v] + f[C,v,u] == y[C,MCI_tools._e_(u,v)] )

                # The sum of the potentials collected by a vertex is less than one
                for u in H.vertex_iterator():
                    mcc.add_constraint( mcc.sum( f[C,u,v] for v in H.neighbor_iterator(u) ) <= 1 - 1.0/H.order() )

                # The spanning tree has H.order()-1 edges
                mcc.add_constraint( mcc.sum( y[C,MCI_tools._e_(u,v)] for u,v in H.edge_iterator(labels=None) ) == H.order()-1 )

                # We link the spanning tree edges with global edges
                for u,v in H.edge_iterator(labels=None):
                    mcc.add_constraint( y[C,MCI_tools._e_(u,v)] - y[MCI_tools._e_(u,v)] <= 0 )

        elif algorithm.startswith('flow'):
            # We use one flow per complexe to force connectivity of the induced
            # subgraphs
            for C in my_complexes:
                H = G.subgraph(my_complexes[C])
                source = H.random_vertex()

                for u in H.vertex_iterator():
                    # Flow conservation constraints in S
                    tmp = (-(H.order()-1)) if u==source else 1
                    mcc.add_constraint( mcc.sum( f[C,v,u]-f[C,u,v] for v in H.neighbor_iterator(u) ) ==  tmp)

                    # An edge is selected if it carries some flow
                    for v in H.neighbor_iterator(u):
                        mcc.add_constraint( f[C,u,v] - N*y[MCI_tools._e_(u,v)] <= 0 )
                        mcc.add_constraint( f[C,v,u] - N*y[MCI_tools._e_(u,v)] <= 0 )

        else:
            raise ValueError('Algorithm '+algorithm+' not yet implemented.')

        # Add constraints on the maximum degree of vertices in solutions
        if max_degree is not None:
            for u in G.vertex_iterator():
                mcc.add_constraint( mcc.sum( y[MCI_tools._e_(u,v)] for v in G.neighbor_iterator(u) ) <= max_degree )

        # Objective function
        mcc.add_constraint( mcc.sum( weight[e]*y[e] for e in G.edge_iterator(labels=None) ) - f['myobj'] <= 0)
        mcc.set_binary(y)
        mcc.set_objective(f['myobj'])

        # Add constraints to avoid finding twice the same solution
        if known_solutions:
            opt = known_solutions[0][0] # get cost of best known solution
            for sol in known_solutions:
                mcc.add_constraint( mcc.sum( y[e] for e in sol[1]) <= len(sol[1]) -1 )
        else:
            opt = +Infinity

        res = known_solutions
        optimality_gap = 0 if algorithm in ['mad', 'flow'] else optimality_gap
        while True:

            try:
                cost = mcc.solve() # add log=True to display solver informations
                yy = mcc.get_values(y)
                sol = sorted( [MCI_tools._e_(u,v) for u,v in G.edge_iterator(labels=None) if yy[MCI_tools._e_(u,v)]==1] )
                cost = sum( [weight[e]*yy[e] for e in sol] ) # The solver can make rounding errors, not Sage!
                if verbose:
                    print('Solution',len(res),' with cost',cost,':'+MCI_tools.__list_of_edges_to_string__(sol))

                if algorithm in ['mad', 'flow']:
                    res.append((cost,sol,cputime()-tt))
                    break
                else: # We want to enumerate solutions
                    if opt > cost:
                        opt = cost
                    if cost <= opt+optimality_gap:
                        res.append((cost,sol,cputime()-tt))
                        tt = cputime()
                        # We add this constraint to avoid finding twice the same solution
                        mcc.add_constraint( mcc.sum( y[e] for e in sol ) <= len(sol)-1 )
                    else:
                        break

            except MIPSolverException:
                if not res and verbose:
                    print('No solution found (infeasible problem).')
                break

        del mcc

        if ( algorithm.endswith('all') or algorithm.endswith('gap') ) and len(res)>len(known_solutions):
            # The constraint generation method we use to compute all the solutions
            # is fast, but the solver may be trapped in a branch of the search tree
            # and so some solutions cannot be found. To cope with this situation, it
            # is sometimes necessary to fully regenerate the MILP. This is done with
            # a new call to the function. This ensures that all solutions will be
            # found.
            return MCI_MILP_algo.MCI_MILP(complexes, G=G, weight=weight, max_degree=max_degree,
                            algorithm=algorithm, optimality_gap=optimality_gap,
                            known_solutions=copy(res), verbose=verbose)
        else:
            return res


    @staticmethod
    def MCI_MILP_all_with_decomposition(complexes, solver=None, verbose=True):
        """
        This function is a front-end to MCI_MILP that speeds up the computation of
        all optimal solutions if some vertices are in all complexes.


        EXAMPLES:

        Assuming we have a file 'blop.txt' containing::

            BEGIN-OLIGOMERS
            3
            a b
            a b d e
            a b d e g h
            END-OLIGOMERS

            sage: complexes = read_complexes_from_file('blop.txt')
            sage: complexes
            {0: set(['a', 'b']),
             1: set(['a', 'b', 'e', 'd']),
             2: set(['a', 'b', 'e', 'd', 'g', 'h'])}

            sage: R1 = MCI_MILP_all_with_decomposition(complexes, verbose=False)
            sage: len(R1)
            192
            sage: R2 = MCI_MILP(complexes, algorithm='flow_all', verbose=False)
            sage: len(R1)==len(R2)
            True
            sage: compare_solution_sets(R1,R2)
            True

        Using a hard real instance::

            sage: complexes = read_complexes_from_file('../data/taverner_hernandez_carolinson_ACS_2008_msms_mcci.txt')
            sage: res = MCI_MILP_all_with_decomposition(complexes, verbose=True)
            Identical vertices: ['Dis3', 'Mtr3', 'Rrp41', 'Rrp42', 'Rrp45']
            125 and 3 blocks for building solutions.
            Current count: 546875 solutions and 0 rejected.
            3 and 1296 blocks for building solutions.
            Current count: 546875 solutions and 263538 rejected.
            546875 solutions have been constructed, and 263538 have been rejected.
            0 duplicated solutions.
            Final number of solutions: 546875

        """
        V = MCI_tools.get_vertices_from_complexes(complexes)
        if len(V)==2: # We have a unique solution
            u,v = V
            return [ (1, [MCI_tools._e_(u,v)]) ]

        # We search for the subset of vertices that are in all sets of complexes
        Sidem = V.copy()
        for C in complexes:
            Sidem = Sidem&complexes[C]

        if len(Sidem)<2 or len(Sidem)>len(V)-2:
            # The method is useless for this set of complexes
            return MCI_MILP(complexes, algorithm='flow_all', solver=solver, verbose=False)
        elif verbose:
            print('Identical vertices:',sorted(list(Sidem)))

        # We construct the 2 distincts sets
        comp = {}
        comp['A'] = {0: Sidem}
        comp['B'] = {}
        for C in complexes:
            comp['B'][C] = complexes[C]-Sidem
            if not comp['B'][C]:
                del comp['B'][C]

        i = 0
        j = 0
        res = []
        opt = +Infinity
        new_vertex = 'O_o  '+str(Sidem)  # a unique identifier
        for A,B in Permutations(['A','B']):

            # We compute all the solutions of comp[A]
            VA = MCI_tools.get_vertices_from_complexes(comp[A])
            res_A = MCI_MILP_algo.MCI_MILP_all_with_decomposition(comp[A], solver=solver, verbose=verbose)
            # We compute all the solutions between the vertices of comp[B] plus a
            # vertex replacing comp[A]
            comp_tmp = comp[B].copy()
            for C in comp_tmp:
                comp_tmp[C].add(new_vertex)
            res_B = MCI_MILP_algo.MCI_MILP_all_with_decomposition(comp_tmp, solver=solver, verbose=verbose)
            if verbose:
                print(len(res_A),'and',len(res_B),'blocks for building solutions.')

            # We combine the solutions
            for sol in res_B:
                # For all solutions in res_B, we build the graph, store the
                # neighbors of 'O_o' and remove that vertex from the graph
                G = Graph()
                G.add_edges(sol[1])
                NO = G.neighbors(new_vertex)
                G.delete_vertex(new_vertex)
                E = G.edges(labels=None)

                # For all possible manner of connecting the edges between 'O_o' and
                # vertices of comp[B] to vertices of comp[A]
                Z = list(VA)*len(NO)
                for l in Arrangements(Z,len(NO)):
                    # We take a copy of G and add edges between vertices in comp[A]
                    # and vertices in comp[B]
                    H = E+[MCI_tools._e_(u,v) for u,v in zip(l,NO)]

                    # For all spanning tree over the vertices of VA, we add
                    # corresponding edges to the solution
                    for sola in res_A:
                        new_sol = H+sola[1]
                        new_sol = (len(new_sol), sorted(new_sol))
                        # We know by construction that the solution is valid and that it
                        # has not been seen earlier
                        if MCI_tools.is_valid_solution(complexes,new_sol,V) and new_sol[0]<=opt:
                            opt = new_sol[0]
                            res.append(new_sol)
                            i += 1
                        else:
                            j += 1
            if verbose:
                print('Current count:',i,'solutions and',j,'rejected.')

        if verbose:
            print(i,'solutions have been constructed, and',j,'have been rejected.')

        # It remains to remove possibly duplicated solutions
        res = sorted(res)
        if len(res)>1:
            res2 = res[:1]
            for sol in res:
                if sol != res2[-1]:
                    res2.append(sol)
            if verbose:
                print(len(res)-len(res2),'duplicated solutions.')
            res = res2

        # It is possible to double check with the MILP formulation if we are missing
        # solutions, but the computation time will be huge (days) and cplex requires
        # a lot of memory.
        # res = MCI_MILP(complexes, algorithm='flow_all', known_solutions=res, verbose=True)

        if verbose:
            print('Final number of solutions:',len(res))
        return res






#===============================================================================
#===== Greedy algorithm ========================================================
#===============================================================================
'''
def MCI_Greedy(complexes, G=None, verbose=False):
    """
    Greedy algorithm for the MCI problem.

    The implementation uses a priority queue (heapdict) for the edges and
    Union-Find data structures (DisjointSet) per complexe.

    INPUTS:

    - complexes -- dictionary keyed by the label of the complexes. Each item is
      a subset of proteins forming a complexe.

    - G -- (default: None) undirected graph containing all potential edges. By
      default, G is the complete undirected graph without loops or multiple
      edges.

    - verbose -- (default: False) display some informations when sets to True.

    OUTPUT:

    A triple (cost, list of edges, computation time).

    """
    tt = cputime()
    G,_ = MCI_tools.__check__entries__(complexes, G=G)

    # We add one complexe containing all vertices to ensure global connectivity
    complexes['_global_'] = set(G.vertices())

    # We associate to each vertex the set of complexes it belongs to
    set_of_complexes = MCI_tools.get_dict_of_complexes_per_vertex(complexes)

    # We initialize the priority queue
    Q = heapdict()
    for u,v in G.edge_iterator(labels=None):
        # We use minus to get decreasing ordering
        Q[u,v] = -len( set_of_complexes[u].intersection(set_of_complexes[v]) )

    # We initialize the Union-Find data structure for each complexe
    UF = {}
    for C in complexes:
        UF[C] = DisjointSet(complexes[C])

    # We now greedily select edges until all complexes get connected
    sol = []
    while any(UF[C].number_of_subsets()>1 for C in complexes):

        # Get best candidate edge
        e,_ = Q.popitem()
        u,v = e
        sol.append(e)

        # Merge components and update the cost of edges
        for C in set_of_complexes[u]&set_of_complexes[v]:
            if not UF[C].find(u)==UF[C].find(v):
                # We get connected components containing u and v
                tmp = UF[C].root_to_elements_dict()
                KCu = tmp[UF[C].find(u)]
                KCv = tmp[UF[C].find(v)]

                # We now update the cost of edges
                for i,j in CartesianProduct(KCu,KCv):
                    i,j = (i,j) if i<j else (j,i)
                    if (i,j)!=(u,v):
                        Q[i,j] = Q[i,j]+1

                # We finally perform the union
                UF[C].union(u,v)

    del complexes['_global_']

    return len(sol),sol,cputime()-tt

'''

#===============================================================================
#===== Examples ================================================================
#===============================================================================

def exp_MILP(input_filename, output_filename=None, verbose=True):
    print("exp_MILP")
    complexes = MCI_tools.read_complexes_from_file(input_filename)
    #res_Greedy = MCI_Greedy(complexes, verbose=verbose)
    #MCI_tools.pretty_print_solutions(complexes, [res_Greedy], input_filename, out_filename=None if output_filename is None else output_filename+'-Greedy', algorithm='Greedy')
    res_MILP = MCI_MILP_algo.MCI_MILP(complexes, algorithm='flow_all',verbose=verbose)
    MCI_tools.pretty_print_solutions(complexes, res_MILP, input_filename, out_filename=output_filename, algorithm='MILP Flow')




#===============================================================================
#===============================================================================
#===============================================================================
#exp_MILP("../../demos/data/sharon_plos_biology_2006_combo_mcci.txt")
#exp_MILP("../../demos/data/taverner_hernandez_carolinson_ACS_2008_combo_mcci.txt")
#exp_MILP("../../demos/data/zhou_carolinson_PNAS_2008_solvation_mcci.txt")
