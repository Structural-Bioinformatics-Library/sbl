// Copyright (c) 2008-2018 Inria Sophia Antipolis - Méditerranée (France).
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
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Edoardo Sarti  <edoardo.sarti@inria.fr>
//                 Jules Herrmann <jules.herrmann@inria.fr>
//
//

#ifndef _SBL_SPECTRUS_NO_ENM_HPP_
#define _SBL_SPECTRUS_NO_ENM_HPP_

#include <iostream>
#include <boost/program_options.hpp>
#include <cmath>

#include <SBL/CSB/Spectrus.hpp>

template <class SpectrusTraitsClass, class Multiple_sequence_alignment>
class T_Spectrus_no_enm : public T_Spectrus<SpectrusTraitsClass>
{

private:
    typedef T_Spectrus<SpectrusTraitsClass> Spectrus;
    typedef typename Spectrus::Polypeptide_chain_representation Polypeptide_chain_representation;
    typedef typename Spectrus::Atom Atom;
    typedef typename Spectrus::Matrix_fluctuations Matrix_fluctuations;
    typedef typename Spectrus::Spectral_clust Spectral_clust;
    typedef typename Spectrus::Matrix_generic Matrix_generic;
    typedef Eigen::Matrix<unsigned, Eigen::Dynamic, Eigen::Dynamic> Matrix_int;
    typedef SBL::CSB::T_Point_xyz_with_atom<Atom> Point_xyz_with_atom;

    // member variable
    std::vector<Polypeptide_chain_representation& > &m_pcr_vec;
    Multiple_sequence_alignment &m_msa;

public:
    T_Spectrus_no_enm(
        std::vector<Polypeptide_chain_representation &> &pcr_vec,
        Multiple_sequence_alignment &msa) : Spectrus(), m_pcr_vec(pcr_vec), m_msa(msa) {}

    void doit_all();

    void compute_fluctuation_matrix(Matrix_fluctuations &);
};

template <class SpectrusTraitsClass, class Multiple_sequence_alignment>
void T_Spectrus_no_enm<SpectrusTraitsClass, Multiple_sequence_alignment>::doit_all()
{
    const Matrix_fluctuations matrix_fluctuations;
    compute_fluctuation_matrix(matrix_fluctuations);

    // Step 3: similarity matrix from fluctuations
    compute_similarity_matrix(matrix_fluctuations);
    std::cout << "End compute_similarity_matrix" << std::endl;

    // Step 4: spectral clustering
    compute_graph(Spectrus::m_laplacian);
    Spectral_clust sc(Spectrus::m_g);
    sc.preprocess();
    std::vector<double> scores;
    for (unsigned k = 2; k < 21; k++)
    {
        sc.k_means(k);
    }
}

template <class SpectrusTraitsClass, class Multiple_sequence_alignment>
void T_Spectrus_no_enm<SpectrusTraitsClass, Multiple_sequence_alignment>
::compute_fluctuation_matrix(Matrix_fluctuations &matrix_fluctuations)
{
    unsigned dim = m_msa.get_length_sequences();
    Matrix_generic sum = Matrix_generic::Zero(dim, dim);
    Matrix_generic sum_squared = Matrix_generic::Zero(dim, dim);
    Matrix_int nb_observation = Matrix_int::Zero(dim, dim);

    for (Polypeptide_chain_representation &pcr : m_pcr_vec)
    {

        std::vector<Point_xyz_with_atom> C_alphas;
        std::map<int, unsigned> Resid_to_serial;

        C_alphas.reserve(pcr.get_number_of_residues()); // set the capacity ... not the size !
        unsigned counter = 0;
        for (typename Polypeptide_chain_representation::Calpha_const_iterator it = pcr.calphas_begin(); it != pcr.calphas_end(); it++)
        {
            // Coordinates and pointer to the atom
            Point_xyz_with_atom p(pcr.get_x(*it), pcr.get_y(*it), pcr.get_z(*it), &(*it));
            C_alphas.push_back(p);
            Resid_to_serial.insert({p.get_atom()->residue_sequence_number(), counter});
            counter++;
        }

        unsigned seq_id = m_msa.get_seq_index_from_name(pcr.get_name()) // doesn't work need to figure out something

        assert(C_alphas.capacity() == C_alphas.size());
        assert(C_alphas.size() == msa.get_sequence_length(seq_id));

        for (unsigned i = 0; i < m_msa.get_length_sequences(); ++i)
        {
            for (unsigned j = i; j < m_msa.get_length_sequences(); ++j)
            {
                if (m_msa.unit_exist(seq_id, i) && m_msa.unit_exist(seq_id, j))
                {
                    const Atom* atom_i = C_alphas[m_msa.alignment_index_to_sequence_index(i)].get_atom();
                    const Atom* atom_j = C_alphas[m_msa.alignment_index_to_sequence_index(j)].get_atom();

                    double distance = CGAL::squared_distance(pcr.get_coordinates(*atom_i), pcr.get_coordinates(*atom_j));

                    ++nb_observation(i,j);
                    sum(i,j) += distance;
                    sum_squared(i,j) += distance * distance;

                }
            }
        }
    }
    for (unsigned i = 0; i < m_msa.get_length_sequences(); ++i)
    {
        for (unsigned j = i; j < m_msa.get_length_sequences(); ++j)
        {
            double fluctuation = std::sqrt(sum_squared(i,j)/nb_observation(i,j) - (sum(i,j)*sum(i,j)) / (nb_observation(i,j)*nb_observation(i,j)));
            matrix_fluctuations(i,j) = fluctuation;
            matrix_fluctuations(j,i) = fluctuation;
        }
    }

}


#endif
