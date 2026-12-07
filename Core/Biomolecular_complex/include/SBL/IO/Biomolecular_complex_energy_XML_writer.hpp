// Copyright (c) 2008-2026 Inria Sophia Antipolis - Méditerranée (France).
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
// Author(s)     : Nelson Feyeux
// Contact       : sbl-contact@inria.fr
//
//
#pragma once

/** \file Biomolecular_complex_energy_XML_writer.hpp
    \brief Writes the potential energy of a biomolecular complex in an XML file: the total, each molecule and each pair
    of molecules, term by term.
    \author Nelson Feyeux
    \details
    <b>Namespace</b>: SBL::IO\n
*/

#include <filesystem>
#include <fstream>
#include <iomanip>
#include <ostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace SBL::IO {

    /**
       \sbl_add_package_main_class{Biomolecular_complex,T_Biomolecular_complex_energy_XML_writer,
       Writes the potential energy of a biomolecular complex in an XML file\, term by term,
       \tparam BiomolecularComplex A model of SBL::CSB::T_Biomolecular_complex\, with a force field
       }

       \details The file, in kcal/mol:
       \code
       <potential_energy complex="1vfb.pdb" force_field="amber14-all.xml" unit="kcal/mol" lennard_jones_threshold="0" coulomb_threshold="0">
         <total>
           <energy>...</energy>
           <bonds>...</bonds>
           ...
         </total>
         <molecule index="0" file="0" chains="AB">
           <energy>...</energy>
           <bonds>...</bonds>
           ...
         </molecule>
         <pair molecules="0 1">
           <energy>...</energy>
           <lennard_jones>...</lennard_jones>
           <coulomb>...</coulomb>
         </pair>
       </potential_energy>
       \endcode
       The terms are those of the force field, in its order (T_Biomolecular_complex::energy_terms), one element each,
       after the energy of the element, the sum of its terms; the total is the sum of the molecules and of the pairs.
       The values are the texts of the elements, so that the XPath queries of PALSE reach them, e.g.
       molecule[@chains='AB']/coulomb (a value in an attribute after a filter, as term[@name='bonds'][@energy], is
       not read by PALSE).

       The file name is prefix-potential-energy-<molecules>.xml, the molecules given by their chains and separated
       by '-' (e.g. 1vfb-potential-energy-AB-C.xml). The default prefix is the name of the file of the complex
       without directory and extension, or those of its files joined by '_' (receptor_ligand).
    */
    template <class BiomolecularComplex>
    class T_Biomolecular_complex_energy_XML_writer {
    public:
        typedef BiomolecularComplex Biomolecular_complex;
        typedef typename Biomolecular_complex::Energy_terms Energy_terms;

        //! The default prefix: the stems of the files of the complex, joined by '_' (the name of a complex of several
        //! files is that of its files, joined by " + ": see T_Biomolecular_complex_loader)
        static std::string get_default_prefix(const Biomolecular_complex &complex) {
            const std::string &name = complex.get_name();
            const std::string separator = " + ";
            std::string prefix;
            for (std::size_t begin = 0;;) {
                const std::size_t end = name.find(separator, begin);
                if (!prefix.empty())
                    prefix += "_";
                prefix += std::filesystem::path(name.substr(begin, end - begin)).stem().string();
                if (end == std::string::npos)
                    break;
                begin = end + separator.size();
            }
            return prefix;
        }

        //! The molecules, by their chains, separated by '-': e.g. AB-C
        static std::string get_molecules_suffix(const Biomolecular_complex &complex) {
            std::string suffix;
            for (const auto &molecule : complex.get_molecules()) {
                if (!suffix.empty())
                    suffix += "-";
                suffix += chains(molecule);
            }
            return suffix;
        }

        //! The file name: prefix-potential-energy-<molecules>.xml, with the default prefix if prefix is empty
        static std::string get_file_name(const Biomolecular_complex &complex, const std::string &prefix = "") {
            return (prefix.empty() ? get_default_prefix(complex) : prefix) + "-potential-energy-" + get_molecules_suffix(complex) + ".xml";
        }

        //! Writes the energies of the complex, in its conformation. force_field: the parameters file, written as is
        static void write(const Biomolecular_complex &complex, std::ostream &out, const std::string &force_field = "") {
            out << std::setprecision(12);
            out << "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n";
            out << "<potential_energy complex=\"" << escape(complex.get_name()) << "\"";
            if (!force_field.empty())
                out << " force_field=\"" << escape(force_field) << "\"";
            out << " unit=\"kcal/mol\" lennard_jones_threshold=\"" << complex.get_lennard_jones_threshold() << "\" coulomb_threshold=\""
                << complex.get_coulomb_threshold() << "\">\n";

            write_terms(out, "total", "", complex.energy_terms());
            const std::size_t n = complex.get_molecules().size();
            for (std::size_t i = 0; i < n; i++) {
                const auto &molecule = complex.get_molecules()[i];
                write_terms(out, "molecule",
                            " index=\"" + std::to_string(i) + "\" file=\"" + std::to_string(molecule.get_file()) + "\" chains=\"" + escape(chains(molecule)) + "\"",
                            complex.intra_molecular_energy_terms(i));
            }
            for (std::size_t i = 0; i < n; i++)
                for (std::size_t j = i + 1; j < n; j++)
                    write_terms(out, "pair", " molecules=\"" + std::to_string(i) + " " + std::to_string(j) + "\"", complex.inter_molecular_energy_terms(i, j));
            out << "</potential_energy>\n";
        }

        //! Writes the energies in directory/get_file_name(complex, prefix), creating the directory if needed; returns
        //! the path of the file
        static std::string write(const Biomolecular_complex &complex, const std::string &directory, const std::string &prefix, const std::string &force_field) {
            const std::filesystem::path dir = directory.empty() ? std::filesystem::path(".") : std::filesystem::path(directory);
            std::filesystem::create_directories(dir);
            const std::string path = (dir / get_file_name(complex, prefix)).string();
            std::ofstream out(path);
            if (!out)
                throw std::runtime_error("T_Biomolecular_complex_energy_XML_writer: cannot open " + path);
            write(complex, out, force_field);
            if (!out)
                throw std::runtime_error("T_Biomolecular_complex_energy_XML_writer: cannot write " + path);
            return path;
        }

    private:
        template <class Molecule>
        static std::string chains(const Molecule &molecule) {
            return std::string(molecule.get_chains().begin(), molecule.get_chains().end());
        }

        // An element with its attributes, its energy (the sum of its terms) and one element per term
        static void write_terms(std::ostream &out, const std::string &element, const std::string &attributes, const Energy_terms &terms) {
            double energy = 0;
            for (const auto &term : terms)
                energy += term.second;
            out << "  <" << element << attributes << ">\n";
            out << "    <energy>" << energy << "</energy>\n";
            for (const auto &term : terms)
                out << "    <" << term.first << ">" << term.second << "</" << term.first << ">\n";
            out << "  </" << element << ">\n";
        }

        static std::string escape(const std::string &s) {
            std::string escaped;
            for (char c : s)
                switch (c) {
                case '&': escaped += "&amp;"; break;
                case '<': escaped += "&lt;"; break;
                case '>': escaped += "&gt;"; break;
                case '"': escaped += "&quot;"; break;
                case '\'': escaped += "&apos;"; break;
                default: escaped += c;
                }
            return escaped;
        }
    }; // end class T_Biomolecular_complex_energy_XML_writer

} // end namespace SBL::IO
