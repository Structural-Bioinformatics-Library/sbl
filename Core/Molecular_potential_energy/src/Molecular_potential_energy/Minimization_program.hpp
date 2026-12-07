// The program sbl-minimize-potential-energy: minimizes the potential energy of a protein read from a PDB file, for an all-atom
// force field (SBL::CSB::T_Force_field_Amber or T_Force_field_CHARMM), with the L-BFGS of LBFGSpp.
//
// The energy and its analytic gradient are computed in the same visits (energy(Cs, Ss, gradients)). The
// minimization stops when the RMS of the gradient is below --rms-gradient, or after --max-evaluations evaluations
// of the energy. When the line search fails (steric clashes, numerical precision), L-BFGS restarts from the best
// conformation, its history cleared, until a restart no longer lowers the energy.
//
// Prints, during the minimization, every --print-every evaluations: the energy, the RMS of the gradient, and the
// lowest energy so far. Prints the energy of each term before and after the minimization (see Energy_program.hpp), the number of
// evaluations, the RMS of the gradient before and after, and the RMSD (without superposition) of the minimized
// conformation to the initial one. Writes:
// - PREFIX-trace.txt: one line per evaluation of the energy: its number (from 0), the energy, the RMS of the
//   gradient, the lowest energy so far (in kcal/mol and kcal/mol/A);
// - PREFIX-minimized.pdb: the atoms of the PDB file with the minimized coordinates;
// - with --trajectory-every k: PREFIX-trajectory.pdb, one MODEL every k evaluations (the best conformation so far,
//   when it changed), then the minimized one.

#ifndef MINIMIZATION_PROGRAM_HPP
#define MINIMIZATION_PROGRAM_HPP

#include <cmath>
#include <fstream>
#include <limits>
#include <stdexcept>

#include <Eigen/Core>
#include <LBFGS.h>

#include <cstdio>

#include "Energy_program.hpp"

struct Minimization_options {
    Energy_program_options load; // structure, parameters, non-bonded thresholds, verbose
    std::string force_field;
    unsigned max_evaluations = 10000;
    double rms_gradient = 0.1;
    std::string output_prefix = "minimization";
    unsigned trajectory_every = 0;
    unsigned print_every = 1;
};

inline Minimization_options parse_minimization_command_line(int argc, char *argv[]) {
    namespace po = boost::program_options;
    Minimization_options options;
    bool help = false;
    std::vector<double> thresholds;

    po::options_description description("Options");
    description.add_options()("help,h", po::bool_switch(&help), "Print this help message");
    description.add_options()("structure,s", po::value<std::string>(&options.load.structure_fn), "PDB file of the protein, with the hydrogens of the force field (see sbl-pdb-fix-atomic-completeness.py)");
    description.add_options()("ff", po::value<std::string>(&options.force_field), "Force field: amber or charmm");
    description.add_options()("parameters,p", po::value<std::string>(&options.load.ff_parameters_fn), "XML file of the force field parameters (amber-ff14sb.xml, amber-ff19sb.xml, charmm36.xml)");
    add_thresholds_option(description, thresholds);
    description.add_options()("rms-gradient", po::value<double>(&options.rms_gradient)->default_value(0.1, "0.1"), "Stops when the RMS of the gradient is below this value, in kcal/mol/A");
    description.add_options()("max-evaluations", po::value<unsigned>(&options.max_evaluations)->default_value(10000), "Maximum number of evaluations of the energy");
    description.add_options()("output-prefix,o", po::value<std::string>(&options.output_prefix)->default_value("minimization"), "Prefix of the output files");
    description.add_options()("trajectory-every", po::value<unsigned>(&options.trajectory_every), "Also writes PREFIX-trajectory.pdb, one model every k evaluations (default 0: no trajectory)");
    description.add_options()("print-every", po::value<unsigned>(&options.print_every)->default_value(1), "Prints the energy every k evaluations, during the minimization (0: never)");
    description.add_options()("verbose,v", po::bool_switch(&options.load.verbose), "Verbose mode");

    po::variables_map vm;
    po::store(po::parse_command_line(argc, argv, description), vm);
    po::notify(vm);
    set_thresholds(thresholds, options.load);

    const bool missing = options.load.structure_fn.empty() || options.load.ff_parameters_fn.empty() || options.force_field.empty();
    if (help || missing) {
        (help ? std::cout : std::cerr) << "usage: " << argv[0] << " -s protein.pdb --ff amber|charmm -p parameters.xml [options]" << std::endl
                                       << description << std::endl;
        std::exit(help ? EXIT_SUCCESS : EXIT_FAILURE);
    }
    return options;
}

// The function minimized by L-BFGS: the energy and its gradient at the coordinates x, in one evaluation. Keeps
// the trace of the evaluations, and the best conformation
template <class ForceField>
class Minimized_energy {
public:
    typedef typename ForceField::Conformation Conformation;
    typedef typename ForceField::Covalent_structure Covalent_structure;
    typedef typename ForceField::Unit_system_traits Unit_system_traits;

    struct Evaluation {
        double energy, rms_gradient, best_energy;
    };

    // Thrown when the maximum number of evaluations is reached
    struct Evaluation_limit {};

    // Every trajectory_every evaluations (0: never), the best conformation so far is kept as a frame, when it
    // changed; every print_every evaluations (0: never), the evaluation is printed
    Minimized_energy(const typename ForceField::Molecular_potential_energy &energy, const std::vector<Covalent_structure> &Ss,
                     unsigned max_evaluations, unsigned trajectory_every, unsigned print_every)
        : m_energy(energy), m_Ss(Ss), m_Cs(1), m_max_evaluations(max_evaluations), m_trajectory_every(trajectory_every),
          m_print_every(print_every) {}

    double operator()(const Eigen::VectorXd &x, Eigen::VectorXd &grad) {
        if (m_evaluations.size() >= m_max_evaluations)
            throw Evaluation_limit();
        m_Cs[0].assign(x.data(), x.data() + x.size());
        typename ForceField::Molar_energy_gradients gradients;
        const double energy = Unit_system_traits::value(m_energy(m_Cs, m_Ss, gradients));
        for (Eigen::Index j = 0; j < x.size(); j++)
            grad[j] = Unit_system_traits::value(gradients[0][j]);
        // A non-finite energy (atoms on top of each other) makes the line search shorten its step
        const double value = std::isfinite(energy) ? energy : std::numeric_limits<double>::infinity();
        if (value < best_energy()) {
            m_best_x = x;
            m_best_rms_gradient = rms(grad);
            m_best_changed = true;
        }
        m_evaluations.push_back({value, rms(grad), std::min(value, best_energy())});
        if (m_print_every > 0 && (m_evaluations.size() - 1) % m_print_every == 0) {
            const Evaluation &e = m_evaluations.back();
            std::cout << "evaluation " << m_evaluations.size() - 1 << " energy " << e.energy << " rms_gradient " << e.rms_gradient
                      << " best_energy " << e.best_energy << std::endl;
        }
        if (m_trajectory_every > 0 && m_evaluations.size() % m_trajectory_every == 0 && m_best_changed) {
            m_frames.push_back(m_best_x);
            m_best_changed = false;
        }
        return value;
    }

    static double rms(const Eigen::VectorXd &v) { return v.size() == 0 ? 0. : v.norm() / std::sqrt(double(v.size())); }

    double best_energy() const { return m_evaluations.empty() ? std::numeric_limits<double>::infinity() : m_evaluations.back().best_energy; }
    double best_rms_gradient() const { return m_best_rms_gradient; }
    const Eigen::VectorXd &best_x() const { return m_best_x; }
    const std::vector<Evaluation> &evaluations() const { return m_evaluations; }
    const std::vector<Eigen::VectorXd> &frames() const { return m_frames; }

private:
    const typename ForceField::Molecular_potential_energy &m_energy;
    const std::vector<Covalent_structure> &m_Ss;
    std::vector<Conformation> m_Cs;
    unsigned m_max_evaluations, m_trajectory_every, m_print_every;
    std::vector<Evaluation> m_evaluations;
    Eigen::VectorXd m_best_x;
    double m_best_rms_gradient = 0;
    bool m_best_changed = false;
    std::vector<Eigen::VectorXd> m_frames;
};

// The ATOM line of the atom at xyz. Not SBL::PDB::get_atom_pdb_format: the atom names of less than 4 characters
// start at column 14 (" H1 ", not "  H1"), and there is no charge
template <class Atom>
std::string pdb_atom_line(const Atom &atom, const double xyz[3]) {
    const std::string &name = atom.atom_name();
    const std::string padded_name = name.size() < 4 ? " " + name : name;
    char line[96];
    std::snprintf(line, sizeof(line), "%-6s%5d %-4s%c%3s %c%4d%c   %8.3f%8.3f%8.3f%6.2f%6.2f          %2s", atom.is_hetatm() ? "HETATM" : "ATOM",
                  int(atom.atom_serial_number()) % 100000, padded_name.c_str(), atom.alternate_location(), atom.residue_name().c_str(),
                  atom.chain_identifier(), int(atom.residue_sequence_number()), atom.insertion_code(), xyz[0], xyz[1], xyz[2], atom.occupancy(),
                  atom.temperature_factor(), atom.element().c_str());
    return line;
}

// The header records of the PDB file: its lines before the first ATOM, HETATM or MODEL record. They keep the
// SSBOND records, without which the reloaded structure would lose its disulfide bonds
inline std::string pdb_header(const std::string &file_name) {
    std::ifstream in(file_name);
    std::string header, line;
    while (std::getline(in, line) && line.rfind("ATOM", 0) != 0 && line.rfind("HETATM", 0) != 0 && line.rfind("MODEL", 0) != 0)
        header += line + "\n";
    return header;
}

// Writes the atoms of the model with the coordinates x, in the order of the conformations (that of
// Conformation_loader), with a TER record at the end of each chain, as one MODEL if model > 0
template <class Model>
void write_pdb_model(std::ostream &out, Model &model, const Eigen::VectorXd &x, unsigned model_number) {
    if (model_number > 0)
        out << "MODEL     " << std::setw(4) << model_number << std::endl;
    Eigen::Index i = 0;
    for (auto it = model.atoms_begin(); it != model.atoms_end(); i += 3) {
        const double xyz[3] = {x[i], x[i + 1], x[i + 2]};
        out << pdb_atom_line(*it, xyz) << std::endl;
        const char chain = it->chain_identifier();
        if (++it == model.atoms_end() || it->chain_identifier() != chain)
            out << "TER" << std::endl;
    }
    if (model_number > 0)
        out << "ENDMDL" << std::endl;
}

template <class ForceField>
int run_minimization(const Minimization_options &options) {
    typedef typename ForceField::Conformation Conformation;
    typedef Minimized_energy<ForceField> Energy_function;

    Energy_program_system<ForceField> system;
    if (!load_system(options.load, system))
        return EXIT_FAILURE;
    if (system.conformations.size() > 1)
        std::cout << "The PDB file has " << system.conformations.size() << " models: the first one is minimized" << std::endl;
    auto &molecular_system = *system.conformation_loader.get_molecular_system_loader().get_molecular_systems()[0];
    auto &model = molecular_system.models().begin()->second;

    const typename ForceField::Molecular_potential_energy energy = make_program_energy<ForceField>(options.load);
    const Conformation &C0 = system.conformations[0];
    const Eigen::VectorXd x0 = Eigen::Map<const Eigen::VectorXd>(C0.data(), C0.size());
    const unsigned n_coordinates = C0.size();

    std::cout << std::fixed << std::setprecision(6);
    std::cout << "force_field " << options.force_field << std::endl;
    std::cout << "n_particles " << system.n_particles << std::endl;
    std::cout << "initial" << std::endl;
    print_energy_terms<ForceField>(energy, std::vector<Conformation>(1, C0), system.Ss);

    // L-BFGS: stops on the RMS of the gradient (the norm of the gradient over sqrt(3 n)), not on the energy
    LBFGSpp::LBFGSParam<double> parameters;
    parameters.epsilon = options.rms_gradient * std::sqrt(double(n_coordinates));
    //parameters.epsilon_rel = 0;
    parameters.past = 0;
    parameters.max_iterations = 0;
    LBFGSpp::LBFGSSolver<double> solver(parameters);

    Energy_function f(energy, system.Ss, options.max_evaluations, options.trajectory_every, options.print_every);
    Eigen::VectorXd x = x0;
    double fx = 0;
    std::string status;
    unsigned restarts = 0;
    double best_before_run = std::numeric_limits<double>::infinity();
    while (true) {
        try {
            solver.minimize(f, x, fx);
            status = "converged";
            break;
        } catch (const typename Energy_function::Evaluation_limit &) {
            status = "maximum number of evaluations reached";
            break;
        } catch (const std::exception &e) {
            if (options.load.verbose)
                std::cout << "line search failed after " << f.evaluations().size() << " evaluations (" << e.what() << ")" << std::endl;
            // Restarts from the best conformation, unless the last run did not lower the energy
            if (!(f.best_energy() < best_before_run)) {
                status = std::string("line search failed: ") + e.what();
                break;
            }
            best_before_run = f.best_energy();
            x = f.best_x();
            restarts++;
        }
    }
    const Eigen::VectorXd &x_min = f.best_x();

    const Conformation C_min(x_min.data(), x_min.data() + x_min.size());
    std::cout << "final" << std::endl;
    print_energy_terms<ForceField>(energy, std::vector<Conformation>(1, C_min), system.Ss);
    std::cout << "status " << status << std::endl;
    std::cout << "n_evaluations " << f.evaluations().size() << std::endl;
    std::cout << "n_restarts " << restarts << std::endl;
    std::cout << "rms_gradient_initial " << f.evaluations().front().rms_gradient << std::endl;
    std::cout << "rms_gradient_final " << f.best_rms_gradient() << std::endl;
    std::cout << "rmsd_to_initial " << Energy_function::rms(x_min - x0) * std::sqrt(3.) << std::endl;

    // The outputs
    const std::string trace_fn = options.output_prefix + "-trace.txt", pdb_fn = options.output_prefix + "-minimized.pdb";
    std::ofstream trace(trace_fn);
    trace << "# evaluation energy rms_gradient best_energy" << std::endl << std::setprecision(6) << std::fixed;
    for (std::size_t k = 0; k < f.evaluations().size(); k++) {
        const typename Energy_function::Evaluation &e = f.evaluations()[k];
        trace << k << " " << e.energy << " " << e.rms_gradient << " " << e.best_energy << std::endl;
    }
    const std::string header = pdb_header(options.load.structure_fn);
    std::ofstream pdb(pdb_fn);
    pdb << header;
    write_pdb_model(pdb, model, x_min, 0);
    pdb << "END" << std::endl;
    std::cout << "written " << trace_fn << " " << pdb_fn;

    if (options.trajectory_every > 0) {
        // The initial conformation, the frames, then the minimized conformation
        const std::string trajectory_fn = options.output_prefix + "-trajectory.pdb";
        std::ofstream trajectory(trajectory_fn);
        trajectory << header;
        unsigned model_number = 1;
        write_pdb_model(trajectory, model, x0, model_number++);
        for (const Eigen::VectorXd &frame : f.frames())
            write_pdb_model(trajectory, model, frame, model_number++);
        write_pdb_model(trajectory, model, x_min, model_number++);
        trajectory << "END" << std::endl;
        std::cout << " " << trajectory_fn;
    }
    std::cout << std::endl;
    return status.rfind("line search failed", 0) == 0 && f.best_energy() >= f.evaluations().front().energy ? EXIT_FAILURE : EXIT_SUCCESS;
}

#endif // MINIMIZATION_PROGRAM_HPP
