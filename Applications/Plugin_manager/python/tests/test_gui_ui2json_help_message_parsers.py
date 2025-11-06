import os
import sys
import pytest

# Ensure the package root (Applications/Plugin_manager/python) is on sys.path
THIS_DIR = os.path.dirname(__file__)
PKG_ROOT = os.path.abspath(os.path.join(THIS_DIR, os.pardir))
if PKG_ROOT not in sys.path:
    sys.path.insert(0, PKG_ROOT)

from SBL.gui_ui2json_help_message_parsers import _HelpMessageParser


HELP_TEXT_PY = """
usage: sbl-alphafold-dbrun.py [-h] [-pm PM] [-d IDIRS [IDIRS ...]] [-D IDIR] [--odir ODIR] [-f [FNAMES ...]]
                              [--filter FILTERED_STRUCTURES] [--BFR B_FACTOR_RANGE [B_FACTOR_RANGE ...]] [-r [RADII ...]] [-a ACTION]
                              [--nm-N N] [--nm-mode NM_MODE] [--nm-val-range NM_RANGE] [--pval-N-range PVAL_N_RANGE [PVAL_N_RANGE ...]]
                              [--pval-alpha PVAL_ALPHA] [--quant QUANTILES [QUANTILES ...]] [-v] [--view]

My parser

options:
  -h, --help            show this help message and exit
  -pm PM, --parallel-mode PM
                        Parallel mode: map, imap, map_async (default: map)
  -d IDIRS [IDIRS ...], --idirs IDIRS [IDIRS ...]
                        input directory with input PDB/mmcif files (default: [])
  -D IDIR, --Idir IDIR  Directory of directories (default: None)
  --odir ODIR           Output directory (default: None)
  -f [FNAMES ...], --fnames [FNAMES ...]
                        List of PDB fnames (default: [])
  --filter FILTERED_STRUCTURES
                        List of PDB fnames used to restrain a directory (default: None)
  --BFR B_FACTOR_RANGE [B_FACTOR_RANGE ...]
                        B factor range to select a.a. in the structure. NB: pLDDT stored in the B factor column. (default: None)
  -r [RADII ...], --radii [RADII ...]
                        Radii for UF based persistence analysis (default: [10])
  -a ACTION, --action ACTION
                        Modes offered: filtrations pLDDT/plddt null pval(-table) cluster (default: filtrations)
  --nm-N N              Number of nodes N for the null model (default: 100)
  --nm-mode NM_MODE     Null model predefined types: flat twins stairs (default: flat)
  --nm-val-range NM_RANGE
                        Range of values sampled uniformly to define the null model (default: 100)
  --pval-N-range PVAL_N_RANGE [PVAL_N_RANGE ...]
                        Range of values for which the B values of the test statistic are computed (default: None)
  --pval-alpha PVAL_ALPHA
                        pvalue alpha level (default: 0.05)
  --quant QUANTILES [QUANTILES ...]
                        Quantiles (default: [0.25, 0.75])
  -v                    Verbose (default: False)
  --view                View per model (default: False)
"""


@pytest.fixture
def py_flags():
    header, flags = _HelpMessageParser.parse_help_message_py(HELP_TEXT_PY)
    return flags


def _get_default(flags, flag):
    for entry in flags:
        if flag in entry.get("flags", []):
            return entry.get("default")
    raise AssertionError(f"Flag not found: {flag}\nFlags seen: {flags}")


def test_defaults_extracted_py(py_flags):
    assert _get_default(py_flags, "--parallel-mode") == "map"
    assert _get_default(py_flags, "--idirs") == "[]"
    assert _get_default(py_flags, "--Idir") == "None"
    assert _get_default(py_flags, "--odir") == "None"
    assert _get_default(py_flags, "--fnames") == "[]"
    assert _get_default(py_flags, "--filter") == "None"
    assert _get_default(py_flags, "--BFR") == "None"
    assert _get_default(py_flags, "--radii") == "[10]"
    assert _get_default(py_flags, "--action") == "filtrations"
    assert _get_default(py_flags, "--nm-N") == "100"
    assert _get_default(py_flags, "--nm-mode") == "flat"
    assert _get_default(py_flags, "--nm-val-range") == "100"
    assert _get_default(py_flags, "--pval-N-range") == "None"
    assert _get_default(py_flags, "--pval-alpha") == "0.05"
    assert _get_default(py_flags, "--quant") == "[0.25, 0.75]"
    assert _get_default(py_flags, "-v") == "False"
    assert _get_default(py_flags, "--view") == "False"


# --- CXX text test --- #

HELP_TEXT_CXX = """
Space_filling_model_surface_volume is an application to compute the surface area and volumes of molecules,
at atomic or coarse grain resolution. The algorithms used certify that the true results are within the reported intervals.
This program takes as input a PDB file.
Copyright Inria / Algorithms - Biology - Structure, 2025.
Version: 2.1.0.

General Options:
  -h [ --help ]                         Print this help message.
  -c [ --config-file ] arg              Read options from a configuration file 
                                        after those in command line.
  -w [ --workflow ]                     Print the workflow of the application 
                                        without any run.
  -v [ --verbose ] [=arg(=3)] (=0)      Dumps high level statistics:
                                        -- 0 (default) : no output gets printed
                                        on the console.
                                        -- 1 (run level): the program prints 
                                        intermediate statistics on the tasks 
                                        performed.
                                        -- 2 (final statistics): the program 
                                        prints the final statistics.
                                        -- 3 (all, implicit behavior if -v is 
                                        used): run level + final statistics.
  -l [ --log ]                          Redirects the standard output into a 
                                        log file (except for the help and the 
                                        workflow). It sets the verbose level to
                                        final statistics, unless the verbose 
                                        level is specified separately.
  -C [ --colored-log ]                  Color the log (red for module and 
                                        loader names, green for statistics, 
                                        blue for report).
  -d [ --directory-output ] arg (=.)    Output directory containing the output 
                                        files (default is current).
  -o [ --output-prefix ] [=arg(=IMPLICIT)]
                                        Prefix to add to all output file names.
  -u [ --uid ]                          Add a unique identifier to file 
                                        prefixes based on local time.
  --module-uid                          Add a unique identifier to file 
                                        prefixes for each reported module.
  -r [ --report-at-end ]                Make all reports at the end rather than
                                        at each step.
  --report-options                      Creates a XML file listing the value of
                                        all options used for this run.
  --quiet-collection                    If set, collections of modules do not 
                                        print any statistics during and after 
                                        the run.

Optional Modules:
  --sampler                             Run the boundary sampler

Particle Annotator:
  --annotated-names arg                 Annotated names file name
  --group-radii arg                     Group radii file name
  --radius-water arg (=1.4)             Radius of the water probe for SAS model
                                        (default is 1.4).
  --annotations-file arg                Dynamic annotations file name

PDB loader:
  -f [ --filename ] arg                 PDB file path.
  --water                               Load water molecules (default is 
                                        false).
  --hetatoms                            Load hetero-atoms (default is false).
  --hydrogens                           Load hydrogens (default is false).
  -a [ --alternate ] arg                Alternate coordinates: alternative to 
                                        be used (default is : first found is 
                                        used).
  -p [ --occupancy-policy ] arg         Selection policy for atoms with no 
                                        alternate location and occupancy not 
                                        equal to 1.
                                        Allowed values are:
                                         -p 1 (all) 
                                         -p 2 (forbidden)
                                         -p 3 (none)
                                         -p 4 (max, default)
                                         -p 5 (min)
                                        
  -B [ --B-factor-limit ] arg           Threshold for temperature factors 
                                        (default max value is 80).
  --load-chains arg                     Subsets of chains to be loaded, one 
                                        subset for each file. (format: 
                                        A,B,C,...)
  --load-models arg                     Subset of models to be loaded, one 
                                        subset for each file. (format: 
                                        1,2,3,...)
  --pdb-checker arg                     Checks if the PDB is coherent. Allowed 
                                        values are:
                                         0 (no check, default) 
                                         1 (warning)
                                         2 (error)

Alpha-complex:
  --alpha arg (=0)                      alpha value for the alpha-complex

Union of Balls Boundary:
  --boundary-viewer arg (=none)         Viewer for the boundary (vmd or pymol 
                                        or none)

Sampling:
  --sampling-epsilon arg (=1)           Maximal distance between two nearest 
                                        points of the sampling
  --sampling-viewer arg (=none)         Viewer for the sampling (vmd or pymol 
                                        or none)

Surface Area and Volume:
  --exact                               Areas and Volumes are computed with an 
                                        exact representation of the objects 
                                        over a 3D sphere
  --interval                            Areas and Volumes are reported as 
                                        intervals
  --precision arg (=5)                  Number of decimals for the output areas
                                        and volumes
  --restrictions-area                   If reported, results include also the 
                                        area of the restrictions
  --volume-viewer arg (=none)           Viewer for the volume (vmd or pymol or 
                                        none)
"""


@pytest.fixture
def cxx_flags():
    header, flags = _HelpMessageParser.parse_help_message(HELP_TEXT_CXX)
    return flags


def test_defaults_extracted_cxx(cxx_flags):
    assert _get_default(cxx_flags, "--directory-output") == "."
    assert _get_default(cxx_flags, "--radius-water") == "1.4"
    assert _get_default(cxx_flags, "--alpha") == "0"
    assert _get_default(cxx_flags, "--boundary-viewer") == "none"
    assert _get_default(cxx_flags, "--sampling-epsilon") == "1"
    assert _get_default(cxx_flags, "--sampling-viewer") == "none"
    assert _get_default(cxx_flags, "--precision") == "5"
    assert _get_default(cxx_flags, "--volume-viewer") == "none"
