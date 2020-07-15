#!/usr/bin/python


# Options
##================================================================================


parser = OptionParser()
# Specfile containing directory
#parser.add_option("-s", "--sdir", dest="sdir", metavar="FILE", help="Directory containing specfiles") #TODO put default as sdir == idir

# Input directory
parser.add_option("-d", "--idir", dest="idir", metavar="FILE", help="Directory containing pdbs")

# Executable directory
parser.add_option("-e", "--edir", dest="edir", metavar="FILE", help="Directory containing Molecular_distances_flexible executables")

# Executable algorithme
parser.add_option("-x", "--exe", dest="exe", metavar="FILE", help="Choice between kpax or apurva") #TODO default value

# Input info file
parser.add_option("-i", "--inf", dest="inf", metavar="FILE", help="CSV file containing information about input pdb files (pdb;Protein;chains)")

(options, args) = parser.parse_args()

step1_options = Cradle_step1_options(options.idir, options.edir, options.csv_file_info)
step1 = Cradle_step1(step1_options)
step1.run()
