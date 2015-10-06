#!/usr/bin/python
__author__ = 'alheriti'

##\sbl_add_program_to_Applications{sbl-ddbc-step-2-clustering.py, Short helper, Density_difference_based_clustering}

import os


if __name__ == "__main__":
    
    from optparse import OptionParser

    def check_options(options):

        if (not options.points_filename or not options.weights_filename) and not options.nng_filename:
            return (False, "You should provide a file with the points and a file with the weights, or a XML file with the NNG.")

        if options.points_filename and options.weights_filename and options.nng_filename:
            return (False, "You should provide either a file with the points and a file with the weights, either a XML file with the NNG.")

        if not options.nng_filename and not options.num_neighbors:
            return (False, "You should provide a number of neighbors for computing the NNG.")

        if options.num_neighbors and int(options.num_neighbors) <= 0:
            return (False, "Number of neighbors should be strictely positive.")

        if options.nng_filename and options.perturb_weights:
            return (False, "Cannot perturb weights when the NNG is loaded from a file.")

        if options.persistence and float(options.persistence) < 0:
            return (False, "rho cannot be negative.")

        if options.sublevelset and float(options.sublevelset) < 0:
            return (False, "delta max cannot be negative.")

        return (True, "No error message")
   
    def get_command_line(options):

        cmd = options.executable_path

        if options.points_filename and options.weights_filename:
            cmd += " --points-file %s --heights-file %s" % (options.points_filename, options.weights_filename)
        else:
            cmd += " --nng-file %s" % options.nng_filename

        if options.perturb_weights:
            cmd += " --perturb-heights"

        if options.num_neighbors:
            cmd += " --num-neighbors %s" % options.num_neighbors

        if options.persistence:
            cmd += " --persistence-threshold %s" % options.persistence

        if options.sublevelset:
            cmd += " --sublevelset-threshold -%s" % options.sublevelset

        if options.output_directory:
            cmd += " -d %s" % options.output_directory

        if options.output_prefix:
            cmd += " -o %s" % options.output_prefix

        if options.verbose:
            cmd += " -v"
            
        cmd += " --no-popup"

        return cmd

    parser = OptionParser()
    parser.add_option('-e', '--executable-path', dest='executable_path', help='Path to the executable (default is Morse analyzer with Euclidean distance)', default="sbl-Morse-theory-based-analyzer-nng-euclid.exe")
    parser.add_option('-p', '--points', dest='points_filename', help='File listing points', default=None)
    parser.add_option('-w', '--weights', dest='weights_filename', help='File listing weights over the input points', default=None)
    parser.add_option('-P', '--Perturb-weights', dest='perturb_weights', action = "store_true", help='Perturb the weights such that each weight is unique and their order is preserved')
    
    parser.add_option('-N', '--NNG', dest='nng_filename', help='XML file representing the nearest neighbors graph', default=None)
    parser.add_option('-n', '--num-neighbors', dest='num_neighbors', help='number of neighbors when building the Nearest Neighbors Graph', default=None)

    parser.add_option('-o', '--output-prefix', dest='output_prefix', help='Prefix to add to all output files', default=None)
    parser.add_option('-d', '--directory', dest='output_directory', help='Directory for the output files (default is working directory)', default=None)
    
    parser.add_option('-v', '--verbose', dest='verbose', action="store_true", help='Verbose mode')
    parser.add_option('--rho', dest='persistence', help='Persistence threshold to apply (default: no persistence)', default=None)
    parser.add_option('--deltamax', dest='sublevelset', help='Sublevelset threshold to apply (default: no sublevelset)', default=None)

    (options, args) = parser.parse_args()

    valid_options, error_message = check_options(options)

    if not valid_options:
        exit(error_message)
    
    os.system(get_command_line(options))


