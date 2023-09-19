#! /usr/bin/python3


import argparse

from sblprod-spectrus-stiffness-matrix import Spectrus_exp_stiffness_matrix, Spectrus_exp_stiffness_matrix_options

experiments = {
        "stiffness_matrix_1" :
        Spectrus_exp_stiffness_matrix(Spectrus_exp_stiffness_matrix_options().parse_args(
            ["--processes","20","--h-bond-stiff-max","150","--nb-h-bond-stiff-step","30","--cov-stiff-max","150","--nb-cov-stiff-step","30","--experiment_output","exp_stiffness_matrix"]
        )),
        "stiffness_matrix_2" :
        Spectrus_exp_stiffness_matrix(Spectrus_exp_stiffness_matrix_options().parse_args(
            ["--processes","20","--h-bond-stiff-max","50","--nb-h-bond-stiff-step","30","--cov-stiff-max","30","--nb-cov-stiff-step","30","--experiment_output","exp_stiffness_matrix_zoom"]
        ))
}

if __name__=="__main__":
    
    parser = argparse.ArgumentParser(description='Spectrus Experiments library')
    parser.add_argument(
        'exp', metavar='N', type=str, nargs='*',
        choices=list(experiments.keys()),
        help='list of experiment name')
    parser.add_argument('-a', dest='all', action='store_true',help='run all experiments')
    options = parser.parse_args()
    if options.all :
        for exp in experiments:
            exp.run()
    else :
        for exp_name in options.exp:
            if exp_name not in experiments :
                print("experiment unknomn")
                exit()
            experiments[exp_name].run()
