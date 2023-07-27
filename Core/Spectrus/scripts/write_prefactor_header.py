#!python3
import sys
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

file_pattern = """
#include <SBL/CSB/const_look_up_table.hpp>
typedef Const_look_up_table prefactor;
const std::vector<unsigned> prefactor::M_ik_to_k_map = {{1}};
const std::vector<unsigned> prefactor::M_inbp_to_nbp_map = {{2}};
const std::vector<std::vector<double>> prefactor::M_table = 
{{3}};
"""

def main(prefacto_file,output_file):
    df = pd.read_csv(prefacto_file)

    df = df.pivot(columns="nb_points",index="k",values = "score")
    M_ik_to_map = "{" + ",".join(str(i) for i in df.index) + "}"
    M_inbp_to_nbp_map = "{" + ",".join(str(i) for i in df.columns) + "}"
    M_table = "{" + ",\n".join("{" + ", ".join(str(j) for j in seq) + "}" for _,seq in df.iterrows()) + "}"
    print(M_table)
    print(M_ik_to_map)
    print(M_inbp_to_nbp_map) 
    print(df)
    with open(output_file,"w") as f:
        f.write(file_pattern.replace("{{1}}",M_ik_to_map).replace("{{2}}",M_inbp_to_nbp_map).replace("{{3}}",M_table))





if __name__=="__main__":
    if len(sys.argv) == 3:
        prefacto_file = sys.argv[1]
        out_file = sys.argv[2]
    else :
        prefacto_file = "../data/prefactors.csv"
        out_file = "../include/SBL/CSB/prefactor.hpp"

    main(prefacto_file,out_file)
