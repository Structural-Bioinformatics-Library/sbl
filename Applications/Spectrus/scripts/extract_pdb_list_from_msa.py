#!python3
import sys

def main():
    pdb_dir_path = "/home/jules/Documents/stage-INRIA/clustering-encompass-data/encompassDATAFiles_v2/database/structures/chains/"

    input_file = sys.argv[1]
    output_file = sys.argv[2]

    with open(input_file,'r') as input:
        lines = input.readlines()
    
    pathes = []
    for line in lines:
        if line[0] == ">":
            pathes.append(pdb_dir_path+line[1:-1]+".pdb "+line.split("_")[1][:-1])
    
    with open(output_file,"w") as output:
        output.write("\n".join(pathes))

if __name__=="__main__":
    main()