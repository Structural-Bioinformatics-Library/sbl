print_tmp_mdp () {
    echo "integrator               = md
nsteps                   = 0
continuation             = yes
cutoff-scheme            = Verlet
" > tmp.mdp
}
if [ "$#" -eq 1 ]; then
    echo "Generating MDP file"
    print_tmp_mdp
    export box_size=10
else
    if [ "$#" -eq 2 ]; then
	export box_size=$2
	echo "Generating MDP file"
	print_tmp_mdp
    else
	if [ "$#" -eq 3 ]; then
	    cp $3 tmp.mdp
	    export box_size=$2
	else
	    echo "Illegal number of parameters"
	    echo "Requires at least a PDB file"
	    echo "Optionnaly requires a box size as second argument (default is 10)"
	    echo "Optionnaly requires a .mdp file as third argument"
	fi
    fi
fi

#make gromacs topology file
gmx pdb2gmx -f $1 -o tmp.gro -ignh
#larger simulation box 
gmx editconf -f tmp.gro -box $box_size -o tmp_new.gro 2> tmp.err
#generate binary input simulation file
gmx grompp -f tmp.mdp -c tmp_new.gro -o tmp.tpr 2> tmp.err
#run the simulation
gmx mdrun -s tmp.tpr -rerun tmp_new.gro 2> tmp.err
#read energy
gmx energy -dp
#cleaning directory
rm -rf topol.top posre.itp tmp.gro tmp_new.gro mdout.mdp tmp.tpr ener.edr md.log energy.xvg tmp.mdp tmp.err
unset box_size
