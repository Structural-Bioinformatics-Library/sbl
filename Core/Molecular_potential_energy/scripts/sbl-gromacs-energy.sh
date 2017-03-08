if [ "$#" -eq 1 ]; then
    echo "Generating MDP file"
    echo "integrator               = md
dt                       = 0.002
nsteps                   = 0
nstlog                   = 5000
nstenergy                = 1

continuation             = yes
constraints              = all-bonds
constraint-algorithm     = lincs
lincs_iter               = 2

cutoff-scheme            = Verlet

coulombtype              = PME
rcoulomb                 = 1.0

vdwtype                  = Cut-off
rvdw                     = 1.0
DispCorr                 = EnerPres
" > tmp.mdp
    export box_size=50
else
    if [ "$#" -eq 2 ]; then
	export box_size=$2
	echo "Generating MDP file"
	echo "integrator               = md
dt                       = 0.002
nsteps                   = 0
nstlog                   = 5000
nstenergy                = 1

continuation             = yes
constraints              = all-bonds
constraint-algorithm     = lincs
lincs_iter               = 2

cutoff-scheme            = Verlet

coulombtype              = PME
rcoulomb                 = 1.0

vdwtype                  = Cut-off
rvdw                     = 1.0
DispCorr                 = EnerPres
" > tmp.mdp
    else
	if [ "$#" -eq 3 ]; then
	    cp $3 tmp.mdp
	    export box_size=$2
	else
	    echo "Illegal number of parameters"
	    echo "Requires at least a PDB file"
	    echo "Optionnaly requires a box size as second argument (default is 50)"
	    echo "Optionnaly requires a .mdp file as third argument"
	fi
    fi
fi

#make gromacs topology file
gmx pdb2gmx -f $1 -o tmp.gro
#larger simulation box 
gmx editconf -f tmp.gro -box $box_size -o tmp_new.gro
#generate binary input simulation file
gmx grompp -f tmp.mdp -c tmp_new.gro -o tmp.tpr
#run the simulation
gmx mdrun -s tmp.tpr -rerun tmp_new.gro
#read energy
gmx energy
#cleaning directory
rm -rf topol.top posre.itp tmp.gro tmp_new.gro mdout.mdp tmp.tpr ener.edr md.log energy.xvg tmp.mdp
unset box_size
