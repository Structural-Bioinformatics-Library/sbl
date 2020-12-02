#! /usr/bin/bash
restart=0.3

plot ()
{
	cd plot

	date +"%T"
	echo "Preparing visual results..."

	cp ../marmote/output/* input/

	cd ..
}

marmote ()
{
	cd marmote
	
	date +"%T"
	echo "Setting up directories..."

	if [[ $(ls -l output/ | grep -vc total) -ne 0 ]]; then
		rm output/*
	fi

	for i in ../cpp/output/markov_chain_restart/* ; 
	do
		cp $i input/markov_chain_restart/
		printf "."
	done
	cp ../cpp/output/source_idx.txt 	input/
	cp ../cpp/output/target_idx.txt		input/
	cp ../cpp/output/markov_chain.mcl	input/
	echo "done"

	date +"%T"
	echo "Getting stationary distributions..."

	./markov_chain_distributions | grep Status

	cd ../

}

generate ()
{
	date +"%T"
	echo "Loading files..."

	cp input/* cpp/input/

	cd cpp/

	./blind.exe -r $restart

	cd ..
}

all ()
{
	generate

	marmote

	plot
}

clean ()
{
	date +"%T"
	echo "Cleaning files directories..."

	cd cpp/

	rm input/*
	rm output/*
	rm output/markov_chain_restart/*

	cd ..

	cd marmote

	rm input/*
	rm input/markov_chain_restart/*
	rm output/*

	cd ../

	cd plot/

	rm input/*
	rm output/*

	cd ..
}

help()
{
	echo "Options List:"
	echo "f, full (default)     Runs the entire program"
	echo "h, help               Displays this help"
	echo "c, clean              Clean the temporary files"
	echo "g, generate           Generates the Markovian chains"
	echo "s, stationary-dist    Calculates the stationary distributions"
	echo "r [n], restart [n]    Sets the restart parameter n=[0,1["
	echo "m, make               Compile everything from Makefile"
}

run ()
{
	restart_bit=0

	for i in $@
	do
		if [[ restart_bit -ne 0 ]]; then
			restart=$i
			restart_bit=0

		elif [ $i = "f" ] || [ $i = "full" ]; then
			clean
			all
			date +"%T"
		
		elif [ $i = "h" ] || [ $i = "help" ] || [ $i = "-h" ] || [ $i = "--help" ]; then
			help

		elif [ $i = "c" ] || [ $i = "clean" ]; then
			clean
			date +"%T"

		elif [ $i = "g" ] || [ $i = "generate" ]; then
			generate
			date +"%T"

		elif [ $i = "s" ] || [ $i = "stationary-dist" ]; then
			marmote
			date +"%T"

		elif [ $i = "r" ] || [ $i = "restart" ]; then
			restart_bit=1
		
		elif [ $i = "m" ] || [ $i = "make" ]; then
			make
			cd marmote
			make LOCAL=true MARMOTEDIR=/run/netsop/u/home-sam/home/gsalessa/projects/proj-research/MARMOTE/marmotecore
			cd ..
		fi
	done
}

if [[ -z $@ ]]; then
	all
else
	run $@
fi
