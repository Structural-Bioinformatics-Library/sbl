pdb=$1
ch=$2
ecod_path=$3
grep ${pdb} ${ecod_path} | awk -v ch=${ch} '$6==ch{printf "%s ", $7}END{print ""}'
