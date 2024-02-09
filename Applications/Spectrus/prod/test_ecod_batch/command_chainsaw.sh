ECOD_FN=$1
export ECOD_DB=${SBL_DIR}/Applications/Spectrus/prod/ecod.latest.domains.txt
export PATH=${PATH}:${SBL_DIR_INSTALL}/Applications/Spectrus/src/Spectrus:${SBL_DIR_INSTALL}/Core/D_family_matching/src/D_family_matching/

mkdir pdb_tmp
N=$(wc ${ECOD_FN} | awk '{print $1}')
for ((i=1;i<=N;i++))
do
	CH=`awk -v i=$i 'BEGIN{FS="\t"} NR==i{print $6}' ${ECOD_FN}`
	if [[ "$CH" =~ [A-Za-z0-9] ]]
	then
		PDB=`awk -v i=$i 'BEGIN{FS="\t"} NR==i{print $5}' ${ECOD_FN}`
		if [[ ! -s pdb_tmp/${PDB}.pdb ]]
		then
			wget https://files.rcsb.org/download/${PDB^^}.pdb -O pdb_tmp/${PDB}.pdb
		fi
		ii=`printf "%05d" $i`
		nmdl=`grep ATOM pdb_tmp/${PDB}.pdb | grep MODEL | wc | awk '{print $1}'`
		if [[ "$nmdl" == "0" ]]
		then 
			#if [[ -d tmp-results-${ii}-${PDB}${CH} && ! -f tmp-results-${ii}-${PDB}${CH}/${PDB}${CH}.tsv ]]
			#then
			#	awk -v ch=${CH} 'substr($0,1,4)=="ATOM"&&substr($0, 22,1)==ch' pdb_tmp/${PDB}.pdb > pdb_tmp/${PDB}${CH}.pdb
			#	python3 ${CHAINSAW_DIR}/get_predictions.py --structure_file pdb_tmp/${PDB}${CH}.pdb --output tmp-results-${ii}-${PDB}${CH}/${PDB}${CH}.tsv --use_first_chain
			#fi
			FILECS=`python3 ${SBL_DIR}/Applications/Spectrus/prod/chainsaw-txt.py tmp-results-${ii}-${PDB}${CH}/ pdb_tmp/${PDB}${CH}.pdb ${CH} tmp-results-${ii}-${PDB}${CH}/${PDB}${CH}.tsv | grep DUMPED | awk '{print $3}'`
			VOI=`python3 ${SBL_DIR}/Applications/Spectrus/prod/sblprod-extract-domains.py ${FILECS} pdb_tmp/${PDB}.pdb ${CH} tmp-dfamily 2>/dev/null | grep Metaclusters_VoI | awk '{print $2}'`
			#python3 ${SBL_DIR}/Applications/Spectrus/prod/sblprod-extract-domains.py ${FILECS} pdb_tmp/${PDB}.pdb ${CH} tmp-dfamily 
			ECOD_CLUSTERS=`wc -l sbl-d-family-matching__clust2_meta_clusters.txt | awk '{print $1}'`
		        CS_CLUSTERS=`wc -l sbl-d-family-matching__clust1_meta_clusters.txt | awk '{print $1}'`
                        METACLUSTERS=`awk '{a[$2]=1}END{n=0; for (i in a) n++; print n}' sbl-d-family-matching__clust1_meta_clusters.txt`	
			echo VoI ${ii} ${ECOD_CLUSTERS} ${CS_CLUSTERS} ${METACLUSTERS} ${VOI} 
                        rm -rf tmp-dfamily
		fi
	fi
done 2>&1 | grep VoI
