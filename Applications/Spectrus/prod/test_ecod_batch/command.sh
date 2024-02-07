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
			#if [[ ! -d tmp-results-${ii}-${PDB}${CH} ]]
			#then	
			#	$SBL_DIR_INSTALL/Applications/Spectrus/src/Spectrus/sbl-spectrus.exe --mode DM -f pdb_tmp/${PDB}.pdb --load-chains ${CH} -r tmp-results-${ii}-${PDB}${CH} --stiffness-cov 10 
			#fi
			BESTK=`awk 'BEGIN{FS=",";M=0} NR>1{if ($4>M){M=$4; K=$1; sc=$4}} END {print K}' tmp-results-${ii}-${PDB}${CH}/scores-best.csv`
			FILESPP=tmp-results-${ii}-${PDB}${CH}/spectrus-clustering-${PDB}-?-k${BESTK}.txt
			for k in `seq 2 10`
			do
				if [[ $k == $BESTK ]]
				then
					BK="BEST"
				else
					BK=""
				fi

				FILESPP=tmp-results-${ii}-${PDB}${CH}/spectrus-clustering-${PDB}-?-k${k}.txt
				#echo python3 ${SBL_DIR}/Applications/Spectrus/prod/sblprod-extract-domains.py ${FILESPP} pdb_tmp/${PDB}.pdb ${CH} tmp-dfamily
				#VOI=`python3 ${SBL_DIR}/Applications/Spectrus/prod/sblprod-extract-domains.py ${FILESPP} pdb_tmp/${PDB}.pdb ${CH} tmp-dfamily 2>/dev/null | grep VoI -A2 | tail -n1`
				VOI=`python3 ${SBL_DIR}/Applications/Spectrus/prod/sblprod-extract-domains.py ${FILESPP} pdb_tmp/${PDB}.pdb ${CH} tmp-dfamily 2>/dev/null | grep Metaclusters_VoI | awk '{print $2}'`
				ECOD_CLUSTERS=`wc -l sbl-d-family-matching__clust2_meta_clusters.txt | awk '{print $1}'`
				echo VoI ${ii} ${ECOD_CLUSTERS} ${k} ${VOI} $BK
				rm -rf tmp-dfamily
			done
		fi
	fi
done #2>&1 | grep VoI
