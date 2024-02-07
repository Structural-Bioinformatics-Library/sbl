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
			echo "python3 ${SBL_DIR}/Applications/Spectrus/scripts/sbl-spectrus-run.py --mode DM --pdb-fpath pdb_tmp/${PDB}.pdb --load-chains ${CH} --stiffness-cov 10 --sse --output-dir tmp-results-${ii}-${PDB}${CH}"
			python3 ${SBL_DIR}/Applications/Spectrus/scripts/sbl-spectrus-run.py --mode DM --pdb-fpath pdb_tmp/${PDB}.pdb --load-chains ${CH} --stiffness-cov 10 --sse --output-dir tmp-results-${ii}-${PDB}${CH}
			echo "python3 ${SBL_DIR}/Applications/Spectrus/scripts/sbl-spectrus-postprocessing.py -r tmp-results-${ii}-${PDB}${CH}"
			python3 ${SBL_DIR}/Applications/Spectrus/scripts/sbl-spectrus-postprocessing.py -r tmp-results-${ii}-${PDB}${CH}
			PREFILE=tmp-results-${ii}-${PDB}${CH}/dfam-${PDB}-${CH}-k0.txt
			FILESPP=tmp-results-${ii}-${PDB}${CH}/spectrus-clustering-${PDB}-${CH}-k0.txt
			awk 'BEGIN{print "#cluster"}{print}' ${PREFILE} > tmp-results-${ii}-${PDB}${CH}/tmp.txt
			paste tmp-results-${ii}-${PDB}${CH}/spectrus-clustering-${PDB}-?-k2.txt tmp-results-${ii}-${PDB}${CH}/tmp.txt | awk '{print $1, $3}' > ${FILESPP}
			#fi
			#python3 ${SBL_DIR}/Applications/Spectrus/prod/sblprod-extract-domains.py ${FILESPP} pdb_tmp/${PDB}.pdb ${CH} tmp-dfamily
			VOI=`python3 ${SBL_DIR}/Applications/Spectrus/prod/sblprod-extract-domains.py ${FILESPP} pdb_tmp/${PDB}.pdb ${CH} tmp-dfamily 2>/dev/null | grep Metaclusters_VoI | awk '{print $2}'`
			ECOD_CLUSTERS=`wc -l sbl-d-family-matching__clust2_meta_clusters.txt | awk '{print $1}'`
			SP_CLUSTERS=`wc -l sbl-d-family-matching__clust1_meta_clusters.txt | awk '{print $1}'`
			METACLUSTERS=`awk '{a[$2]=1}END{n=0; for (i in a) n++; print n}' sbl-d-family-matching__clust1_meta_clusters.txt`
			echo VoI ${ii} ${ECOD_CLUSTERS} ${SP_CLUSTERS} ${METACLUSTERS} ${VOI}
			rm -rf tmp-dfamily
		fi
	fi
done 2>&1 | grep VoI
