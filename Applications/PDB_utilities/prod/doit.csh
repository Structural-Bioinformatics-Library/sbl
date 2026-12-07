
# $afdb : directory containing the species' directory
# $afp  : directory / git for the paper

#### Directories
#i################################################################################

# all
set dir_list = (budding-yeast /user/fcazals/home/mols-archives/AFDB/HSapiens/HSapiens-gen-arity--rect7x7x13x13.pngcandida dictyostelium droso ecoli jannaschii  arabidopsis  maize fission-yeast mouse nematode plasmodium-falciparum  rice soybean human rat zebrafish)

#set dir_list = ( budding-yeast candida dictyostelium droso ecoli jannaschii  arabidopsis maize fission-yeast human)
#set dir_list = ( mouse nematode plasmodium-falciparum rice soybean rat zebrafish)

## sorted list
# ['AThaliana', 'CAlbicans', 'CElegans', 'DDiscoideum', 'DMelanogaster', 'DRerio', 'EColi', 'GMax_soybean', 'HPylori', 'HSapiens', 'MJannaschii', 'MMusculus', 'MTuberculosis', 'OryzaSativa_rice', 'PAeruginosa', 'PFalciparum', 'RattusNorvegicus', 'SAureus', 'SCerevisiae', 'SPombe_yeast', 'ZeaMays']


set dir_list1 = (DRerio DDiscoideum CElegans AThaliana   CAlbicans)
set dir_list2 = (SAureus MTuberculosis PFalciparum HPylori PAeruginosa)
set dir_list3 = (HSapiens DMelanogaster EColi GMax  MJannaschii)
set dir_list4 = (MMusculus OryzaSativa RattusNorvegicus SCerevisiae SPombe ZeaMays)

set dir_list = ($dir_list1 $dir_list2 $dir_list3 $dir_list4)
#set dir_list = (OryzaSativa  GMax SPombe)
# DRerio DDiscoideum CElegans AThaliana  CAlbicans)
#set dir_list = (EColi)
#set dir_list = (EColi HSapiens PAeruginosa  PFalciparum)
if ($#dir_list>0) then
	foreach dir ($dir_list)
		echo $afdb/$dir

		sbl-alphafold-dbrun.py -d $afdb/$dir -a aacount
		cp /tmp/$dir-aacount.png $afp/$dir-gen-arity

		#sbl-alphafold-dbrun.py -d $afdb/$dir -a arity
		#cp -r $afdb/$dir/$dir-gen-arity $afp

		#sbl-alphafold-dbrun.py -d $afdb/$dir -a plddt
		#cp -r $afdb/$dir/$dir-gen-pLDDT $afp

		#sbl-alphafold-dbquery.py -f $afdb/$dir/$dir-gen-arity/$dir-arity.csv --query 7 7 13 13
		#cp $AFDB/$dir/$dir-gen-arity--rect7x7x13x13.png $afp/$dir
	end
endif



#find $afdb -name "*arity*csv" -exec zip $afp/../csv/arity-all.zip {} +
#scp $afp/../csv/arity-all.zip srv-abs.inria.fr:/tmp

#### Individual files: whole directory
#i################################################################################
set dir_list = ($afdb/"folds" $afdb/"tests")
set dir_list = ()
if ($#dir_list>0) then
	foreach dir ($dir_list)
		foreach pdb ( $dir/*.pdb )
			echo $pdb
			sbl-alphafold-db.py -f $pdb -a arity
		end
		cp $dir/perfile-gen-arity/* $afp/perfile-gen-arity
	end
endif

#### Individual files: specific
#i################################################################################
## specific files
set list_files = ( $AFDB/"tests/droso-AF-Q9VQS4-F1-model_v4.pdb" )
set list_files = ()
if ($#list_files>0) then
    foreach pdb ( $list_files )
	    echo $pdb
	    sbl-alphafold-db.py -f $pdb -a arity -v
    end
    cp $AFDB/tests/perfile-gen-arity/* $afp/perfile-gen-arity
endif
