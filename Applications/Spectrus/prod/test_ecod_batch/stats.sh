# VoI of BEST
grep BEST VoI_results.txt | awk 'NF==6{s+=$5; s2+=$5*$5; n+=1}END{print "VoI of BEST:", s/n, "+/-", (s/n)**2 - s2/(n**2)}'
awk 'NF==3{s+=$3; s2+=$3*$3; n+=1}END{print "VoI Chainsaw:", s/n, "+/-", (s/n)**2 - s2/(n**2)}' VoI_results_chainsaw.txt
awk '$1=="VoI"&&NF==6{s+=$6; s2+=$6*$6; n+=1}END{print "VoI SPECTRUS++ postprocessing:", s/n, "+/-", (s/n)**2 - s2/(n**2)}' VoI_results_postprocessing.txt
awk '$1=="VoI"&&NF==6{s[$5/$3]+=$6; s2[$5/$3]+=$6*$6; n[$5/$3]+=1}END{for (i in s) {print "VoI SPECTRUS++ postprocessing:", i, s[i]/n[i], "+/-", (s[i]/n[i])**2 - s2[i]/(n[i]**2)}}' VoI_results_postprocessing.txt | sort
awk '$1=="VoI"&&NF==6{s[$3-$5]+=$6; s2[$3-$5]+=$6*$6; n[$3-$5]+=1}END{for (i in s) {print "VoI SPECTRUS++ postprocessing:", i, s[i]/n[i], "+/-", (s[i]/n[i])**2 - s2[i]/(n[i]**2)}}' VoI_results_postprocessing.txt | sort -nk4


# How frequently min_VoI is BEST
#awk 'BEGIN{old=""} NF==5||(NF==4&&$NF!="BEST"){if ($2 in a) {if (a[$2] > $4) {a[$2]=$4; if (NF==5) {best=1} else {best=0} }} else {if (old) {print a[old],best}; a[$2]=$4; best=0}; old=$2}' VoI_results.txt | awk '{if ($2==1) {b+=1}; n+=1}END{print "min_VoI is BEST:", b/n, "(" b, "times out of", n ")"}'
