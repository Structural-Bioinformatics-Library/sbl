
#sbl-spectrus-run.py -f 1l96.pdb -c A --d0 4 > haha
#sbl-spectrus-run.py -f 1l96.pdb -c A --d0 6 >> haha
#sbl-spectrus-run.py -f 1l96.pdb -c A --d0 8 >> haha

set fname = 4ldb.pdb
sbl-spectrus-run.py -f $fname -c A --d0 4 > haha
sbl-spectrus-run.py -f $fname -c A --d0 6 >> haha
sbl-spectrus-run.py -f $fname -c A --d0 8 >> haha


ack "view best" haha 

ack quality haha 
