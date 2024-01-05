

# set fname = 4ldb.pdb
set fname = 1l96.pdb

sbl-spectrus-run.py -f $fname -c A --d0 0 > haha
sbl-spectrus-run.py -f $fname -c A --d0 2 >> haha
sbl-spectrus-run.py -f $fname -c A --d0 3.5 >> haha
sbl-spectrus-run.py -f $fname -c A --d0 5 >> haha
sbl-spectrus-run.py -f $fname -c A --d0 10 >> haha

ack "view best" haha 

ack quality haha 
