#!/usr/bin/python

import random
values = ('A','C','D','E','F','G','H','I','K','L','M','N','P','Q','R','S','T','V','W','Y')
mask = (0,0,1,0,0,0,1,0,0,1)
nb_seq = 20
mut_proba_low = 0.1
mut_proba_high = 0.9

base_seq = "".join([random.choice(values) for x in range(len(mask))])
print("Base sequence %s:" % base_seq)

for i in range(nb_seq):
    res = []
    for j in range(len(mask)):
        if mask[j] == 0:
            if random.random() < mut_proba_high:
                res.append(random.choice(values))
            else:
                res.append(base_seq[j])
        else:
            if random.random() < mut_proba_low:
                res.append(random.choice(values))
            else:
                res.append(base_seq[j])        
    print "".join(res)
