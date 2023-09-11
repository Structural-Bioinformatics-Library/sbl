import numpy as np

def VoI(clust1,clust2):
    k = max(clust1)+1
    l = max(clust2)+1

    assert(len(clust1) == len(clust2), "the two clusters must be clusterings of the same dataset")
    n = len(clust1)
    
    sets1 = [set() for i in range(k)]
    sets2 = [set() for i in range(l)]
    for i,clust_id in enumerate(clust1):
        sets1[clust_id].add(i)
    for i,clust_id in enumerate(clust2):
        sets2[clust_id].add(i)

    p = np.array([len(clust) for clust in sets1])/n
    q = np.array([len(clust) for clust in sets2])/n

    sum = 0
    for i in range(k):
        for j in range(l):
            r = len(sets1[i].intersection(sets2[j]))/n
            if r!= 0:
                sum += r * (np.log(r/p[i]) + np.log(r/q[j]))
    
    return -sum
