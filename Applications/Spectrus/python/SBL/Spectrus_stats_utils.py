import numpy as np

def VoI(clust1,clust2):
    k = max(clust1)+1
    l = max(clust2)+1

    assert len(clust1) == len(clust2), "the two clusters must be clusterings of the same dataset"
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

    print("WARNING: VoI modified !! Now it's normalized by 2log(K)")
    return -sum/(2*np.log(max(k,l)))

def MI(clust1, clust2):
    k = max(clust1)+1
    l = max(clust2)+1

    assert len(clust1) == len(clust2), "the two clusters must be clusterings of the same dataset"
    n = len(clust1)
    
    sets1 = [set() for i in range(k)]
    sets2 = [set() for i in range(l)]
    for i,clust_id in enumerate(clust1):
        sets1[clust_id].add(i)
    for i,clust_id in enumerate(clust2):
        sets2[clust_id].add(i)

    p_x = np.array([len(clust) for clust in sets1])/n
    p_y = np.array([len(clust) for clust in sets2])/n

    sum = 0
    for i in range(k):
        for j in range(l):
            p_xy = len(sets1[i].intersection(sets2[j]))/(n**2)
            if p_xy!= 0:
                sum += p_xy * (np.log( p_xy / (p_x[i]*p_y[j]) ))
    
    return -sum



if __name__ == '__main__':
    c1 = [0,0,0,1,1,1,2,2,2]
    c2 = [0,0,0,1,1,1,2,2,2]
    c3 = [1,1,1,2,2,2,0,0,0]
    c4 = [0,0,1,1,1,2,2,2,0]
    c5 = [0,0,2,1,1,1,2,0,2]
    print(VoI(c1, c2), MI(c1, c2))
    print(VoI(c1, c3), MI(c1, c3))
    print(VoI(c1, c4), MI(c1, c4))
    print(VoI(c1, c5), MI(c1, c5))

    print("Dependence on k")
    c1 = [0,0,0,0,0,0,1,1,1,1,1,1]
    c2 = [0,0,0,0,0,1,0,1,1,1,1,1]
    print(VoI(c1, c2), MI(c1, c2))

    c1 = [0,0,0,0,1,1,1,1,2,2,2,2]
    c2 = [0,0,0,1,0,1,1,1,2,2,2,2]
    print(VoI(c1, c2), MI(c1, c2))

    c1 = [0,0,0,1,1,1,2,2,2,3,3,3]
    c2 = [0,0,1,0,1,1,2,2,2,3,3,3]
    print(VoI(c1, c2), MI(c1, c2))


    import sys, random
    cc1, cc2 = [], []
    with open(sys.argv[1]) as f:
        for line in f:
            if line.strip():
                cc1.append(int(line.strip()))
    with open(sys.argv[2]) as f:
        for line in f:
            if line.strip():
                cc2.append(int(line.strip()))
    random.shuffle(cc2)
    print("RANDOM SHUFFLE")
    print(VoI(cc1, cc2), MI(cc1, cc2))
