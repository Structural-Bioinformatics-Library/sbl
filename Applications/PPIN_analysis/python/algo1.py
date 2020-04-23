import numpy as np

graph = [[0, 1 , 1, 1],
        [1, 0, 0, 0],
        [1, 0, 0, 1],
        [1, 0, 1, 0]]
w = [5, 5, 5, 5]

u, u_prime = 0, 3

f = lambda x: 1
g1 = lambda x: 0
g2 = lambda x: 0

lambda_d = 1
lambda_S1 = 0
lambda_S2 = 0

def d(v):
    return np.count_nonzero(graph[v])

def N_G(v):
    return set(np.nonzero(np.transpose(graph[v]))[0])

# Initializations
T = [-1 for _ in w]
A = [(0, 0, 0) for _ in w]
K = [-lambda_d * sum([f(d(v)) for v in range(len(w))]) for _ in w]

# Step 0
T[u] = 0
A[u] = (f(d(u)), g1(w[u]), 0)
K[u] = -lambda_d * f(d(u)) + lambda_S1 * g1(w[u])

V_prime = set([i for i in range(len(w)) if i != u])
v_c = u

# Steps
while len(V_prime) > 0:
    for v in N_G(v_c):
        x = -lambda_d*(1 / (T[v_c] + 2))*(A[v_c][0] + f(d(v))) + lambda_S1*(1 / (T[v_c] + 2))*(A[v_c][1] + g1(w[v])) + lambda_S2*(1 / (T[v_c] + 2))*(A[v_c][2] + g2(graph[v_c][v]))
        if x > K[v]:
            K[v] = x
            A[v] = (A[v_c][0] + f(d(v)), A[v_c][1] + g1(w[v]), A[v_c][2] + g2(graph[v_c][v]))
            T[v] = T[v_c] + 1

    v_optimal = None
    k_optimal = -lambda_d * sum([f(d(v_prime)) for v_prime in range(len(w))])

    for v in V_prime:
        print(K[v], k_optimal)
        if K[v] >= k_optimal:
            v_optimal = v
            k_optimal = K[v]

    v_c = v_optimal
    print(v_optimal)
    V_prime.remove(v_optimal)

for t_v, a_v, k_v in zip(T, A, K):
    print(t_v, a_v, k_v)
