import numpy as np, networkx as nx, scipy.sparse as sp, scipy.sparse.linalg as spla
np.set_printoptions(precision=4, suppress=True)

# ---------------- 1. Six-account example, mutual friendships ----------------
print("=== SIX-ACCOUNT (undirected) ===")
names = list("ABCDEF")
edges = [("A","B"),("A","C"),("A","D"),("B","E"),("B","F")]
def six(edges):
    G = nx.Graph(); G.add_nodes_from(names); G.add_edges_from(edges)
    A = nx.to_numpy_array(G, nodelist=names)
    d = A.sum(1); P = A / d[:,None]
    return A, d, P
A, d, P = six(edges)
print("degrees", d)
print("P=\n", P)
ev = np.sort(np.linalg.eigvals(P).real)[::-1]
print("eigs P", ev)
pi = d / d.sum(); print("pi (alpha=1, deg formula)", pi, "check piP=pi", np.allclose(pi@P, pi))
x = np.zeros(6); x[2] = 1  # start at C
for k in range(1,7):
    x = x@P; print("k",k,x)
# time average of a long simulated walk (ergodic thm)
rng = np.random.default_rng(0)
cur = 2; counts = np.zeros(6); N = 200000
nbrs = [np.flatnonzero(A[i]) for i in range(6)]
for t in range(N):
    cur = rng.choice(nbrs[cur]); counts[cur] += 1
print("time-average visits", counts/N)
# with random exposure
n=6
for a in [0.5,0.85,0.95]:
    piG = np.linalg.solve((np.eye(n)-a*P).T, (1-a)/n*np.ones(n))
    G = a*P + (1-a)/n
    evG = np.sort(np.abs(np.linalg.eigvals(G)))[::-1]
    print(f"alpha={a}: pi={piG}, sum={piG.sum():.4f}, A+B share={piG[:2].sum():.3f}, |eigs G|={evG}")
# power iteration error at 0.85
a=0.85; G = a*P+(1-a)/n; piG = np.linalg.solve((np.eye(n)-a*P).T,(1-a)/n*np.ones(n))
x=np.zeros(6); x[2]=1
for k in range(1,51):
    x=x@G
    if k in (10,20,50): print("k",k,"L1 err",np.abs(x-piG).sum())
# add C-D friendship: breaks bipartite
A2,d2,P2 = six(edges+[("C","D")])
ev2 = np.sort(np.linalg.eigvals(P2).real)[::-1]; print("with C-D: eigs", ev2)
x=np.zeros(6); x[2]=1
for k in range(200): x=x@P2
print("with C-D, x_200", x, "deg formula", d2/d2.sum())
# view held by A,B: p=1/3
r = d[:2].mean()/d.mean(); print("p*r for A,B view", (2/6)*r)

# ---------------- 2. Realistic-size network ----------------
print("\n=== SIMULATED NETWORK ===")
Gx = nx.barabasi_albert_graph(4039, 22, seed=1)
n = Gx.number_of_nodes(); m = Gx.number_of_edges(); print("n,m",n,m)
Asp = nx.to_scipy_sparse_array(Gx, format="csr", dtype=float)
deg = np.asarray(Asp.sum(1)).ravel()
print("avg deg", deg.mean(), "max", deg.max(), "triangles>0", sum(nx.triangles(Gx).values())>0)

def stationary(beta, alpha):
    w = deg**beta
    W = Asp @ sp.diags(w)                    # W_ij = A_ij w_j
    rows = np.asarray(W.sum(1)).ravel()
    Pm = sp.diags(1/rows) @ W
    if alpha == 1.0:
        pi = w * rows; return pi/pi.sum()      # exact formula pi_i ∝ w_i * sum_{j~i} w_j
    M = (sp.identity(n) - alpha*Pm).T.tocsc()
    pi = spla.spsolve(M, (1-alpha)/n*np.ones(n))
    return pi/pi.sum()

# verify exact formula against eigen-solve for beta=0.5, alpha=1
w = deg**0.5; W = Asp@sp.diags(w); rows=np.asarray(W.sum(1)).ravel(); Pm = sp.diags(1/rows)@W
pi_f = stationary(0.5,1.0); print("formula check ||piP-pi||_1", np.abs(Pm.T@pi_f - pi_f).sum())

order = np.argsort(-deg)
alphas = [1.0, 0.85, 0.5]; betas = [0.0, 0.5, 1.0]
PI = {(a,b): stationary(b,a) for a in alphas for b in betas}
rng = np.random.default_rng(2)
k20 = int(0.2*n)
print("\nApparent share, view held by 20%: top-connected | random (mean ± sd over 50 draws)")
for a in alphas:
    row=[]
    for b in betas:
        pi = PI[(a,b)]
        top = pi[order[:k20]].sum()
        rnd = [pi[rng.choice(n,k20,replace=False)].sum() for _ in range(50)]
        row.append(f"b={b}: {top:.3f} | {np.mean(rnd):.3f}±{np.std(rnd):.3f}")
    print(f"a={a}:", "  ".join(row))

print("\nSmallest share p of top-connected accounts whose view gets >50% apparent share")
for a in alphas:
    out=[]
    for b in betas:
        cs = np.cumsum(PI[(a,b)][order]); kstar = np.searchsorted(cs, 0.5)+1
        out.append(f"b={b}: p*={kstar/n:.3f}")
    print(f"a={a}:", "  ".join(out))

# approximation p[alpha r + (1-alpha)] vs exact, beta=0
r = deg[order[:k20]].mean()/deg.mean(); print("\nr for top 20%:", r)
for a in [0.85,0.5]:
    print(f"a={a}: approx {0.2*(a*r+1-a):.3f} exact {PI[(a,0.0)][order[:k20]].sum():.3f}")

# local perception: share of users for whom >50% of friends hold view (top 20% hold)
hold = np.zeros(n); hold[order[:k20]] = 1
frac = (Asp@hold)/deg
print("\nLocal majority illusion (top 20% hold): share of users whose friends are >50% holders:", (frac>0.5).mean(),
      " mean friend-share:", frac.mean())
for p in [0.1,0.2,0.3]:
    h=np.zeros(n); h[order[:int(p*n)]]=1; f=(Asp@h)/deg
    print(f"  p={p}: users seeing majority among friends {(f>0.5).mean():.3f}")

# convergence: second eigenvalue of P (beta=0) and of G
Pm0 = sp.diags(1/deg)@Asp
vals = spla.eigs(Pm0.T, k=3, which="LM", return_eigenvectors=False)
print("\nlargest |eigs| of P (beta=0):", np.sort(np.abs(vals))[::-1])
vals_sa = spla.eigs(Pm0.T, k=1, which="SR", return_eigenvectors=False)
print("most negative eig of P:", vals_sa.real)
