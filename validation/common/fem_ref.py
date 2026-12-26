"""Independent reference: plane-strain Q9 finite elements (biquadratic, 3x3 Gauss) on mapped blocks."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
E, NU = 210e9, 0.3
MU, LAM = E/2/(1+NU), E*NU/(1+NU)/(1-2*NU)
D = np.array([[LAM+2*MU, LAM, 0], [LAM, LAM+2*MU, 0], [0, 0, MU]])
g = np.sqrt(.6); GP, GW = np.array([-g, 0, g]), np.array([5, 8, 5])/9
l = lambda s: np.array([s*(s-1)/2, 1-s*s, s*(s+1)/2]); dl = lambda s: np.array([s-.5, -2*s, s+.5])
def shape(s, t): return np.outer(l(t), l(s)).ravel(), np.array([np.outer(l(t), dl(s)).ravel(), np.outer(dl(t), l(s)).ravel()])

def solve(blocks, fixed, loads):
    """blocks: [(map(s,t)->(x,y), nx, ny)]; fixed(x,y)->(bool,bool) arrays;
    loads: [(on(x,y)->bool array, (tx,ty))].  Returns node xy, displacement, nodal-averaged stress."""
    X, C, off = [], [], 0
    for f, nx, ny in blocks:
        s, t = np.meshgrid(np.linspace(0, 1, 2*nx+1), np.linspace(0, 1, 2*ny+1)); X.append(np.column_stack([q.ravel() for q in f(s, t)]))
        I = np.arange(s.size).reshape(s.shape) + off; off += s.size
        C.append(np.array([I[2*j:2*j+3, 2*i:2*i+3].ravel() for j in range(ny) for i in range(nx)]))
    X = np.vstack(X); _, first, inv = np.unique(np.round(X, 8) + 0.0, axis=0, return_index=True, return_inverse=True)
    X = X[first]; C = inv.ravel()[np.vstack(C)]; n = len(X); xe = X[C]
    dof = np.stack([2*C, 2*C+1], -1).reshape(len(C), 18); K = np.zeros((len(C), 18, 18))
    def bmat(s, t):
        N, d = shape(s, t); J = np.einsum('ak,ekj->eaj', d, xe); G = np.linalg.solve(J, np.broadcast_to(d, (len(C), 2, 9)))
        B = np.zeros((len(C), 3, 18)); B[:, 0, ::2] = B[:, 2, 1::2] = G[:, 0]; B[:, 1, 1::2] = B[:, 2, ::2] = G[:, 1]
        return B, np.abs(np.linalg.det(J))
    for a, s in enumerate(GP):
        for b, t in enumerate(GP):
            B, J = bmat(s, t); K += np.einsum('eki,kl,elj,e->eij', B, D, B, J*GW[a]*GW[b])
    K = sp.csr_matrix((K.ravel(), (np.repeat(dof, 18, 1).ravel(), np.tile(dof, 18).ravel())), (2*n, 2*n)); F = np.zeros(2*n)
    for on, tr in loads:
        for ed in ((0, 1, 2), (6, 7, 8), (0, 3, 6), (2, 5, 8)):
            c = C[:, ed]; c = c[on(X[c][..., 0], X[c][..., 1]).all(1)]
            for s, w in zip(GP, GW):
                ds = np.hypot(*np.einsum('k,ekj->je', dl(s), X[c]))
                for k in (0, 1): np.add.at(F, 2*c+k, w*tr[k]*ds[:, None]*l(s))
    fx, fy = fixed(X[:, 0], X[:, 1]); free = np.ones(2*n, bool); free[::2] = ~fx; free[1::2] = ~fy
    u = np.zeros(2*n); u[free] = sl.spsolve(K[free][:, free].tocsc(), F[free])
    S = np.zeros((n, 3)); m = np.zeros(n)
    for k, (s, t) in enumerate((s, t) for t in (-1, 0, 1) for s in (-1, 0, 1)):
        B, _ = bmat(s, t); np.add.at(S, C[:, k], np.einsum('kl,elj,ej->ek', D, B, u[dof])); np.add.at(m, C[:, k], 1)
    return X, u.reshape(-1, 2), S/m[:, None]
