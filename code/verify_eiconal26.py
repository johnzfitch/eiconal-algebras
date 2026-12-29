"""Verification battery for "Eiconal Algebras in Dimension Twenty-Six".

Reconstruction, written 2026-12-22 from the text of the paper.  The script behind the original battery was not
found; this file is not that script, and its output is not the original output.

Everything is exact.  Models are built over Q in a B-orthogonal basis with B(v_i,v_i) = +-2 or +-6, tensors are held
as int64 arrays with a stated common denominator, and random points use fractions.Fraction.  Ranks come from
elimination over F_p at two primes.  No floating point is used.

    python verify_eiconal26.py [output file]        (about a minute, one thread, needs numpy)
"""
import sys, itertools, random, time
from fractions import Fraction as Fr
import numpy as np

PRIMES = (2147483647, 2147483629)
OUT = []
FAILED = []

def say(s):
    print(s, flush=True); OUT.append(s)

def check(name, ok, note=""):
    if not ok: FAILED.append(name)
    say(f"  {'ok  ' if ok else 'FAIL'} {name}{'  ' + note if note else ''}")

# ---------------------------------------------------------------- models
def cayley_dickson(gammas):
    """m[i,j,k]: e_i e_j = sum_k m[i,j,k] e_k, and the signs of the conjugation. (a,b)(c,d) = (ac + g d*b, da + bc*)."""
    m, cj = np.ones((1, 1, 1), np.int64), np.array([1])
    for g in gammas:
        d = len(cj); M = np.zeros((2*d,)*3, np.int64)
        M[:d, :d, :d] = m
        M[d:, d:, :d] = g*np.einsum('ebk,e->bek', m, cj)
        M[:d, d:, d:] = np.einsum('eak->aek', m)
        M[d:, :d, d:] = np.einsum('bck,c->bck', m, cj)
        m, cj = M, np.concatenate([cj, -np.ones(d, np.int64)])
    return m, cj

def herm3(gammas):
    """H_3(K): 2 * structure constants of the Jordan product, the generic trace, a B-orthogonal basis of ker Tr."""
    m, cj = cayley_dickson(gammas); d = len(cj); N = 3 + 3*d
    slots = [(0, 1), (1, 2), (2, 0)]
    E = np.zeros((N, 3, 3, d), np.int64)
    for i in range(3): E[i, i, i, 0] = 1
    for t, (p, q) in enumerate(slots):
        for a in range(d): E[3+t*d+a, p, q, a] = 1; E[3+t*d+a, q, p, a] = cj[a]
    P = np.einsum('aijx,bjky,xyz->abikz', E, E, m, optimize=True); P = P + P.transpose(1, 0, 2, 3, 4)
    s = np.zeros((N, N, N), np.int64)
    for i in range(3): s[:, :, i] = P[:, :, i, i, 0]
    for t, (p, q) in enumerate(slots): s[:, :, 3+t*d:3+(t+1)*d] = P[:, :, p, q, :]
    tr = np.zeros(N, np.int64); tr[:3] = 1
    V = np.eye(N, dtype=np.int64)[1:]; V[0, :3] = (1, -1, 0); V[1, :3] = (1, 1, -2)
    return s, tr, V

def k_plus_spin(signs):
    """k + J_spin(W,q), q = diag(signs)."""
    m = len(signs); N = m + 2; s = np.zeros((N, N, N), np.int64)
    s[0, 0, 0] = s[1, 1, 1] = 2
    for i, g in enumerate(signs): s[1, 2+i, 2+i] = s[2+i, 1, 2+i] = 2; s[2+i, 2+i, 1] = 2*g
    tr = np.zeros(N, np.int64); tr[0], tr[1] = 1, 2
    V = np.eye(N, dtype=np.int64)[1:]; V[0, :2] = (-2, 1)
    return s, tr, V

# ---------------------------------------------------------------- linear algebra over F_p
def rank_p(A, p):
    A = np.array(A, dtype=np.int64) % p; r = 0; R, C = A.shape
    for j in range(C):
        nz = np.nonzero(A[r:, j])[0]
        if len(nz) == 0: continue
        k = r + nz[0]
        if k != r: A[[r, k]] = A[[k, r]]
        A[r] = A[r]*pow(int(A[r, j]), p-2, p) % p
        o = r + 1 + np.nonzero(A[r+1:, j])[0]
        if len(o): A[o] = (A[o] - A[o, j][:, None]*A[r] % p) % p
        r += 1
        if r == R: break
    return r

def ranks(A):
    A = A if A.shape[0] >= A.shape[1] else A.T
    return [rank_p(A, p) for p in PRIMES]

# ---------------------------------------------------------------- the battery
def eiconal(model):
    """c2[i,j,k] = 2 c(v_i,v_j,v_k) and b[i] = B(v_i,v_i)."""
    s, tr, V = model
    T2 = np.einsum('abk,k->ab', s, tr)                                   # 2 T(x,y) = 2 Tr(x o y)
    B2 = V @ T2 @ V.T
    assert not (B2 - np.diag(np.diag(B2))).any() and not (np.diag(B2) % 2).any() and not (V @ tr).any()
    b = np.diag(B2)//2
    c4 = np.einsum('ai,bj,ijk,kl,cl->abc', V, V, s, T2, V, optimize=True)  # 4 T(x o y, z)
    assert not (c4 % 2).any() and not (6 % b).any()
    return c4//2, b

def run(name, model, full):
    s, tr, V = model; c2, b = eiconal(model); n = len(b); I = np.eye(n, dtype=np.int64); g = 6//b
    say(f"\n{name}: n = {n}, B = diag with {int((b > 0).sum())} positive and {int((b < 0).sum())} negative entries")
    check("(M): c is totally symmetric on all basis triples", all((c2 == c2.transpose(p)).all() for p in itertools.permutations(range(3))))
    L = np.einsum('ijk,k->ikj', c2, g)                                    # 12 L_i, as [i, out, in]
    LL = np.einsum('iab,jbc->ijac', L, L, optimize=True)                  # 144 L_i L_j
    pol = np.einsum('ijak->ijka', LL); pol = pol + np.einsum('jkia->ijka', pol) + np.einsum('kija->ijka', pol)
    Bm = np.diag(b)
    rhs = 24*(np.einsum('ij,ka->ijka', Bm, I) + np.einsum('jk,ia->ijka', Bm, I) + np.einsum('ki,ja->ijka', Bm, I))
    check("polarized eiconal identity on all n^3 basis triples", (pol == rhs).all())
    # trace vector, M
    rho72 = np.einsum('iik,i,k->k', c2, g, g); r = sum(Fr(int(x), 72)**2*int(y) for x, y in zip(rho72, b))
    M864 = np.einsum('iiab,i->ab', LL, g); Lr864 = np.einsum('i,iab->ab', rho72, L)
    trM = Fr(int(np.trace(M864)), 864)
    csq = Fr(int(np.einsum('ijk,ijk,i,j,k->', c2, c2, g, g, g)), 4*216)
    say(f"       B(rho,rho) = {r},  Tr M = {trM},  ||c||^2 = {csq}")
    check("contracted identity L_rho + 2M = (n+2)/6 I", (Lr864 + 2*M864 == 144*(n+2)*I).all())
    check("Tr M = ||c||^2 = n(n+2)/12 - B(rho,rho)/2", trM == csq == Fr(n*(n+2), 12) - r/2)
    # operators on so(V,B) in the basis v_i ^ v_j (i<j), Gram matrix H = diag(b_i b_j)
    pairs = np.array(list(itertools.combinations(range(n), 2))); P = len(pairs); pi, pj = pairs.T; ar = np.arange(P)
    A = np.zeros((P, n, n), np.int64); A[ar, pi, pj] = b[pj]; A[ar, pj, pi] = -b[pi]
    h = b[pi]*b[pj]
    coef = lambda X: (X[:, pi, pj]*g[pj]).T                                # 6 * coordinates, columns = arguments
    delta144 = LL[pi, pj] - LL[pj, pi] + 48*A
    check("each delta_{x,y} is B-skew", not (delta144*b[:, None] + (delta144*b[:, None]).transpose(0, 2, 1)).any())
    R864 = coef(delta144)
    anti = lambda S: coef(np.einsum('ab,Pbc->Pac', S, A) + np.einsum('Pab,bc->Pac', A, S))
    K5184, N5184 = anti(Lr864), anti(M864)                                 # {L_rho, .} and {M, .}
    a1 = np.einsum('Pmx,myz->Pxyz', A, c2, optimize=True)
    D2 = a1 + a1.transpose(0, 2, 1, 3) + a1.transpose(0, 3, 2, 1)          # 2 D_c(v_i ^ v_j)
    W = np.einsum('i,j,k->ijk', g, g, g).reshape(-1); F = D2.reshape(P, -1)
    Q864 = (F*W) @ F.T                                                     # 864 <D_c A, D_c A'>
    Id = np.eye(P, dtype=np.int64); H = h[:, None]
    check("R_* is self-adjoint", (H*R864 == (H*R864).T).all())
    check("D_c^*D_c = 4I - 12R_* + 3{M,.}", (6*Q864 == H*(4*5184*Id - 72*R864 + 3*N5184)).all())
    check("D_c^*D_c = ((n+10)/2)I - 12R_* - (3/2){L_rho,.}", (12*Q864 == H*(5184*(n+10)*Id - 144*R864 - 3*K5184)).all())
    trR = Fr(int(np.trace(R864)), 864); trD = sum(Fr(int(Q864[i, i]), 864*int(h[i])) for i in range(P))
    check("Tr R_* = n(n-2)/8 + (3/4)B(rho,rho)", trR == Fr(n*(n-2), 8) + Fr(3, 4)*r, f"= {trR}")
    check("Tr D_c^*D_c = n(n+1)(n+2)/4 - (3(n+5)/2)B(rho,rho)", trD == Fr(n*(n+1)*(n+2), 4) - Fr(3*(n+5), 2)*r, f"= {trD}")
    # the two cases of the trace-vector theorem
    kap = Fr(n+10, 24) if r == 0 else Fr(1, 2)
    check(f"R_*^2 = kappa R_* with kappa = {kap}", (kap.denominator*(R864 @ R864) == 864*kap.numerator*R864).all())
    check("D_c R_* = 0", not (D2.reshape(P, -1).T @ R864).any())
    dimder = trR/kap
    check("D_c^*D_c = ((n+10)/2)(I - R_*/kappa)", (2*kap.numerator*Q864 == (n+10)*H*(864*kap.numerator*Id - kap.denominator*R864)).all(),
          f"lambda = {Fr(n+10, 2)}, rank R_* = Tr R_*/kappa = {dimder}")
    if not rho72.any():
        check("rho = 0 and dim Der J = 3n(n-2)/(n+10)", dimder == Fr(3*n*(n-2), n+10))
    else:
        check("rho != 0, B(rho,rho) = (n-2)^2/6, dim Der J = (n-1)(n-2)/2", r == Fr((n-2)**2, 6) and dimder == Fr((n-1)*(n-2), 2))
        check("L_rho^2 = (B(rho,rho)/6) I", (Lr864 @ Lr864 == int(r/6*864**2)*I).all())
    if not full: return
    iu = [(i, j, k) for i in range(n) for j in range(i, n) for k in range(j, n)]; ix = tuple(np.array(iu).T)
    rR, rD = ranks(R864), ranks(D2[(slice(None),) + ix])
    check("ranks over F_p at two primes", rR == [dimder]*2 and [P - x for x in rD] == [dimder]*2, f"rank R_* {rR}, dim ker D_c {[P-x for x in rD]}, of {P}")
    # invariant quadratic forms and commutant of three random elements of im R_* (upper bounds for those of Der J)
    rng = np.random.default_rng(26); gens = []
    for _ in range(3):
        w = R864 @ rng.integers(-3, 4, size=P); X = np.zeros((n, n), np.int64); X[pi, pj] = w*b[pj]; X[pj, pi] = -w*b[pi]; gens.append(X)
    su = [(i, j) for i in range(n) for j in range(i, n)]
    rows = []
    for X in gens:
        Y = np.zeros((len(su), n, n), np.int64)
        for t, (i, j) in enumerate(su):
            S = np.zeros((n, n), np.int64); S[i, j] = S[j, i] = 1; Y[t] = X.T @ S + S @ X
        rows.append(Y.reshape(len(su), -1))
    inv = len(su) - max(ranks(np.concatenate(rows, 1)))
    com = n*n - max(ranks(np.concatenate([np.kron(X, I) - np.kron(I, X.T) for X in gens])))
    want = 1 if r == 0 else 2
    check(f"dim (Sym^2 V*)^Der(J) = {want}; commutant of Der(J) on V has dimension {want}", inv == want == com)
    # random rational points
    rnd = random.Random(26); N = n + 1; mul = lambda x, y: [sum(Fr(int(v), 2)*x[a]*y[bb] for a, bb, v in nzs[k]) for k in range(N)]
    nzs = [[(a, bb, s[a, bb, k]) for a, bb in zip(*np.nonzero(s[:, :, k]))] for k in range(N)]
    cz = [(i, j, k, int(c2[i, j, k])) for i, j, k in zip(*np.nonzero(c2))]
    B = lambda x, y: sum(int(bb)*u*v for bb, u, v in zip(b, x, y))
    def star(x, y):
        z = [Fr(0)]*n
        for i, j, k, v in cz: z[k] += Fr(v, 2)*x[i]*y[j]/int(b[k])
        return z
    e = np.zeros(N, np.int64); e[:3 if name.startswith("H3") else 2] = 1
    emb = lambda a, x: [a*int(e[t]) + sum(x[i]*int(V[i, t]) for i in range(n) if V[i, t]) for t in range(N)]
    ok = [True]*4
    for _ in range(5):
        x, y = ([Fr(rnd.randint(-9, 9), rnd.randint(1, 5)) for _ in range(n)] for _ in "xy"); a, bb = Fr(rnd.randint(-5, 5), 3), Fr(rnd.randint(-5, 5), 2)
        q = star(x, x); sx = B(x, x)
        ok[0] &= star(x, q) == [sx/6*t for t in x]
        ok[1] &= B(q, q) == sx**2/6
        xy = star(x, y)
        ok[2] &= mul(emb(a, x), emb(bb, y)) == emb(a*bb + B(x, y)/3, [a*v + bb*u + w for u, v, w in zip(x, y, xy)])
        sharp = lambda a, x: (a*a - B(x, x)/6, [u - a*v for u, v in zip(star(x, x), x)])
        nz = a**3 - a/2*sx + B(q, x)/3
        ok[3] &= sharp(*sharp(a, x)) == (nz*a, [nz*t for t in x])
    check("(E), the gradient equation, the unitized product, z## = N(z)z at 5 random rational points", all(ok))

def sym04():
    """Traceless symmetric 4x4 matrices, x*y = trace-free part of (xy+yx)/2, B = s tr(xy) with s making M = (n+2)/12."""
    say("\nTraceless symmetric 4x4 matrices: n = 9")
    E = [np.diag(d) for d in ((1, -1, 0, 0), (1, 1, -2, 0), (1, 1, 1, -3))]
    for i in range(4):
        for j in range(i): X = np.zeros((4, 4), np.int64); X[i, j] = X[j, i] = 1; E.append(X)
    n = 9; rg = range(n); tb = [int(np.trace(x @ x)) for x in E]
    fr = lambda X: np.array([[Fr(int(v)) for v in row] for row in X], dtype=object); I = fr(np.eye(n, dtype=np.int64))
    L = [np.array([[Fr(int(np.trace((E[i] @ E[j] + E[j] @ E[i]) @ E[k])), 2*tb[k]) for j in rg] for k in rg], dtype=object) for i in rg]
    M0 = sum(L[i].dot(L[i])/tb[i] for i in rg); s = M0[0, 0]/Fr(n+2, 12); b = [s*t for t in tb]; M = M0/s
    check("M = (n+2)/12 I and rho = 0", (M == Fr(n+2, 12)*I).all() and all(np.trace(x) == 0 for x in L), f"with B = {s} tr(xy)")
    prs = list(itertools.combinations(rg, 2)); A = []
    for i, j in prs: X = 0*I; X[i, j] = b[j]; X[j, i] = -b[i]; A.append(X)
    c = np.array([[[b[k]*L[i][k, j] for k in rg] for j in rg] for i in rg], dtype=object)
    def D(X):
        t = np.tensordot(X.T, c, (1, 0)); return t + t.transpose(1, 0, 2) + t.transpose(2, 1, 0)
    w = np.array([[[1/(b[i]*b[j]*b[k]) for k in rg] for j in rg] for i in rg], dtype=object)
    d = [L[i].dot(L[j]) - L[j].dot(L[i]) + X/3 for (i, j), X in zip(prs, A)]
    pair = lambda X, Y: -np.trace(X.dot(Y))/2
    DA = [D(X) for X in A]; P = range(len(A))
    check("D_c^*D_c = ((n+10)/2)I - 12R_* - (3/2){L_rho,.}", all((DA[p]*DA[q]*w).sum() == pair(A[p], Fr(n+10, 2)*A[q] - 12*d[q]) for p in P for q in P))
    x = E.index(next(e for e in E if e[0, 0] == 1 and e[1, 1] == -1)); u = I[x] + I[1]
    Lu = sum(u[i]*L[i] for i in rg); cube = Lu.dot(Lu.dot(u)); buu = sum(u[i]**2*b[i] for i in rg)
    check("(E) fails", (cube != buu/6*u).any()); check("D_c R_* is not zero", any((D(X) != 0).any() for X in d))

def peirce(name, model, idem2):
    """Peirce dimensions (1, 1/2, 0) of the idempotent idem2/2."""
    s, tr, V = model; N = len(tr); f = np.array(idem2 + [0]*(N - len(idem2)))
    assert (np.einsum('a,b,abk->k', f, f, s) == 4*f).all()                  # f/2 is an idempotent
    L4 = np.einsum('a,abk->kb', f, s); I = np.eye(N, dtype=np.int64)        # 4 L
    d = [[N - x for x in ranks(L4 - t*I)] for t in (4, 2, 0)]
    prof = tuple(x[0] for x in d)
    check(f"Peirce profile, {name}", all(x[0] == x[1] for x in d) and sum(prof) == N, f"= {prof}")

if __name__ == "__main__":
    t0 = time.time()
    say("verify_eiconal26.py - reconstruction of 2026-12-22, exact arithmetic")
    alb, spn = herm3((-1, -1, -1)), k_plus_spin([1]*25)
    run("H3(O), O definite", alb, True)
    run("Q + Jspin(25), q definite", spn, True)
    say("\nPeirce profiles")
    peirce("H3(O) at E_11", alb, [2]); peirce("Q + Jspin(25) at (1,0)", spn, [2]); peirce("Q + Jspin(25) at (0,(1+w)/2)", spn, [0, 1, 1])
    for nm, m in [("H3(Q)", herm3(())), ("H3(K), K quadratic", herm3((-1,))), ("H3(H), H definite quaternions", herm3((-1, -1))), ("H3(O), O split", herm3((-1, -1, 1)))]: run(nm, m, False)
    for d in (2, 3, 4, 7, 12, 13): run(f"Q + Jspin({d}), q definite", k_plus_spin([1]*d), False)
    run("Q + Jspin(25), q of signature (12,13)", k_plus_spin([1]*12 + [-1]*13), False)
    run("Q + Q + Q", k_plus_spin([1]), False)
    sym04()
    say(f"\n{'ALL CHECKS PASSED' if not FAILED else 'FAILED: ' + '; '.join(FAILED)}")
    print(f"{time.time()-t0:.0f} s")
    if len(sys.argv) > 1:
        with open(sys.argv[1], "w", encoding="utf-8", newline="\n") as fh: fh.write("\n".join(OUT) + "\n")
    sys.exit(bool(FAILED))
