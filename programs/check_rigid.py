#!/usr/bin/env python
"""
check_rigid.py FILE.json  --  is a cluster of equal balls rigid?

Units: ball diameter = sqrt(2).  |p_i-p_j|^2 = 2 contact, < 2 overlap, > 2 apart.
Exit status 0 RIGID, 1 FLEXIBLE, 2 anything else.

=============================================================================
WHY "RIGID" IS SOUND
=============================================================================
Fix any motion p(t): continuous, p(0) = input, contacts keep their distance.
(Non-overlap is an extra restriction; ignoring it can only create motions, so
a proof that ignores it is still a proof.)  Call a set of >= 3 non-collinear
balls a BODY if all its internal distances are constant in every motion.  By
continuity a body moves by proper isometries x -> R(t)x + s(t).

(R0) Three mutually touching balls are a body (three constant distances).
(R1) If a ball x touches three balls a,b,c of a body, x belongs to the body.
     a,b,c lie on a sphere round x, and a line meets a sphere at most twice,
     so they are not collinear.  In the frame of the body, x is at fixed
     distance from three fixed non-collinear points: at most two positions.  A
     continuous path in a finite set is constant.
(R2) WHAT LOCKS A STRAIGHT RUN.  Let a=x_0,x_1,...,x_k=b be equally spaced on
     a line, consecutive ones touching, with a and b in one body.  In every
     motion |a-b| = k*sqrt2 is constant, but
         |a-b| <= |x_0-x_1| + ... + |x_{k-1}-x_k| = k*sqrt2,
     with equality only if the x_i lie in order on the segment ab.  So the run
     stays straight and each x_i = a + (i/k)(b-a): all x_i join the body.  The
     sideways velocities that defeat the rank test are real first-order
     motions, but they would need the ends to come closer.  Nothing is assumed
     about other contacts of the x_i, so x_i may be the end of another run;
     that one is then treated by the same rule.
(R3) Two bodies sharing three non-collinear balls form one body (a proper
     isometry is determined by three non-collinear points).
(R4) TENSION CERTIFICATE (used for the octahedron, and when parts are held
     only by runs, single contacts or shared balls).  Take some nodes: bodies
     (6 coordinates: rotation vector o about an integer centre, translation)
     and single balls (3 coordinates).  Fix one body by a global isometry.
     Known in every motion, with D = x-y at the start and g=(|x-y|^2-|D|^2)/2:
        contact between two nodes:       g  = 0
        ball shared by two bodies:       s  = x-x' = 0  (three equations)
        straight run between x and y:    g <= 0         (triangle inequality)
     Suppose there are multipliers w (any sign for equations, w > 0 for each
     run used; runs with w = 0 are dropped) such that E = sum w g + sum l.s
     has zero gradient at the start, and positive weights m such that
         F = E + 1/2 sum m g^2 + 1/2 sum m |s|^2
     has a positive definite Hessian at the start.  Then the start is a strict
     local minimum of F.  On a motion all equation terms vanish and
         F(t)-F(0) = sum over runs of g (w + m g/2) <= 0
     while -2w/m <= g <= 0, i.e. near the start.  So the nodes cannot leave the
     start (the set of times spent there is closed, and open by the argument
     just given).  Hence all nodes used form one body.
     Second order terms: x = c + tau + exp([o])r moves by
     tau + o x r + (1/2) o x (o x r) + O(3).
RIGID is printed only if one body contains all n balls (or n=1, or n=2 in
contact).  R0-R3 use sets, counts and integer cross products.  For R4 floating
point is used only to GUESS w and a Cholesky factor.  Accepted is only this,
checked in whole numbers: w is an exact rational vector (p-adic solution, then
substituted back into every equilibrium equation); w > 0 on the runs; and
2^2h G - S S^T is strictly diagonally dominant with positive diagonal (after a
positive integer rescaling), S an integer matrix, with the rounding of w
bounded entry by entry.  Then G = (S S^T + positive definite)/2^2h is positive
definite.

=============================================================================
WHY "FLEXIBLE" IS SOUND
=============================================================================
Two integer points not in contact have squared distance >= 3, a gap of 0.317.
So every small motion that keeps the contacts is legal.  Motions tried:
 * translate a separate component; rotate one side about a cut ball; rotate a
   ball about the axis of its two neighbours; rotate one side about a line
   whose balls separate the contact graph (exact formulas, contacts across the
   cut have an end on the axis);
 * move the bodies along a velocity that violates no contact and lengthens no
   run, corrected by Newton iteration at each time, and bend each run that has
   become slack into a polygonal arc with links of length exactly sqrt2.
Whatever its origin, the motion is evaluated ball by ball at several positive
times and accepted only if EVERY contact error is <= 1e-10, EVERY other pair
is beyond contact (all pairs compared) and some distance changed by > 1e-6.
For the Newton motions the continuous family itself is supported by these
numerical samples, not by a formal proof.

Anything else gives UNKNOWN.  An internal error gives UNKNOWN as well.
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, time, math
from fractions import Fraction
import numpy as np

T0 = time.time()
SEARCH_DEADLINE = 34.0      # seconds; leaves time for the final verification
DMAX = 700                  # largest number of coordinates for R4
SQ2 = math.sqrt(2.0)
DIRS = [(1, 1, 0), (1, -1, 0), (1, 0, 1), (1, 0, -1), (0, 1, 1), (0, 1, -1)]


class Invalid(Exception):
    pass


def late():
    return time.time() - T0 > SEARCH_DEADLINE


# --------------------------------------------------------------------------
# input, all pairs
# --------------------------------------------------------------------------
def read_points(fn):
    def hook(pairs):
        if sum(1 for k, _ in pairs if k == "points") > 1:
            raise Invalid("key 'points' given twice")
        return dict(pairs)
    try:
        with open(fn, "r", encoding="utf-8-sig") as f:
            obj = json.load(f, object_pairs_hook=hook)
    except Invalid:
        raise
    except Exception as e:
        raise Invalid("cannot read JSON: %s" % type(e).__name__)
    if not isinstance(obj, dict) or not isinstance(obj.get("points"), list):
        raise Invalid("no list 'points'")
    out = []
    for p in obj["points"]:
        if not isinstance(p, list) or len(p) != 3:
            raise Invalid("a point is not a list of three numbers")
        q = []
        for c in p:
            if isinstance(c, float) and math.isfinite(c) and c == int(c):
                c = int(c)
            if type(c) is not int:
                raise Invalid("a coordinate is not a whole number")
            q.append(c)
        out.append(tuple(q))
    if not out:
        raise Invalid("no balls")
    return out


def all_pairs(P):
    """Exact comparison of all pairs.  Returns min squared distance, pairs at 2."""
    n = len(P)
    ext = int((P.max(0) - P.min(0)).max())
    Q = (P - P.min(0)).astype(np.int32 if ext <= 16384 else np.int64)
    big = np.iinfo(Q.dtype).max
    B = 128
    best = None
    I, J = [], []
    for a in range(0, n, B):
        b = min(n, a + B)
        d = Q[a:b, 0][:, None] - Q[a:, 0][None, :]
        d *= d
        for k in (1, 2):
            e = Q[a:b, k][:, None] - Q[a:, k][None, :]
            e *= e
            d += e
        d[:, :b - a][np.tril_indices(b - a)] = big    # keep only i < j
        m = int(d.min())
        if m != big:
            best = m if best is None else min(best, m)
        i, j = np.nonzero(d == 2)
        I.append(i + a)
        J.append(j + a)
    return best, np.concatenate(I), np.concatenate(J)


# --------------------------------------------------------------------------
# bodies: rules R0-R3
# --------------------------------------------------------------------------
class Body:
    __slots__ = ("id", "S", "cnt", "rng")

    def __init__(self, i):
        self.id, self.S, self.cnt, self.rng = i, set(), {}, {}


class Cluster:
    def __init__(self, pts, I, J):
        self.pts = pts
        self.n = n = len(pts)
        self.I, self.J = I, J
        self.adj = [[] for _ in range(n)]
        nxt = [dict() for _ in range(6)]
        prv = [dict() for _ in range(6)]
        dix = {d: k for k, d in enumerate(DIRS)}
        for i, j in zip(I.tolist(), J.tolist()):
            self.adj[i].append(j)
            self.adj[j].append(i)
            v = tuple(pts[j][k] - pts[i][k] for k in range(3))
            if v not in dix:
                i, j = j, i
                v = (-v[0], -v[1], -v[2])
            nxt[dix[v]][i] = j
            prv[dix[v]][j] = i
        self.aset = [set(a) for a in self.adj]
        # maximal straight sequences of touching balls, >= 3 balls
        self.segs = []
        self.where = [[] for _ in range(n)]
        for k in range(6):
            for i in nxt[k]:
                if i in prv[k]:
                    continue
                L = [i]
                while L[-1] in nxt[k]:
                    L.append(nxt[k][L[-1]])
                if len(L) >= 3:
                    s = len(self.segs)
                    self.segs.append(L)
                    for q, x in enumerate(L):
                        self.where[x].append((s, q))
        self.bodies = {}
        self.of = [set() for _ in range(n)]
        self.share = {}
        self.nid = 0
        self.log = {"tension_certificates": 0}

    def noncollinear(self, a, b, c):
        A, B, C = self.pts[a], self.pts[b], self.pts[c]
        u = [B[k] - A[k] for k in range(3)]
        v = [C[k] - A[k] for k in range(3)]
        return (u[1] * v[2] - u[2] * v[1] != 0 or u[2] * v[0] - u[0] * v[2] != 0
                or u[0] * v[1] - u[1] * v[0] != 0)

    def dissolve(self, b):
        for x in b.S:
            self.of[x].discard(b.id)
        del self.bodies[b.id]

    def grow(self, balls, cur=None):
        """balls must be known to form one body (together with cur)."""
        if cur is None:
            cur = Body(self.nid)
            self.nid += 1
            self.bodies[cur.id] = cur
        stack = list(balls)
        while stack:
            x = stack.pop()
            if x in cur.S:
                continue
            cur.S.add(x)
            for y in self.adj[x]:                                   # R1
                c = cur.cnt.get(y, 0) + 1
                cur.cnt[y] = c
                if c >= 3 and y not in cur.S:
                    stack.append(y)
            for s, q in self.where[x]:                              # R2
                r = cur.rng.get(s)
                if r is None:
                    cur.rng[s] = (q, q)
                elif q < r[0]:
                    stack.extend(self.segs[s][q + 1:r[0]])
                    cur.rng[s] = (q, r[1])
                elif q > r[1]:
                    stack.extend(self.segs[s][r[1] + 1:q])
                    cur.rng[s] = (r[0], q)
            hits = []
            for b in self.of[x]:                                    # R3
                key = (b, cur.id) if b < cur.id else (cur.id, b)
                L = self.share.setdefault(key, [])
                if x in L:
                    continue
                if len(L) < 2:
                    L.append(x)
                elif self.noncollinear(L[0], L[1], x):
                    hits.append(b)
            self.of[x].add(cur.id)
            for b in hits:              # all of them are one body with cur
                o = self.bodies[b]
                if len(o.S) > len(cur.S):
                    cur, o = o, cur
                self.dissolve(o)
                stack.extend(o.S)
        return cur

    def common(self, balls):
        s = set(self.of[balls[0]])
        for b in balls[1:]:
            s &= self.of[b]
        return s

    def seed(self):
        tri = []
        for i in range(self.n):
            up = [j for j in self.adj[i] if j > i]
            for j in up:
                for k in up:
                    if k > j and k in self.aset[j]:
                        tri.append((i, j, k))
        for t in tri:                       # tetrahedra first
            if self.common(t):
                continue
            if self.aset[t[0]] & self.aset[t[1]] & self.aset[t[2]]:
                self.grow(t)                # R0; R1 adds the fourth ball
        idx = {p: i for i, p in enumerate(self.pts)}
        ok = None
        for (x, y, z), i in idx.items():    # octahedra
            o = [idx.get(q) for q in ((x + 2, y, z), (x + 1, y + 1, z), (x + 1, y - 1, z),
                                      (x + 1, y, z + 1), (x + 1, y, z - 1))]
            if None in o:
                continue
            o = [i] + o
            if self.common(o):
                continue
            if ok is None:
                ok = octahedron_certified()  # R4, whole numbers
            if ok:
                self.grow(o)
        for t in tri:
            if not self.common(t):
                self.grow(t)

    def full(self):
        return any(len(b.S) == self.n for b in self.bodies.values())


# --------------------------------------------------------------------------
# nodes and constraints for R4 and for the Newton motions
# --------------------------------------------------------------------------
class Node:
    __slots__ = ("balls", "c", "rot", "size")

    def __init__(self, balls, c, rot):
        self.balls, self.c, self.rot, self.size = balls, c, rot, len(balls)


SHARE, BAR, RUN = 0, 1, 2


def quotient(cl):
    """Nodes: bodies and free balls that are not simple links of a straight run.
    Every contact is inside a body, a BAR, or a link of exactly one RUN."""
    pts, n = cl.pts, cl.n
    nodes, home = [], [None] * n
    homes = [[] for _ in range(n)]
    for b in sorted(cl.bodies.values(), key=lambda b: (-len(b.S), b.id)):
        L = sorted(b.S)
        c = tuple(sum(pts[i][k] for i in L) // len(L) for k in range(3))
        for i in L:
            homes[i].append(len(nodes))
        nodes.append(Node(L, c, True))
    link = [False] * n
    for i in range(n):
        if not homes[i]:
            a = cl.adj[i]
            if len(a) == 2 and all(pts[a[0]][k] + pts[a[1]][k] == 2 * pts[i][k] for k in range(3)):
                link[i] = True
            else:
                homes[i].append(len(nodes))
                nodes.append(Node([i], pts[i], False))
    for i in range(n):
        if homes[i]:
            home[i] = homes[i][0]
    cons = []               # (kind, node1, ball1, node2, ball2, chain)
    for i in range(n):
        for h in homes[i][1:]:
            cons.append((SHARE, homes[i][0], i, h, i, None))
    for i, j in zip(cl.I.tolist(), cl.J.tolist()):
        if not link[i] and not link[j] and not (set(homes[i]) & set(homes[j])):
            cons.append((BAR, home[i], i, home[j], j, None))
    done = [False] * n
    for i in range(n):
        if link[i] and not done[i]:
            side = []
            for s in cl.adj[i]:
                L, prev = [], i
                while link[s]:
                    L.append(s)
                    a = cl.adj[s]
                    prev, s = s, (a[0] if a[1] == prev else a[1])
                side.append((L, s))
            ch = [side[0][1]] + side[0][0][::-1] + [i] + side[1][0] + [side[1][1]]
            for x in ch[1:-1]:
                done[x] = True
            cons.append((RUN, home[ch[0]], ch[0], home[ch[-1]], ch[-1], ch))
    return nodes, home, cons


def cross_mat(r):
    x, y, z = r
    return np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]], dtype=np.int64)


class System:
    """Rows of all constraints between the nodes; variables = nodes in `var`."""

    def __init__(self, nodes, pts, cons, var):
        self.nodes, self.var = nodes, list(var)
        off, N = {}, 0
        for v in self.var:
            off[v] = N
            N += 6 if nodes[v].rot else 3
        self.off, self.N = off, N
        E1, E2, R1, R2, D, K, CI = [], [], [], [], [], [], []
        for ci, (kind, a, i, b, j, ch) in enumerate(cons):
            if a not in off and b not in off:
                continue
            if a == b:          # run inside one node: impossible after R2
                continue
            r1 = tuple(pts[i][k] - nodes[a].c[k] for k in range(3))
            r2 = tuple(pts[j][k] - nodes[b].c[k] for k in range(3))
            if kind == SHARE:
                dl = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
            else:
                dl = [tuple(pts[i][k] - pts[j][k] for k in range(3))]
            for d in dl:
                E1.append(a); E2.append(b); R1.append(r1); R2.append(r2)
                D.append(d); K.append(kind); CI.append(ci)
        m = self.m = len(K)
        self.e1, self.e2 = np.array(E1, int), np.array(E2, int)
        self.r1 = np.array(R1, dtype=np.int64).reshape(m, 3)
        self.r2 = np.array(R2, dtype=np.int64).reshape(m, 3)
        self.D = np.array(D, dtype=np.int64).reshape(m, 3)
        self.kind, self.ci = np.array(K, int), np.array(CI, int)
        self.idx = np.full((m, 12), N, dtype=int)       # N = "not a variable"
        for r in range(m):
            for s, a in ((0, E1[r]), (6, E2[r])):
                if a in off:
                    self.idx[r, s:s + 3] = np.arange(off[a], off[a] + 3)
                    if nodes[a].rot:
                        self.idx[r, s + 3:s + 6] = np.arange(off[a] + 3, off[a] + 6)
        self.J12 = np.concatenate([self.D, np.cross(self.r1, self.D), -self.D,
                                   -np.cross(self.r2, self.D)], axis=1)
        self._H = None

    def hess(self):
        """12x12 integer blocks of 4*(second order part of g) (see R4)."""
        if self._H is None:
            H = np.zeros((self.m, 12, 12), dtype=np.int64)
            I3 = np.eye(3, dtype=np.int64)
            for r in range(self.m):
                r1, r2, d = self.r1[r], self.r2[r], self.D[r]
                if self.kind[r] != SHARE:
                    A = np.concatenate([I3, -cross_mat(r1), -I3, cross_mat(r2)], axis=1)
                    H[r] = 2 * (A.T @ A)
                H[r][3:6, 3:6] += np.outer(d, r1) + np.outer(r1, d) - 2 * int(d @ r1) * I3
                H[r][9:12, 9:12] -= np.outer(d, r2) + np.outer(r2, d) - 2 * int(d @ r2) * I3
            self._H = H
        return self._H

    def dense_J(self, rows):
        A = np.zeros((len(rows), self.N + 1), dtype=np.int64)
        for q, r in enumerate(rows):
            np.add.at(A[q], self.idx[r], self.J12[r])
        return A[:, :self.N]

    def H_float(self, w):
        H = np.zeros((self.N + 1, self.N + 1))
        h = self.hess()
        nz = np.nonzero(w)[0]
        if len(nz):
            ii = np.repeat(self.idx[nz][:, :, None], 12, 2)
            jj = np.repeat(self.idx[nz][:, None, :], 12, 1)
            np.add.at(H, (ii, jj), h[nz] * w[nz][:, None, None])
        return H[:-1, :-1]

    def col_scale(self):
        s = np.ones(self.N)
        for v in self.var:
            nd = self.nodes[v]
            if nd.rot:
                sel = np.concatenate([self.r1[self.e1 == v], self.r2[self.e2 == v]])
                q = math.sqrt(float((sel.astype(float) ** 2).sum(1).mean())) if len(sel) else 1.0
                s[self.off[v] + 3:self.off[v] + 6] = 1.0 / max(1.0, q)
        return s


# --------------------------------------------------------------------------
# whole-number verification of the tension certificate
# --------------------------------------------------------------------------
PR = 2147483647


def pivots_mod_p(A):
    """Independent columns/rows of an integer matrix mod p (hence over Q)."""
    M = np.mod(A, PR).astype(np.int64)
    R, C = M.shape
    rows, prow, pcol, r = np.arange(R), [], [], 0
    for c in range(C):
        if r == R:
            break
        nz = np.nonzero(M[r:, c])[0]
        if not len(nz):
            continue
        k = r + int(nz[0])
        if k != r:
            M[[r, k]] = M[[k, r]]
            rows[[r, k]] = rows[[k, r]]
        M[r] = M[r] * pow(int(M[r, c]), -1, PR) % PR
        f = M[r + 1:, c].copy()
        t = np.nonzero(f)[0]
        if len(t):
            M[r + 1 + t] = (M[r + 1 + t] - f[t][:, None] * M[r][None, :] % PR) % PR
        pcol.append(c)
        prow.append(int(rows[r]))
        r += 1
    return prow, pcol


def ratrec(a, m):
    """a = num/den mod m with small num, den, or None."""
    b = math.isqrt(m // 2)
    r0, r1, s0, s1 = m, a % m, 0, 1
    while r1 > b:
        q = r0 // r1
        r0, r1, s0, s1 = r1, r0 - q * r1, s1, s0 - q * s1
    if s1 == 0 or abs(s1) > b:
        return None
    return Fraction(r1, s1)


def solve_exact(A, b):
    """Exact solution of the square integer system A x = b (A invertible mod p)."""
    r = len(b)
    if r == 0:
        return []
    M = np.concatenate([np.mod(A, PR), np.eye(r, dtype=np.int64)], axis=1)
    for c in range(r):
        nz = np.nonzero(M[c:, c])[0]
        if not len(nz):
            return None
        k = c + int(nz[0])
        if k != c:
            M[[c, k]] = M[[k, c]]
        M[c] = M[c] * pow(int(M[c, c]), -1, PR) % PR
        f = M[:, c].copy()
        f[c] = 0
        t = np.nonzero(f)[0]
        if len(t):
            M[t] = (M[t] - f[t][:, None] * M[c][None, :] % PR) % PR
    inv = M[:, r:]
    hi, lo = inv >> 16, inv & 65535
    small = int(np.abs(A).sum(1).max()) * PR < 2 ** 62
    AA = A if small else A.astype(object)
    c = np.array([int(v) for v in b], dtype=object)
    x, pk, it, nextt = [0] * r, 1, 0, 4
    rowsnz = [[(j, int(A[i, j])) for j in np.nonzero(A[i])[0]] for i in range(r)]
    while it < 1200 and not late():
        cm = np.array([int(v % PR) for v in c], dtype=np.int64)
        d = (((hi @ cm) % PR) * 65536 + (lo @ cm) % PR) % PR
        Ad = AA @ (d if small else d.astype(object))
        c = np.array([(int(c[i]) - int(Ad[i])) // PR for i in range(r)], dtype=object)
        for i in range(r):
            x[i] += int(d[i]) * pk
        pk *= PR
        it += 1
        if it == nextt:
            nextt *= 2
            sol = []
            for v in x:
                q = ratrec(v, pk)
                if q is None:
                    break
                sol.append(q)
            if len(sol) == r and all(sum(a * sol[j] for j, a in rowsnz[i]) == b[i] for i in range(r)):
                return sol
    return None


def int_gram(S):
    """S S^T exactly, S an object array of ints below 2^62: three signed limbs."""
    n = S.shape[0]
    lim = max((abs(int(v)) for v in S.ravel()), default=0)
    if lim >= 1 << 62 or n >= 2048:
        return S @ S.T
    B = 21
    X = S.astype(np.int64)
    sg, X = np.sign(X), np.abs(X)
    L = [sg * ((X >> (B * k)) & ((1 << B) - 1)) for k in range(3)]
    out = np.zeros((n, n), dtype=object)
    for a in range(3):
        for b in range(3):
            out = out + (L[a] @ L[b].T).astype(object) * (1 << (B * (a + b)))
    return out


def pd_certificate(G, T):
    """True only if every symmetric matrix within T (entrywise) of the integer
    matrix G is positive definite.  Floats only propose S and e."""
    n = G.shape[0]
    if n == 0:
        return True
    big = max(abs(int(v)) for v in G.ravel())
    if big == 0:
        return False
    sh = max(0, big.bit_length() - 900)
    Gf = np.array([[float(int(v) >> sh) for v in row] for row in G])
    dg = np.diag(Gf)
    if dg.min() <= 0:
        return False
    d = 1 / np.sqrt(dg)
    Gs = Gf * d[:, None] * d[None, :]
    lam = float(np.linalg.eigvalsh(Gs)[0])
    if not lam > 1e-12:
        return False
    try:
        L = np.linalg.cholesky(Gs - 0.5 * lam * np.eye(n))
    except np.linalg.LinAlgError:
        return False
    L = L / d[:, None]                       # G ~ 2^sh L L^T
    # scale so that the largest entry of S has about 60 bits
    e2 = 60 - math.frexp(float(np.abs(L).max()))[1]
    if (sh + e2 * 2) % 2:
        sh_adj = 1
    else:
        sh_adj = 0
    S = np.array([[int(round(math.ldexp(float(v), e2))) for v in row] for row in L], dtype=object)
    q = 2 * e2 - sh                          # want 2^q G - S S^T
    SS = int_gram(S)
    if q >= 0:
        R, TT = G * (1 << q) - SS, T * (1 << q)
    else:
        R, TT = G - SS * (1 << -q), T
    mx = d.max()
    e = [max(1, int(round(float(v / mx) * 2 ** 40))) for v in d]
    # ---- the decisive whole-number test ----
    for i in range(n):
        if any(R[i, j] != R[j, i] for j in range(i)):
            return False
        off = sum((abs(R[i, j]) + TT[i, j]) * e[j] for j in range(n) if j != i)
        if not (R[i, i] - TT[i, i]) * e[i] > off:
            return False
    return True


def verify_certificate(sy, rows, w):
    """rows: equations first, then the runs used; w float guess (one per row).
    Whole-number check of the hypotheses of R4."""
    N = sy.N
    if N == 0:
        return True
    rows = [int(r) for r in rows]
    runs = [q for q, r in enumerate(rows) if sy.kind[r] == RUN]
    JJ = sy.dense_J(rows)
    W = [Fraction(0)] * len(rows)
    if runs or np.any(w):
        mn = min((w[q] for q in runs), default=float(np.abs(w).max()))
        if not mn > 0:
            return False
        A = JJ.T
        prow, pcol = pivots_mod_p(A)
        ps = set(pcol)
        free = [c for c in range(len(rows)) if c not in ps]
        for c in free:
            W[c] = Fraction(int(round(float(w[c]) / mn * 2 ** 20)))
        b = [-sum(int(A[i, c]) * int(W[c]) for c in free if A[i, c]) for i in prow]
        x = solve_exact(A[np.ix_(prow, pcol)], b)
        if x is None:
            return False
        for c, v in zip(pcol, x):
            W[c] = v
        # zero gradient in every coordinate, exactly
        for i in range(N):
            if sum((int(A[i, c]) * W[c] for c in np.nonzero(A[i])[0]), Fraction(0)) != 0:
                return False
        if any(W[q] <= 0 for q in runs):
            return False
    # ---- Hessian of F times 4, scaled by 2^SC ----
    SC = 40
    any_w = any(W)
    G = np.zeros((N + 1, N + 1), dtype=object)
    T = np.zeros((N + 1, N + 1), dtype=object)
    if any_w:
        H = sy.hess()
        for q, r in enumerate(rows):
            if W[q] == 0:
                continue
            wi = (W[q].numerator << SC) // W[q].denominator    # error in [0,1)
            exact = (W[q].denominator == 1)
            ix = sy.idx[r].tolist()
            h = H[r].tolist()
            for a in range(12):
                if ix[a] == N:
                    continue
                for c in range(12):
                    v = h[a][c]
                    if v and ix[c] != N:
                        G[ix[a], ix[c]] += wi * v
                        if not exact:
                            T[ix[a], ix[c]] += abs(v)
    G, T = G[:N, :N], T[:N, :N]
    # penalty: positive integer weight per row, times a power of two
    mrow = np.array([max(1, 2 ** 20 // int(sy.D[r] @ sy.D[r])) for r in rows], dtype=object)
    P = (JJ.astype(object).T * mrow) @ JJ.astype(object) if len(rows) * N * N < 2e7 else None
    if P is None:
        bound = int(np.abs(JJ).max()) ** 2 * 2 ** 20 * len(rows)
        if bound < 2 ** 62:
            P = ((JJ.T * mrow.astype(np.int64)) @ JJ).astype(object)
        else:
            P = (JJ.astype(object).T * mrow) @ JJ.astype(object)
    if not any_w:
        return pd_certificate(P, T)
    Gf = np.array([[float(v) for v in row] for row in G])
    Pf = np.array([[float(v) for v in row] for row in P])
    best = (0.0, None)
    for e in range(SC - 16, SC + 44, 4):
        X = Gf + Pf * 2.0 ** e
        dg = np.diag(X)
        if dg.min() <= 0:
            continue
        d = 1 / np.sqrt(dg)
        l = float(np.linalg.eigvalsh(X * d[:, None] * d[None, :])[0])
        if l > best[0]:
            best = (l, e)
    if best[1] is None:
        return False
    return pd_certificate(G + P * (1 << best[1]), T)


def octahedron_certified():
    """Regular octahedron: fix the triangle 0,1,2; three free balls, nine
    contacts.  Verified by R4 with w = 0, in whole numbers."""
    pts = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, 0, 0), (0, -1, 0), (0, 0, -1)]
    nodes = [Node([0, 1, 2], (0, 0, 0), True)] + [Node([i], pts[i], False) for i in (3, 4, 5)]
    home = [0, 0, 0, 1, 2, 3]
    cons = []
    for i in range(6):
        for j in range(i + 1, 6):
            if home[i] != home[j] and sum((pts[i][k] - pts[j][k]) ** 2 for k in range(3)) == 2:
                cons.append((BAR, home[i], i, home[j], j, None))
    sy = System(nodes, pts, cons, [1, 2, 3])
    return verify_certificate(sy, list(range(sy.m)), np.zeros(sy.m))


# --------------------------------------------------------------------------
# floating-point search (proposes certificates and motions, decides nothing)
# --------------------------------------------------------------------------
def nullspace(A, N, tol=1e-9):
    if A.shape[0] == 0:
        return np.eye(N)
    l, V = np.linalg.eigh(A.T @ A)
    return V[:, l <= tol * max(1.0, l[-1])]


def nnls(P, b):
    """min |P x - b|, x >= 0 (Lawson-Hanson)."""
    m = P.shape[1]
    x = np.zeros(m)
    act = np.zeros(m, bool)
    tol = 1e-10 * max(1.0, np.linalg.norm(b))
    for _ in range(3 * m + 30):
        g = P.T @ (b - P @ x)
        g[act] = -1
        j = int(np.argmax(g))
        if g[j] <= tol:
            break
        act[j] = True
        while True:
            q = np.nonzero(act)[0]
            s = np.linalg.lstsq(P[:, q], b, rcond=1e-11)[0]
            if len(s) == 0 or s.min() > 0:
                x[:] = 0
                x[q] = s
                break
            bad = s <= 0
            al = float(np.min(x[q][bad] / (x[q][bad] - s[bad] + 1e-300)))
            x[q] += al * (s - x[q])
            act[q[(x[q] <= 1e-13)]] = False
            x[~act] = 0
    return x


class Analysis:
    pass


def analyse(sy):
    """First order picture: which runs can carry tension, which velocities
    remain, which velocity shortens the runs that cannot carry tension."""
    a = Analysis()
    N = sy.N
    a.sc = sc = sy.col_scale()
    nr = np.sqrt((sy.D.astype(float) ** 2).sum(1))
    a.nr = nr
    allrows = np.arange(sy.m)
    a.J = J = sy.dense_J(allrows) * sc[None, :] / nr[:, None]
    a.eq = np.nonzero(sy.kind != RUN)[0]
    run = np.nonzero(sy.kind == RUN)[0]
    Z = nullspace(J[a.eq], N)
    S = run.copy()
    a.v = None
    w = np.zeros(0)
    drop = np.zeros(0, int)
    CZ = J @ Z
    while len(S) and Z.shape[1]:
        P = CZ[S].T
        x = nnls(P, -P.sum(1)) + 1.0
        r = P @ x
        if np.linalg.norm(r) <= 1e-7 * math.sqrt(len(S)):
            w = x
            break
        r /= np.linalg.norm(r)
        s = P.T @ r
        out = s > 1e-7
        v = -Z @ r
        if a.v is None:
            a.v = v
        else:
            lo = float(np.min(-(J[drop] @ a.v)))
            hi = float(np.max(np.abs(J[drop] @ v))) + 1e-12
            a.v = a.v + min(1.0, 0.3 * lo / hi) * v
        if not out.any():
            S = S[:0]
            break
        drop = np.concatenate([drop, S[out]])
        S = S[~out]
        w = np.ones(len(S))
    if not Z.shape[1]:
        S = S[:0]
        w = np.zeros(0)
    if len(w) != len(S):
        w = np.ones(len(S))
    a.S, a.w, a.drop = S, w, drop
    a.K = Z @ nullspace(CZ[S], Z.shape[1]) if Z.shape[1] else Z
    return a


def try_certificate(sy, a):
    """Look for w; verify exactly.  Returns True or a basis of bad velocities."""
    rows = np.concatenate([a.eq, a.S]).astype(int)
    if len(rows) == 0:
        return a.K
    k = a.K.shape[1]
    if k == 0:                       # first order rigid; tension only for runs
        wt = np.zeros(len(rows))
        if len(a.S):
            b = np.linalg.lstsq(a.J[a.eq].T, -a.J[a.S].T @ a.w, rcond=1e-10)[0] if len(a.eq) else np.zeros(0)
            wt = np.concatenate([b, a.w])
        return True if verify_certificate(sy, rows, wt / a.nr[rows]) else a.K
    if len(a.S) == 0 and len(a.eq) == 0:
        return a.K
    KK = a.K * a.sc[:, None]

    def Q(wr):
        full = np.zeros(sy.m)
        full[rows] = wr / a.nr[rows]
        return KK.T @ sy.H_float(full) @ KK
    ne = len(a.eq)
    if len(a.S):
        b = np.linalg.lstsq(a.J[a.eq].T, -a.J[a.S].T @ a.w, rcond=1e-10)[0] if ne else np.zeros(0)
        w0 = np.concatenate([b, a.w])
    else:
        w0 = np.zeros(ne)
    NS = nullspace(a.J[rows].T, len(rows)) if len(rows) <= 1500 else np.zeros((len(rows), 0))
    q0 = Q(w0)
    l, V = np.linalg.eigh(q0)
    best = (float(l[0]), w0, V[:, l <= 1e-7 * max(1, abs(l[-1]))])
    if l[0] <= 1e-7 and 0 < NS.shape[1] <= 150:
        qs = np.array([Q(NS[:, j]) for j in range(NS.shape[1])])
        z = NS.T @ w0
        nz = np.linalg.norm(z)
        if nz == 0:
            z = np.ones(NS.shape[1])
            nz = np.linalg.norm(z)
        z = z / nz
        sc = max(1e-9, float(np.abs(qs).max()))
        for it in range(400):
            if late():
                break
            M = np.tensordot(z, qs, 1) / sc
            l, V = np.linalg.eigh(M)
            cw = NS[ne:] @ z
            c = int(np.argmin(cw)) if len(cw) else -1
            val = min(float(l[0]), float(cw[c]) if c >= 0 else 1.0)
            if val > 1e-7 and (best[0] <= 1e-7 or val > best[0]):
                best = (val, NS @ z, V[:, :0])
                if it > 60:
                    break
            if c >= 0 and cw[c] < l[0]:
                g = NS[ne + c]
            else:
                u = V[:, 0]
                g = np.einsum("i,jik,k->j", u, qs, u) / sc
            z = z + (0.5 / math.sqrt(1 + it)) * g / (np.linalg.norm(g) + 1e-12)
            z /= np.linalg.norm(z)
    if best[0] > 1e-7 and verify_certificate(sy, rows, best[1] / a.nr[rows]):
        return True
    return a.K @ best[2] if best[2].shape[1] else a.K


def inner(cons, U):
    U = set(U)
    return [c for c in cons if c[1] in U and c[3] in U]


def certify_set(cl, nodes, cons, U, depth=0):
    """Try to prove that the nodes U form one body; otherwise a subset.
    Returns the set of nodes proved to be one body, or None."""
    U = sorted(U, key=lambda u: (-nodes[u].rot, -nodes[u].size, u))
    if len(U) < 2 or not nodes[U[0]].rot or late():
        return None, None, None
    sy = System(nodes, cl.pts, inner(cons, U), U[1:])
    if sy.N > DMAX or sy.m == 0:
        return None, None, None
    a = analyse(sy)
    bad = try_certificate(sy, a)
    if bad is True:
        return set(U), sy, a
    if depth < 6:
        for basis in ([bad, a.K] if bad.shape[1] != a.K.shape[1] else [bad]):
            B = basis * a.sc[:, None]
            tw = {}
            for u in U:
                k = B.shape[1]
                o = np.zeros((3, k))
                t = np.zeros((3, k))
                if u in sy.off:
                    f = sy.off[u]
                    t = B[f:f + 3]
                    if nodes[u].rot:
                        o = B[f + 3:f + 6]
                        t = t - np.cross(o.T, np.array(nodes[u].c, float)).T
                tw[u] = (o, t)
            seen = set()
            for u in U:
                if not nodes[u].rot or u in seen or late():
                    continue
                grp = [u]
                for x in U:
                    if x == u:
                        continue
                    if nodes[x].rot:
                        ok = (np.abs(tw[x][0] - tw[u][0]).max() < 1e-7 and
                              np.abs(tw[x][1] - tw[u][1]).max() < 1e-5)
                    else:
                        vel = np.cross(tw[u][0].T, np.array(nodes[x].c, float)).T + tw[u][1]
                        ok = np.abs(tw[x][1] - vel).max() < 1e-6
                    if ok:
                        grp.append(x)
                seen.update(grp)
                if 1 < len(grp) < len(U):
                    r = certify_set(cl, nodes, cons, grp, depth + 1)[0]
                    if r:
                        return r, None, None
    return None, sy, a


# --------------------------------------------------------------------------
# motions
# --------------------------------------------------------------------------
def rotmat(o):
    th = float(np.linalg.norm(o))
    K = np.array([[0, -o[2], o[1]], [o[2], 0, -o[0]], [-o[1], o[0], 0]])
    if th < 1e-8:
        return np.eye(3) + K + 0.5 * K @ K
    return np.eye(3) + math.sin(th) / th * K + (2 * math.sin(th / 2) ** 2 / th ** 2) * K @ K


def verify_motion(cl, frames, X):
    """Ball by ball check at every time.  X: some balls that move."""
    P0 = cl.P.astype(float)
    n = cl.n
    key = np.sort(cl.I.astype(np.int64) * n + cl.J)
    rs = np.random.default_rng(1)
    X = np.asarray(X, int)
    smp = np.unique(np.concatenate([X[:20], X[-20:], rs.integers(0, n, 40), np.arange(min(n, 20))]))
    d0 = np.sqrt(((P0[smp][:, None] - P0[None]) ** 2).sum(2))
    rep = []
    for t, P in frames:
        if not np.isfinite(P).all():
            return None
        err = float(np.abs(np.sqrt(((P[cl.I] - P[cl.J]) ** 2).sum(1)) - SQ2).max()) if len(cl.I) else 0.0
        ch = float(np.abs(np.sqrt(((P[smp][:, None] - P[None]) ** 2).sum(2)) - d0).max())
        if err > 1e-10 or not ch > 1e-6:
            return None
        rep.append((t, err, ch))
    out = []
    for (t, P), (_, err, ch) in zip(frames, rep):       # all pairs
        near = []
        B = 128
        for a in range(0, n, B):
            b = min(n, a + B)
            d = P[a:b, 0][:, None] - P[a:, 0][None, :]
            d *= d
            for k in (1, 2):
                e = P[a:b, k][:, None] - P[a:, k][None, :]
                e *= e
                d += e
            i, j = np.nonzero(d <= 2.0 + 1e-6)
            m = i < j
            near.append((i[m] + a).astype(np.int64) * n + (j[m] + a))
        if not np.array_equal(np.sort(np.concatenate(near)), key):
            return None
        out.append({"t": t, "max_contact_error": err, "distance_change": ch})
    return out


def move_part(cl, X, centre=None, axis=None):
    """Rotate the balls X about a line (or translate them if centre is None)."""
    P0 = cl.P.astype(float)
    X = np.asarray(sorted(X), int)
    fr = []
    if centre is None:
        for t in (0.02, 0.05, 0.1):
            P = P0.copy()
            P[X] += t * np.array([0.48, 0.6, 0.64])
            fr.append((t, P))
        return verify_motion(cl, fr, X)
    u = np.asarray(axis, float)
    u /= np.linalg.norm(u)
    c = np.asarray(centre, float)
    q = P0[X] - c
    rad = float(np.linalg.norm(np.cross(q, u), axis=1).max())
    if rad < 1e-9:
        return None
    for f in (0.25, 0.5, 1.0):
        th = f * 0.12 / rad
        P = P0.copy()
        P[X] = c + q @ rotmat(u * th).T
        fr.append((th, P))
    return verify_motion(cl, fr, X)


def components(cl, removed=()):
    comp = [-1] * cl.n
    for r in removed:
        comp[r] = -2
    out = []
    for s in range(cl.n):
        if comp[s] == -1:
            c = len(out)
            comp[s] = c
            L = [s]
            for x in L:
                for y in cl.adj[x]:
                    if comp[y] == -1:
                        comp[y] = c
                        L.append(y)
            out.append(L)
    return out


def cut_ball(cl):
    """An articulation vertex of the (connected) contact graph, or None."""
    n, adj = cl.n, cl.adj
    disc, low, it = [0] * n, [0] * n, [0] * n
    par = [-1] * n
    disc[0] = low[0] = 1
    t, st, rootkids = 1, [0], 0
    while st:
        x = st[-1]
        if it[x] < len(adj[x]):
            y = adj[x][it[x]]
            it[x] += 1
            if not disc[y]:
                t += 1
                disc[y] = low[y] = t
                par[y] = x
                if x == 0:
                    rootkids += 1
                st.append(y)
            elif y != par[x]:
                low[x] = min(low[x], disc[y])
        else:
            st.pop()
            p = par[x]
            if p >= 0:
                low[p] = min(low[p], low[x])
                if p != 0 and low[x] >= disc[p]:
                    return p
    return 0 if rootkids > 1 else None


def easy_motions(cl):
    n, P = cl.n, cl.P
    if n < 2 or (n == 2 and len(cl.I)):
        return None
    C = components(cl)
    if len(C) > 1:
        X = min(C, key=len)
        r = move_part(cl, X)
        if r:
            return "separate part of %d balls moves freely" % len(X), r
    for i in range(n):
        if len(cl.adj[i]) == 1:
            r = move_part(cl, [i], P[cl.adj[i][0]], (0.36, 0.48, 0.8))
            if r:
                return "ball %d has one contact and rolls on its neighbour" % i, r
    for i in range(n):
        if len(cl.adj[i]) == 2:
            a, b = cl.adj[i]
            if np.any(P[a] + P[b] != 2 * P[i]):
                r = move_part(cl, [i], P[a], P[b] - P[a])
                if r:
                    return "ball %d has two contacts that are not opposite" % i, r
    c = cut_ball(cl)
    if c is not None:
        X = min(components(cl, [c]), key=len)
        for ax in ((0.36, 0.48, 0.8), (0.8, -0.36, 0.48)):
            r = move_part(cl, X, P[c], ax)
            if r:
                return "part of %d balls hangs on the single ball %d" % (len(X), c), r
    return None


def hinge_lines(cl, cons):
    """Lines through two shared balls whose removal separates the graph."""
    by = {}
    for c in cons:
        if c[0] == SHARE:
            by.setdefault((c[1], c[3]), []).append(c[2])
    seen, tried = set(), 0
    for L in by.values():
        if len(L) < 2:
            continue
        a, b = L[0], L[1]
        d = cl.P[b] - cl.P[a]
        on = np.nonzero(~np.any(np.cross(cl.P - cl.P[a], d), axis=1))[0].tolist()
        k = tuple(on)
        if k in seen:
            continue
        seen.add(k)
        tried += 1
        if tried > 150 or late():
            break
        C = components(cl, on)
        if len(C) > 1:
            X = min(C, key=len)
            r = move_part(cl, X, cl.P[a], d)
            if r:
                return "part of %d balls turns about a line holding %d balls (hinge)" % (len(X), len(on)), r
    return None


def newton_tol(sy):
    return max(2e-13, 2e-15 * float(np.sqrt((sy.D.astype(float) ** 2).sum(1).max())))


def newton(sy, a, v, amp):
    """Bodies start at start+amp*v; return to: equations exact, no run longer
    than its links.  Returns node states or None."""
    nodes = sy.nodes
    R = {u: np.eye(3) for u in sy.var}
    c0 = {u: np.array(nodes[u].c, float) for u in set(sy.e1) | set(sy.e2) | set(sy.var)}
    x = dict(c0)

    def step(s):
        for u in sy.var:
            f = sy.off[u]
            x[u] = x[u] + s[f:f + 3]
            if nodes[u].rot:
                R[u] = rotmat(s[f + 3:f + 6]) @ R[u]
    step(amp * v * a.sc)
    I3 = np.eye(3)
    used1, used2 = np.unique(sy.e1), np.unique(sy.e2)
    share = sy.kind == SHARE
    run = sy.kind == RUN
    L2 = (sy.D.astype(float) ** 2).sum(1)
    held = np.zeros(sy.m, bool)
    tol = newton_tol(sy)
    for it in range(200 if sy.N <= 150 else 40):
        if late():
            return None
        o1, o2 = np.zeros((sy.m, 3)), np.zeros((sy.m, 3))
        y1, y2 = np.zeros((sy.m, 3)), np.zeros((sy.m, 3))
        for u in used1:
            q = sy.e1 == u
            o1[q] = sy.r1[q] @ R.get(u, I3).T
            y1[q] = x[u] + o1[q]
        for u in used2:
            q = sy.e2 == u
            o2[q] = sy.r2[q] @ R.get(u, I3).T
            y2[q] = x[u] + o2[q]
        df = y1 - y2
        D = np.where(share[:, None], sy.D, df)
        g = np.where(share, (sy.D * df).sum(1), 0.5 * ((df ** 2).sum(1) - L2)) / a.nr
        held |= run & (g > 0)
        act = ~run | held
        viol = float(np.abs(g[act]).max()) if act.any() else 0.0
        if viol < tol:
            return x, R, (float(a.nr[act].max()) if act.any() else 0.0)
        q = np.nonzero(act)[0]
        J12 = np.concatenate([D, np.cross(o1, D), -D, -np.cross(o2, D)], axis=1)[q] / a.nr[q][:, None]
        J = np.zeros((len(q), sy.N + 1))
        np.add.at(J, (np.repeat(np.arange(len(q))[:, None], 12, 1), sy.idx[q]), J12)
        J = J[:, :-1] * a.sc[None, :]
        s = -np.linalg.lstsq(J, g[q], rcond=1e-9)[0]
        if not np.isfinite(s).all() or np.abs(s).max() > 1.0:
            return None
        step(s * a.sc)
    return None


def place(cl, nodes, cons, st):
    """Ball positions from node states; slack runs become arcs."""
    x, R = st[:2]
    P = cl.P.astype(float)
    for u in x:
        if u in R:
            nd = nodes[u]
            P[nd.balls] = x[u] + (cl.P[nd.balls] - np.array(nd.c, float)) @ R[u].T
    for c in cons:
        if c[0] != RUN:
            continue
        ch = c[5]
        k = len(ch) - 1
        a, b = P[ch[0]], P[ch[-1]]
        d = b - a
        L = float(np.linalg.norm(d))
        e = d / L
        y = L / SQ2
        if y >= k * (1 - 1e-13):
            P[ch] = a + d * (np.arange(k + 1) / k)[:, None]
            continue
        lo, hi = 0.0, math.pi / k           # sin(k f)/sin(f) falls from k to 0
        for _ in range(80):
            f = 0.5 * (lo + hi)
            if math.sin(k * f) / math.sin(f) > y:
                lo = f
            else:
                hi = f
        f = 0.5 * (lo + hi)
        nn = np.array([0.36, 0.48, 0.8])
        nn = nn - (nn @ e) * e
        if np.linalg.norm(nn) < 0.1:
            nn = np.array([0.8, -0.6, 0.0])
            nn = nn - (nn @ e) * e
        nn /= np.linalg.norm(nn)
        an = (np.arange(k) - (k - 1) / 2) * 2 * f
        steps = SQ2 * (np.cos(an)[:, None] * e + np.sin(an)[:, None] * nn)
        Q = a + np.concatenate([np.zeros((1, 3)), np.cumsum(steps, 0)])
        P[ch[1:-1]] = Q[1:-1]
    return P


def newton_motion(cl, nodes, cons, sy, a, tries=14):
    rs = np.random.default_rng(7)
    cand = []
    k = a.K.shape[1]
    if a.v is not None:
        cand.append(a.v)
    if k:
        for j in range(min(k, 4)):
            cand += [a.K[:, j], -a.K[:, j]]
        for _ in range(4 if sy.N > 150 else 40):
            cand.append(a.K @ rs.normal(size=k))
        if a.v is not None:
            for _ in range(3):
                r = a.K @ rs.normal(size=k)
                cand.append(a.v / np.linalg.norm(a.v) + 0.3 * r / np.linalg.norm(r))
    P0 = cl.P.astype(float)
    # A taut run of length L moved sideways by e is too long by only e^2/2L.  For
    # tiny e that hides below rounding and a rigid cluster would look flexible.
    # So a velocity counts only if the bodies can really follow it at a LARGE
    # amplitude (0.01 to 0.1): Newton must converge there, keep at least a tenth
    # of the relative displacement asked for, and e^2/2L must be at least 1000
    # times the Newton tolerance.  Only then smaller amplitudes are used, which
    # may be needed because long runs bow out far for little slack.
    tol = newton_tol(sy)
    J = sorted({c[2] for c in cons} | {c[4] for c in cons})[:300]
    owner = [{c[2]: c[1] for c in cons} | {c[4]: c[3] for c in cons}][0]
    jn = [(j, owner[j]) for j in J]
    for u in sorted(set(sy.e1) | set(sy.e2) | set(sy.var))[:60]:
        if nodes[u].rot:
            q = P0[nodes[u].balls]
            jn += [(nodes[u].balls[int(np.argmax(q @ np.array(w)))], u) for w in
                   ((1, .1, .01), (-1, .1, .01), (.1, 1, .01), (.1, -1, .01), (.1, .01, 1), (.1, .01, -1))]
    jb = np.array([j for j, _ in jn], int)
    C0 = P0[jb] - P0[jb].mean(0)

    def shape_change(Q):
        """largest displacement of the joints after the best rigid alignment"""
        Q = Q - Q.mean(0)
        U, _, Vt = np.linalg.svd(Q.T @ C0)
        U[:, 2] *= np.sign(np.linalg.det(U @ Vt))
        return float(np.sqrt(((Q @ (U @ Vt) - C0) ** 2).sum(1)).max())
    if sy.N <= 150:
        tries = 3 * tries
    for v in cand[:tries]:
        if late():
            return None
        # largest displacement of a ball for unit velocity
        big = 1e-12
        for u in sy.var:
            f = sy.off[u]
            vv = (v * a.sc)[f:f + (6 if nodes[u].rot else 3)]
            q = np.linalg.norm(vv[:3])
            if nodes[u].rot:
                q += np.linalg.norm(vv[3:]) * np.linalg.norm(
                    P0[nodes[u].balls] - np.array(nodes[u].c, float), axis=1).max()
            big = max(big, q)
        vj = np.zeros((len(jn), 3))
        for q, (j, u) in enumerate(jn):
            if u in sy.off:
                f = sy.off[u]
                vv = v * a.sc
                vj[q] = vv[f:f + 3]
                if nodes[u].rot:
                    vj[q] += np.cross(vv[f + 3:f + 6], P0[j] - np.array(nodes[u].c, float))
        ask = shape_change(P0[jb] + 0.01 / big * vj) / 0.01     # per unit amplitude
        if ask < 1e-4:
            continue
        top = None
        for amp in (0.1, 0.03, 0.01):
            st = newton(sy, a, v, amp / big)
            if st is not None:
                e = shape_change(place(cl, nodes, cons, st)[jb])
                if e >= 0.1 * ask * amp and e * e >= 2000 * tol * st[2]:
                    top = amp
                    break
        if top is None:
            continue
        for amp in (top, 0.3 * top, 0.1 * top, 1e-3, 1e-4, 1e-5):
            if late():
                return None
            fr = []
            for f in (1.0, 0.5, 0.25):
                st = newton(sy, a, v, f * amp / big)
                if st is None:
                    break
                P = place(cl, nodes, cons, st)
                dsp = float(np.abs(P - P0).max())
                if dsp > 0.15 or shape_change(P[jb]) < 0.1 * ask * f * amp:
                    break
                fr.append((f * amp, P))
            if len(fr) == 3:
                mv = np.argsort(-np.abs(fr[0][1] - P0).max(1))[:40]
                r = verify_motion(cl, fr[::-1], mv)
                if r:
                    return r
    return None


def ball_level_motion(cl):
    nodes = [Node([i], cl.pts[i], False) for i in range(cl.n)]
    cons = [(BAR, i, i, j, j, None) for i, j in zip(cl.I.tolist(), cl.J.tolist())]
    sy = System(nodes, cl.pts, cons, range(cl.n))
    a = analyse(sy)
    p = cl.P - cl.P.mean(0)
    B = np.zeros((sy.N, 6))
    for k in range(3):
        B[k::3, k] = 1
        B[:, 3 + k] = np.cross(np.eye(3)[k], p).ravel()
    B = np.linalg.svd(B, full_matrices=False)
    B = B[0][:, B[1] > 1e-9]                # rigid motions of the whole
    U, sv, _ = np.linalg.svd(a.K - B @ (B.T @ a.K), full_matrices=False)
    a.K = U[:, sv > 1e-6]
    if not a.K.shape[1]:
        return None
    return newton_motion(cl, nodes, cons, sy, a, tries=20)


# --------------------------------------------------------------------------
def decide(cl):
    if cl.n == 1:
        return "RIGID", "a single ball", None
    if cl.n == 2 and len(cl.I) == 1:
        return "RIGID", "two touching balls: their only distance is fixed", None
    r = easy_motions(cl)
    if r:
        return "FLEXIBLE", r[0], r[1]
    cl.seed()
    first = True
    while True:
        if cl.full():
            k = cl.log["tension_certificates"]
            return "RIGID", ("one body contains all balls (rules R0-R3%s; whole numbers only)" %
                             (", %d tension certificates R4" % k if k else "")), None
        if late():
            return "UNKNOWN", "time limit of the search reached", None
        nodes, home, cons = quotient(cl)
        info = "%d bodies, %d free joints, %d runs" % (
            sum(nd.rot for nd in nodes), sum(not nd.rot for nd in nodes), sum(c[0] == RUN for c in cons))
        if first:
            first = False
            r = hinge_lines(cl, cons)
            if r:
                return "FLEXIBLE", r[0], r[1]
        dof = sum(6 if nd.rot else 3 for nd in nodes)
        got = None
        if dof - 6 <= DMAX:
            got, sy, a = certify_set(cl, nodes, cons, range(len(nodes)))
            if not got and sy is None and dof <= DMAX and not nodes[0].rot:
                sy = System(nodes, cl.pts, cons, range(len(nodes)))
                a = analyse(sy)
            if not got and sy is not None:
                r = newton_motion(cl, nodes, cons, sy, a)
                if r:
                    return "FLEXIBLE", "bodies move, slack runs bow out (%s)" % info, r
        else:
            nb = [set() for _ in nodes]
            for c in cons:
                nb[c[1]].add(c[3])
                nb[c[3]].add(c[1])
            for u in range(len(nodes)):
                if not nodes[u].rot or late() or time.time() - T0 > 20:
                    break
                U = {u} | nb[u]
                if len(U) <= 40:
                    got = certify_set(cl, nodes, cons, U)[0]
                    if got:
                        break
        if got:
            cl.log["tension_certificates"] += 1
            big = max((u for u in got if nodes[u].rot), key=lambda u: nodes[u].size)
            body = cl.bodies[next(iter(cl.common(nodes[big].balls)))]
            cl.grow([i for u in got for i in nodes[u].balls], body)
            continue
        if cl.n <= 150:             # small: ball by ball, no bodies
            r = ball_level_motion(cl)
            if r:
                return "FLEXIBLE", "balls move along a solution of all contact equations (%s)" % info, r
        # one node moves, all others stand still
        inc = {}
        for c in cons:
            inc.setdefault(c[1], []).append(c)
            inc.setdefault(c[3], []).append(c)
        for u in range(len(nodes) - 1, -1, -1):
            if late():
                break
            sy = System(nodes, cl.pts, inc.get(u, []), [u])
            if sy.m == 0:
                continue
            a = analyse(sy)
            if a.v is None and not a.K.shape[1]:
                continue
            r = newton_motion(cl, nodes, cons, sy, a, tries=4)
            if r:
                return "FLEXIBLE", "one part of %d balls moves (%s)" % (nodes[u].size, info), r
        return "UNKNOWN", "neither a certificate nor a motion found (%s)" % info, None


def main(argv):
    res = {"verdict": "UNKNOWN", "n": None, "contacts": None, "min_sq_distance": None,
           "contact_histogram": None, "reason": ""}
    try:
        if len(argv) != 2:
            raise Invalid("usage: python check_rigid.py FILE.json")
        pts = read_points(argv[1])
        n = res["n"] = len(pts)
        o = pts[0]
        pts = [(p[0] - o[0], p[1] - o[1], p[2] - o[2]) for p in pts]
        if max(abs(c) for p in pts for c in p) > 10 ** 6:
            res["reason"] = "cluster wider than the supported 10^6"
        else:
            P = np.array(pts, dtype=np.int64)
            mn, I, J = all_pairs(P)
            res["min_sq_distance"] = mn
            res["contacts"] = int(len(I))
            deg = np.bincount(np.concatenate([I, J]).astype(int), minlength=n)
            res["contact_histogram"] = {str(k): int(v) for k, v in enumerate(np.bincount(deg))}
            if mn is not None and mn < 2:
                raise Invalid("two balls overlap (squared distance %d < 2)" % mn)
            cl = Cluster(pts, I, J)
            cl.P = P
            v, why, mot = decide(cl)
            res["reason"] = why
            if mot:
                res["motion_check"] = mot
            res["verdict"] = v
    except Invalid as e:
        res["verdict"], res["reason"] = "INVALID", str(e)
    except BaseException as e:
        res["verdict"], res["reason"] = "UNKNOWN", "internal error %s: %s" % (type(e).__name__, str(e)[:200])
    res["seconds"] = round(time.time() - T0, 2)
    print(json.dumps(res))
    return {"RIGID": 0, "FLEXIBLE": 1}.get(res["verdict"], 2)


if __name__ == "__main__":
    sys.exit(main(sys.argv))
