"""Independent check of a cluster of touching balls.  It reads only the list of points and knows nothing of how they were built.

1. Every pair of balls in whole numbers: no overlap, contacts counted, both counts and the state as foretold in the table expected.txt.
2. LOCKED is shown by rules that hold for every motion that keeps the contacts (a set of balls whose mutual distances cannot change is a body):
     start     three balls that touch each other are a body; so are the six balls of a regular octahedron (no first-order motion, computed in
               exact fractions each time this program runs);
     three     a ball that touches three balls of a body belongs to it (a line meets a sphere at most twice, so the three are not in line; the ball
               has at most two places and cannot jump);
     string    a straight run of touching balls between two balls of a body belongs to it (already as long as it can be, so it stays straight).
   A small cluster (at most 30 balls) that the rules do not finish gets the exact second-order test: every first-order motion is stopped by one set
   of balanced forces (Connelly and Whiteley 1996).
3. LOOSE is shown by a motion written out ball by ball: every contact kept to 1e-10, every other pair still apart, some distance changed.
4. For a locked cluster the lower bound 4n <= 9x^2 + 2x + 1 with x = contacts - n, and the cut test: in many directions, every plane with junction
   balls (three contacts or more) on both sides and none on it cuts a contact between two junction balls.
5. A second opinion: check_rigid.py, written by another AI session from the definitions alone, must say the same.  It reads clusters on the lattice
   only; for the published ten-ball cluster the output says that it was not asked.
6. The check must be able to say no: with one string ball taken away the same cluster must come out loose.

Tightened on 2026-12-24 after a hostile review by another AI session: large coordinates are refused (64-bit squares would wrap round), the foretold
numbers come from the table and not from the judged file, and a motion must also hold at a thousandth of a ball, where a first-order one fails.

usage: python check_harp.py CLUSTER.json KIND BALLS     KIND and BALLS name the row of expected.txt that the cluster must match
       python check_harp.py CLUSTER.json                any cluster: says locked, loose or undecided, and tests the lower bound
"""
import itertools
import json
import subprocess
import sys
from fractions import Fraction as F
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
raw = open(sys.argv[1], 'rb').read()
problems, facts = [], {}


def finish(verdict, why):
    print(json.dumps({'verdict': verdict, 'why': why, 'problems': problems} | facts))
    sys.exit({'PASS': 0, 'FAIL': 1}.get(verdict, 2))


def pairs(P, D):
    """Smallest squared distance and the pairs at exactly D, all pairs compared in whole numbers."""
    low, hit = None, []
    for i in range(0, len(P) - 1, 256):
        d = ((P[i:i + 256, None, :] - P[None, i:, :]) ** 2).sum(-1)
        d[np.tril_indices(d.shape[0], 0, d.shape[1])] = 1 << 60
        low = int(d.min()) if low is None else min(low, int(d.min()))
        a, b = np.nonzero(d == D)
        hit.append(np.stack([a + i, b + i], 1))
    return low, np.concatenate(hit)


def neighbours(n, E):
    N = [set() for _ in range(n)]
    for a, b in E:
        N[a].add(int(b)), N[b].add(int(a))
    return N


def body(P, N, seed, where):
    """Everything the three rules tie to three balls that touch each other."""
    inside, stack = set(seed), list(seed)
    while stack:
        x = stack.pop()
        for y in N[x]:
            if y in inside:
                continue
            if len(N[y] & inside) >= 3:
                inside.add(y), stack.append(y)
                continue
            step, run, z = P[y] - P[x], [], y                      # follow the straight line of touching balls that starts here
            while z is not None and z not in inside:
                run.append(z)
                nxt = where.get(tuple((P[z] + step).tolist()))
                z = nxt if nxt in N[z] else None
            if z is not None:
                inside.update(run), stack.extend(run)
    return inside


def seeds(P, N):
    """Octahedra first, then triangles."""
    for a in range(len(P)):
        for z in {z for b in N[a] for z in N[b]} - N[a]:
            mid = N[a] & N[z]
            if a < z and len(mid) == 4 and all(len(N[b] & mid) == 2 for b in mid):
                yield frozenset(mid | {a, z})
    for a in range(len(P)):
        for b in N[a]:
            yield from (frozenset((a, b, c)) for c in N[a] & N[b] if a < b < c)


def bodies(P, N, D):
    """Largest body first."""
    where, out, sound = {tuple(p): i for i, p in enumerate(P.tolist())}, [], None
    for t in seeds(P, N):
        if any(t <= B for B in out):
            continue
        if len(t) == 6 and sound is None:                          # once per cluster: an octahedron has no first-order motion
            Q = P[sorted(t)]
            sound = second_order(Q, pairs(Q, D)[1], D) == (True, {'first_order_motions': 0})
        if len(t) == 6 and not sound:
            continue
        B = body(P, N, t, where)
        if len(B) > 3:
            out = [C for C in out if not C <= B] + [B]
        if len(B) == len(P):
            return [B]
    return sorted(out, key=len, reverse=True)


def second_order(P, E, D):
    """Exact test for a small cluster: a stress that is positive on every first-order motion.  True, or a reason."""
    n = len(P)
    rows = []
    for a, b in E:
        r = [F(0)] * (3 * n)
        for c in range(3):
            r[3 * a + c], r[3 * b + c] = F(int(P[a][c] - P[b][c])), F(int(P[b][c] - P[a][c]))
        rows.append(r)

    def null(M, k):                                                # basis of the solutions of M x = 0
        M, piv = [r[:] for r in M], []
        for c in range(k):
            i = next((i for i in range(len(piv), len(M)) if M[i][c] != 0), None)
            if i is None:
                continue
            j = len(piv)
            M[j], M[i] = M[i], M[j]
            M[j] = [x / M[j][c] for x in M[j]]
            for i in range(len(M)):
                if i != j and M[i][c] != 0:
                    f = M[i][c]
                    M[i] = [x - f * y for x, y in zip(M[i], M[j])]
            piv.append(c)
        out = []
        for c in (c for c in range(k) if c not in piv):
            v = [F(0)] * k
            v[c] = F(1)
            for j, q in enumerate(piv):
                v[q] = -M[j][c]
            out.append(v)
        return out

    # hold one touching triangle still: its first ball, its second along the line, its third in the plane (six conditions)
    a, b, c = next((a, b, c) for a, b in E for c in range(n) if [a, c] in E.tolist() and [b, c] in E.tolist() or [c, a] in E.tolist() and [c, b] in E.tolist())
    u, v = P[b] - P[a], P[c] - P[a]
    w = np.cross(u, v)
    s = np.cross(w, u)
    hold = [[F(int(k == 3 * a + i)) for k in range(3 * n)] for i in range(3)]
    for ball, vec in ((b, s), (b, w), (c, w)):
        hold.append([F(int(vec[k - 3 * ball])) if 3 * ball <= k < 3 * ball + 3 else F(0) for k in range(3 * n)])
    flex = null(rows + hold, 3 * n)
    if not flex:
        return True, {'first_order_motions': 0}
    stress = null([list(col) for col in zip(*rows)], len(rows))
    if len(stress) != 1:
        return False, f'{len(stress)} independent stresses, the test handles one'
    om = stress[0]
    G = [[sum(o * sum((x[3 * a + c] - x[3 * b + c]) * (y[3 * a + c] - y[3 * b + c]) for c in range(3)) for o, (a, b) in zip(om, E)) for y in flex] for x in flex]

    def minors(M):
        det = lambda M: M[0][0] if len(M) == 1 else sum((-1) ** j * M[0][j] * det([r[:j] + r[j + 1:] for r in M[1:]]) for j in range(len(M)))
        return [det([r[:k] for r in M[:k]]) for k in range(1, len(M) + 1)]
    ok = any(all(m > 0 for m in minors([[s * x for x in r] for r in G])) for s in (1, -1))
    return ok, {'first_order_motions': len(flex), 'independent_stresses': 1} if ok else 'the stress is not definite on the first-order motions'


def bow(a, b, links, side, step):
    """Balls of a string of equal links, slightly too long for its two ends: on a circle, bending towards `side`."""
    chord = np.linalg.norm(b - a)
    lo, hi = 0.0, 0.5 / links
    for _ in range(200):                                           # chord = step sin(links h) / sin(h), h half the turn from link to link
        h = (lo + hi) / 2
        lo, hi = (h, hi) if step * np.sin(links * h) / np.sin(h) > chord else (lo, h)
    e = (b - a) / chord
    f = side - (side @ e) * e
    f /= np.linalg.norm(f)
    ang = (links - 1 - 2 * np.arange(links)) * h
    return a + np.cumsum(step * (np.cos(ang)[:, None] * e + np.sin(ang)[:, None] * f), 0)[:-1]


def motion(P, N, B, D):
    """A motion of a loose cluster, as a function of its size s, or None."""
    n, X = len(P), P.astype(float)
    k = next((i for i in range(n) if len(N[i]) < 2), None)
    if k is not None:                                              # a ball with one contact rolls, away from everything else
        def roll(s):
            Y = X.copy()
            if not N[k]:
                Y[k] += s
                return Y
            c = X[next(iter(N[k]))]
            r = X[k] - c
            t = np.cross(r, [0.31, 0.57, -0.76])
            Y[k] = c + np.cos(s) * r + np.sin(s) * t / np.linalg.norm(t) * np.linalg.norm(r)
            return Y
        return 'a ball with one contact rolls', roll
    if len(B) < 2:
        return None
    A, U = B[0], B[1]
    touch = [(a, b) for a in A for b in N[a] & U]
    where = {tuple(p): i for i, p in enumerate(P.tolist())}
    strings, seen = [], set()
    for a in A:                                                    # straight strings from one body to the other
        for y in N[a] - A - U:
            if y in seen:
                continue
            step, run = P[y] - P[a], [y]
            while len(N[run[-1]]) == 2 and run[-1] not in U:
                z = where.get(tuple((P[run[-1]] + step).tolist()))
                if z is None:
                    return None
                run.append(z)
            if run[-1] in A:
                continue
            if run[-1] not in U:
                return None
            strings.append((a, run[:-1], run[-1]))
            seen.update(run)
    if len(A) + len(U) + sum(len(r) for _, r, _ in strings) != n or len(touch) > 1:
        return None
    W = np.array([X[b] - X[a] for a, _, b in strings])
    up = sorted(U)
    side = np.array([0.0, 0.0, 1.0])
    if not touch:                                                  # nothing but strings: push the second body towards the first
        d = W.sum(0) / np.linalg.norm(W.sum(0))
        if (W @ d).min() <= 0:
            return None
        name, place = 'pushed together along the strings', lambda s: X[up] - s * d
    else:                                                          # one contact: tilt the second body about its ball there
        t = X[touch[0][1]]
        M = np.cross(X[[b for _, _, b in strings]] - t, W)
        e = -M.sum(0) / np.linalg.norm(M.sum(0))
        for _ in range(2000):
            j = int((M @ e).argmax())
            if (M @ e)[j] < 0:
                break
            e -= M[j] / np.linalg.norm(M[j])
            e /= np.linalg.norm(e)
        if (M @ e).max() >= 0:
            return None

        def place(s):
            r = X[up] - t
            return t + r * np.cos(s) + np.cross(e, r) * np.sin(s) + np.outer(r @ e, e) * (1 - np.cos(s))
        name = 'tilted about the single contact'

    def move(s):
        Y = X.copy()
        Y[up] = place(s)
        for a, run, b in strings:
            Y[run] = bow(Y[a], Y[b], len(run) + 1, side, D ** 0.5)
        return Y
    return name, move


def shown(P, E, D, move):
    """The motion checked ball by ball at three sizes."""
    X, away = P.astype(float), 0.0
    key = np.sort(E[:, 0] * len(P) + E[:, 1])
    for s in (1e-7, 1e-5, 1e-3):
        Y = move(s)
        off = np.abs(((Y[E[:, 0]] - Y[E[:, 1]]) ** 2).sum(1) - D).max()
        if off > 1e-10:
            return f'a contact changes by {off:.1e}'
        for i in range(0, len(P) - 1, 256):
            d = ((Y[i:i + 256, None, :] - Y[None, i:, :]) ** 2).sum(-1)
            a, b = np.nonzero(d < D * 1.02)
            keep = b > a
            a, b = a[keep] + i, b[keep] + i
            if not np.isin(a * len(P) + b, key).all():
                return 'two balls that did not touch come too close'
        q = [0, len(P) // 3, len(P) // 2, len(P) - 1]
        far = np.abs(np.linalg.norm(Y[:, None] - Y[None, q], axis=2) - np.linalg.norm(X[:, None] - X[None, q], axis=2)).max()
        away = max(away, far)
    return '' if away > 1e-8 else 'nothing moves'


def plane_gaps(P, N, E):
    """Directions in which some plane separates junction balls without cutting a contact between two of them."""
    J = np.array([i for i in range(len(P)) if len(N[i]) >= 3])
    isj = np.zeros(len(P), bool)
    isj[J] = True
    C = E[isj[E[:, 0]] & isj[E[:, 1]]]
    rng = np.random.default_rng(1)
    dirs = [d for d in itertools.product((-1, 0, 1), repeat=3) if any(d)] + rng.integers(-9, 10, (200, 3)).tolist()
    bad = 0
    for d in dirs:
        if not any(d):
            continue
        h = P @ np.array(d)
        iv = np.sort(np.stack([h[C[:, 0]], h[C[:, 1]]], 1), 1)
        iv = np.concatenate([iv, np.stack([h[J], h[J]], 1)])
        iv = iv[np.argsort(iv[:, 0])]
        reach = np.maximum.accumulate(iv[:, 1])
        bad += bool((iv[1:, 0] > reach[:-1]).any())
    return bad, len(dirs)


def judge(P, D):
    """'locked' or 'loose' with the reason, or '' when neither could be shown."""
    low, E = pairs(P, D)
    N = neighbours(len(P), E)
    B = bodies(P, N, D)
    if B and len(B[0]) == len(P):
        return 'locked', 'by the three rules', low, E, N
    if len(P) <= 30:
        ok, why = second_order(P, E, D)
        if ok:
            facts['second_order'] = why
            return 'locked', 'by the exact second-order test', low, E, N
    m = motion(P, N, B, D)
    if m is None:
        return '', 'neither shown locked nor loose', low, E, N
    wrong = shown(P, E, D, m[1])
    return ('', wrong, low, E, N) if wrong else ('loose', m[0], low, E, N)


def frozen(kind, wanted):
    """The row of the table: balls, contacts, state."""
    for line in (HERE / 'expected.txt').read_text(encoding='utf-8').splitlines():
        w = line.split()
        if len(w) >= 5 and w[0] == kind and w[1] == str(wanted):
            return int(w[2]), int(w[3]), w[4]


def main():
    r, kind = json.loads(raw), sys.argv[2] if len(sys.argv) > 3 else ''
    if not all(type(x) is int for p in r['points'] for x in p) or any(len(p) != 3 for p in r['points']):
        finish('FAIL', 'a coordinate is not a whole number')
    if max(abs(x) for p in r['points'] for x in p) > 2 ** 29:
        finish('INCONCLUSIVE', 'coordinates too large for exact 64-bit squares')
    row = frozen(kind, sys.argv[3]) if kind else None
    if kind and row is None:
        finish('INCONCLUSIVE', 'this row is not in expected.txt')
    P, D = np.array(r['points'], np.int64), r['contact']
    n = len(P)
    state, how, low, E, N = judge(P, D)
    x = len(E) - n
    facts.update(balls=n, contacts=len(E), smallest_squared_distance_over_contact=round(low / D, 4), state=state, how=how)
    if low < D:
        problems.append('two balls overlap')
    if row and ((n, len(E)) != row[:2] or (r['balls'], r['contacts']) != row[:2] or r['rigid'] != (row[2] == 'locked')):
        problems.append(f'counted {n} balls and {len(E)} contacts, the table says {row[0]} and {row[1]}, the file {r["balls"]} and {r["contacts"]}')
    if not state:
        finish('INCONCLUSIVE', how)
    if row and state != row[2]:
        problems.append(f'{state}, foretold {row[2]}')
    if state == 'locked':
        facts['bound_needs_extra_of'] = next(y for y in range(1, n) if 4 * n <= 9 * y * y + 2 * y + 1)
        if 4 * n > 9 * x * x + 2 * x + 1:
            problems.append('a locked cluster below the lower bound')
        gaps, tried = plane_gaps(P, N, E)
        facts['directions_tried'] = tried
        if gaps:
            problems.append(f'in {gaps} directions a plane cuts strings only, yet the cluster is locked')
    if D == 2:
        o = subprocess.run([sys.executable, '-X', 'utf8', str(HERE / 'check_rigid.py'), sys.argv[1]], capture_output=True, text=True)
        said = {0: 'locked', 1: 'loose'}.get(o.returncode, '')
        facts['second_opinion'] = o.stdout.strip()[:160]
        if said and said != state:
            problems.append(f'the second program says {said}')
        elif not said:
            finish('INCONCLUSIVE', 'the second program could not decide')
    else:
        facts['second_opinion'] = 'not asked: the second program reads clusters on the lattice only'
    if state == 'locked' and kind == 'harp':                # control: the same cluster without one string ball
        k = next(i for i in range(n) if len(N[i]) == 2 and all(len(N[j]) == 2 for j in N[i]))
        c = judge(np.delete(P, k, 0), D)[0]
        facts['one_string_ball_less'] = c
        if c != 'loose':
            finish('INCONCLUSIVE', 'the check does not notice a missing string ball')
    finish('FAIL' if problems else 'PASS', f'{kind or "cluster"}: {n} balls, {len(E)} contacts, {state} {how}' + (f'; {problems}' if problems else ''))


if __name__ == '__main__':
    main()
