"""Build a cluster of touching balls: how few contacts lock n equal balls?   The table of what must come out is expected.txt.

A harp: two flat frames held apart by one thin rod, rows of balls strung across both frames (rails), and long straight strings of balls from the
rails of one frame to the rails of the other.  A string costs one contact more than it has balls; everything else is overhead.

Sites are written (p, q, c), all three even or all three odd.  Squared distance = (dp^2 + dq^2) / 2 + dc^2, never below 2 for two different sites,
and exactly 2 for the twelve steps (+-2,0,0), (0,+-2,0), (+-1,+-1,+-1).  In ordinary axes a = (p+q)/2, b = (p-q)/2, c: whole numbers.

usage: python make_harp.py BALLS OUT.json [KIND]      KIND is one of KINDS below, a harp if nothing is said
writes {"contact": squared distance of a contact, "points": [[a, b, c], ...], "balls": n, "contacts": from the formula, "rigid": foretold, "shape": {...}}
"""
import json
import sys

KINDS = ('harp', 'short_string', 'strut_is_string', 'one_contact', 'block', 'ten_balls')
# The published ten-ball cluster (arXiv 1407.3285, figure 1, left), rebuilt from its description: a square pyramid, three tetrahedra in a row on one
# side face, a tetrahedron on the opposite side face, and a tenth ball in the plane of the three balls it touches.  Contact: squared distance 162.
TEN = [(0, 0, 0), (9, 9, 0), (9, 0, 9), (9, -9, 0), (9, 0, -9), (0, 9, 9), (-3, 12, -3), (-11, 5, 4), (0, -9, -9), (-11, -4, -5)]


def box(P, Q, C):
    """All sites inside a box, ends included."""
    return {(p, q, c) for p in range(P[0], P[1] + 1) for q in range(Q[0], Q[1] + 1) if (p - q) % 2 == 0 for c in range(C[0], C[1] + 1) if (p - c) % 2 == 0}


def base(L, R, W):
    """Balls and contacts of the frames, the rod and the rails, by formula.  L: links in a string; R: rails in a frame; W: string places on a rail."""
    return 58 + 4 * L + 34 * R + 16 * W + 4 * R * W, 189 + 12 * L + 108 * R + 48 * W + 4 * R * W


def rest(t):
    """Contacts that t further balls bring: single balls on the frame (three contacts each), or a short string that ends on a cross-piece."""
    return 3 * t if t < 4 else t + 2


def plan(n):
    """The harp with exactly n balls and the fewest contacts, by formula alone."""
    best = None
    for R in range(1, 40):
        for W in range(3, 40):
            for L in range(6, 400):
                b, e = base(L, R, W)
                k, t = divmod(n - b, L - 1)
                if k < 2:                                          # the frames alone use the balls up; longer ones do so all the more
                    break
                if k <= R * W - 1:
                    x = e + k * L + rest(t)
                    if best is None or x < best[0]:
                        best = x, L, R, W, k, t
    return best


def harp(L, R, W, k, t):
    far, top = 4 * W + 4, 2 + 2 * R
    S = box((-3, 2 * L + 3), (-3, 0), (0, 1))                                                            # the rod, through both frames
    for P in ((-3, 0), (2 * L, 2 * L + 3)):
        S |= box(P, (-3, 0), (0, top)) | box(P, (far, far + 3), (0, top)) | box(P, (-3, far + 3), (0, 1))
    S |= {(p, q, c) for p in (0, 2 * L) for q in range(2, far, 2) for c in range(4, top + 1, 2)}         # rails
    places = [(4 * j, c) for c in range(4, top + 1, 2) for j in range(1, W + 1) if (j, c) != (2, 4)]     # one place stays empty
    S |= {(p, q, c) for q, c in places[:k] for p in range(2, 2 * L, 2)}                                  # strings
    if t < 4:
        S |= set([(-4, 0, 0), (-4, 4, 0), (-4, 8, 0)][:t])                                      # single balls
    else:
        r = t - 3                                                                                        # a short string in the empty place
        S |= {(p, 8, 4) for p in range(2, 2 * r + 1, 2)} | {(2 * r + 2, q, 4) for q in (6, 8, 10)}       # and its cross-piece
    return S


def main():
    n, kind = int(sys.argv[1]), sys.argv[3] if len(sys.argv) > 3 else 'harp'
    if kind not in KINDS:
        sys.exit(f'KIND is one of {KINDS}')
    out = {'contact': 2, 'rigid': kind in ('harp', 'block', 'ten_balls'), 'shape': {}}
    if kind == 'ten_balls':
        out.update(contact=162, points=[list(x) for x in TEN], balls=10, contacts=23)
    elif kind == 'block':                                                                                # a solid cube with m sites along each edge
        m = round(n ** (1 / 3) * 4 ** (1 / 3))
        m += m % 2
        S, h = box((0, m - 1), (0, m - 1), (0, m - 1)), m // 2
        out.update(balls=2 * h ** 3, contacts=4 * (h - 1) * h ** 2 + (m - 1) ** 3)
    else:
        shape = plan(n)
        if shape is None:
            sys.exit(f'no harp with two strings has {n} balls: they start at 186, and 191 is missing. PROOF.md uses a row of tetrahedra there.')
        e, L, R, W, k, t = shape
        if kind != 'harp':                                                                               # broken harps have full strings only
            n, e, t = n - t, e - rest(t), 0
        S = harp(L, R, W, k, t)
        out['shape'] = {'links': L, 'rails': R, 'places': W, 'strings': k, 'further': t}
        if kind == 'short_string':                                                                       # one ball of the first string is missing
            S.remove((2 * (L // 2), 4, 4))
            n, e = n - 1, e - 2
        if kind == 'strut_is_string':                                                                    # one straight string instead of the rod
            S = {s for s in S if not (0 < s[0] < 2 * L and s[1] <= 0)} | {(x, 0, 0) for x in range(2, 2 * L, 2)}
            n, e = n - (4 * L - 2) + (L - 1), e - (12 * L + 7) + L
        if kind == 'one_contact':                                                                        # the rod touches the far frame in one place
            S -= {(2 * L - 1, -3, 1), (2 * L - 1, -1, 1), (2 * L, -2, 0)}
            n, e = n - 3, e - 19
        out.update(balls=n, contacts=e)
    if 'points' not in out:
        out['points'] = [[(a + b) // 2, (a - b) // 2, c] for a, b, c in sorted(S)]
    json.dump(out, open(sys.argv[2], 'w', encoding='utf-8'), separators=(',', ':'))
    print(json.dumps({x: y for x, y in out.items() if x != 'points'}))


if __name__ == '__main__':
    main()
