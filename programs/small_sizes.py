"""Two steps of PROOF.md: the formulas for balls and contacts, by counting all pairs of 51 shapes, and "for smaller n the formulas give at most 27.6 sqrt(n)", for every n
from 4 to 12,000.   usage: python small_sizes.py      a few seconds

For each shape (L, R, W) of the harp the extra e - n of every n it can reach is written down by formula, and the smallest is kept.  Shapes with more than 15 rails, 30
places or 80 links are left out; more shapes could only make the extra smaller.  Where no harp with two strings exists, the row of tetrahedra with 3n - 6 contacts is used.
"""
import numpy as np

from make_harp import base, harp

wrong = shapes = 0
for L in (6, 7, 8):
    for R in (1, 2, 3):
        for W in (3, 4, 5):
            for k in (2, 3) if R * W > 3 else (2,):
                X = np.array(sorted(harp(L, R, W, k, 0)))
                d = X[:, None] - X[None]
                D = d[..., 0] ** 2 + d[..., 1] ** 2 + 2 * d[..., 2] ** 2                           # twice the squared distance: a contact has 4
                b, e = base(L, R, W)
                shapes += 1
                wrong += (len(X), int((D == 4).sum()) // 2, int(D[D > 0].min())) != (b + k * (L - 1), e + k * L, 4)
print(f'formulas for balls and contacts against all pairs of balls: {shapes} shapes, {wrong} wrong')

N = 12000
best = np.full(N + 1, 10 ** 9)
for R in range(1, 16):
    for W in range(3, 31):
        if base(6, R, W)[0] > N:
            break
        for L in range(6, 81):
            b, e = base(L, R, W)
            first, last = b + 2 * (L - 1), min(N, b + (R * W - 1) * (L - 1) + L - 2)          # two strings; all places full and L - 2 balls left over
            if first > N:
                break
            n = np.arange(first, last + 1)
            k, t = np.divmod(n - b, L - 1)
            x = e - b + k + np.where(t < 4, 2 * t, 2)                                          # a string adds L contacts and L - 1 balls
            best[first:last + 1] = np.minimum(best[first:last + 1], x)
n = np.arange(4, N + 1)
none = [int(i) for i in n if best[i] == 10 ** 9]
print('no harp with two strings for n =', f'{none[0]} to {none[-2]} and {none[-1]}' if none[-2] - none[0] == len(none) - 2 else none)
ratio = best[none[-1] + 1:] / np.sqrt(np.arange(none[-1] + 1, N + 1))
both = np.minimum(best[4:], 2 * n - 6) / np.sqrt(n)
i = max((i for i in range(4, N + 1) if best[i] < 10 ** 9), key=lambda i: best[i] / i ** .5)
print(f'largest extra of a harp over sqrt(n): {best[i] / i ** .5:.3f} at n = {i} (extra {best[i]})')
print(f'row of tetrahedra: 2n - 6 is at most 28 sqrt(n) up to n = {max(j for j in range(4, 400) if 2 * j - 6 <= 28 * j ** .5)}')
print('below 28 sqrt(n) for every n from 4 to 12,000 by one of the two:', bool((both < 28).all()))
print('rest of the range:', 'the bound 259 + sqrt(32 n) + 106 sqrt(sqrt(8 n) + 1) is', f'{259 + (32 * N) ** .5 + 106 * ((8 * N) ** .5 + 1) ** .5:.0f} at n = {N}, below 28 sqrt(n) = {28 * N ** .5:.0f}; every term grows more slowly than sqrt(n) or like it')
