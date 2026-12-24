# Proof of both bounds

AI-generated (model: Claude Opus 5.6, by Anthropic), 2026-12-24. Not peer reviewed, not checked by a proof assistant. No person has checked it.

**Theorem.** Let C(n) be the smallest number of contacts in a locked cluster of n equal hard balls. For every n ≥ 4

    n + (√(36n − 8) − 1) / 9   ≤   C(n)   ≤   n + 28 √n,        and for large n    C(n) ≤ n + 4√2 √n + O(n^¼).

## Words

Balls have diameter 1 and centres p₁ … pₙ in ordinary space, no two centres closer than 1. A **contact** is a pair at distance exactly 1. A **motion** is
continuous, keeps every contact at distance 1 and never lets a pair come closer than 1. The cluster is **locked** if in every motion all distances stay the
same. (So contacts may roll and turn, but they never open. This is the model of sticky balls, not the one of jammed packings, where contacts may open.)

Pairs that do not touch have a gap, and there are finitely many pairs, so **any small motion that keeps the contacts is allowed** (*).
Let e be the number of contacts and x = e − n the **extra**.

## Lower bound

**1. In a locked cluster every ball has at least two contacts.** A ball without contacts can be shifted. A ball with one contact can roll on its
neighbour while all else rests. By (*) both are motions, and the distance to a third ball changes.

**2. A ball with exactly two contacts sits exactly between its two neighbours.** Say p touches only q and r and does not lie on the line through
them. Then p can turn about that line while all else rests. The distance to every ball off the line changes. If all the other balls (at least
three) lie on the line, then no ball fits between q and r, because they are less than 2 apart, so some end ball of the row is neither q nor r; it
touches at most one ball, against step 1.

**3. Strings.** Call balls with three or more contacts **junctions**; let v be their number. From a ball with two contacts, step 2 leads on in a
straight line both ways, and since the cluster is finite each way ends at a junction. So all other balls lie in straight **strings**: j inner balls
between two junctions at distance j + 1. Let m be the number of strings. Junctions with the contacts between them form a graph with c pieces; it
has at least v − c contacts. Counting contacts gives x = (contacts between junctions) + m − v, hence **m ≤ x + c**. Summing (contacts − 2) over all
balls gives 2x, and each junction contributes at least 1, hence **v ≤ 2x**. In particular x ≥ 1, because there is at least one junction.

**4. The cut test: no string is longer than v − c.** Take a string from junction a to junction b, of length ℓ and direction u. Seen along u, a
piece with vᵢ junctions is at most vᵢ − 1 long, because it hangs together by contacts of length 1. If ℓ were larger than v − c, the pieces
could not cover the stretch from a to b. Some plane perpendicular to u would lie between a and b, meet no ball centre and no piece, and so
be crossed by strings only. Move all junctions on b's side by a small distance s towards a, along with the strings that have both ends there. A
crossing string whose ends differ by w (with w·u > 0) now has its ends at distance √(|w|² − 2s w·u + s²) < |w|. It has slack and can bow out
sideways, as a circular arc, with all its contacts kept. By (*) this is a motion, and it brings a and b closer. The cluster was not locked.

**5. Count.** If there is a string, then every string has at most v − c − 1 inner balls, so n = v + (inner balls) ≤ v + (x + c)(v − c − 1) ≤ 2x + (x + c)(2x − c − 1).
The two factors add up to 3x − 1, so their product is at most ((3x − 1)/2)², and

    4n ≤ 8x + (3x − 1)² = 9x² + 2x + 1.

Without strings n = v ≤ 2x, and the same inequality holds because 9x² + 2x + 1 − 8x = (3x − 1)² ≥ 0. Solving for x gives the lower bound. ∎

That the balls are hard matters only in (*), where gaps survive a small push, and at the end of step 2, where no ball fits between q and r. No forces or second-order conditions are used.

**The same bound for frames of equal bars.** Take n ≥ 4 different points in space joined by bars of length 1, bars may cross and points may come close, and call the
frame rigid if every continuous motion that keeps the bars keeps all distances. If it is rigid, it has at least n + (√(36n − 8) − 1)/9 bars. Only the end of step 2 changes: if all other
points lie on the line through q and r, an end point of the row has at most one neighbour in the row, so by step 1 both ends are joined to p, and the ends are q and r. A
point strictly between them would need neighbours one unit away on both sides, which do not fit into a stretch shorter than 2. So there is none, and n = 3. The harps and
the row of tetrahedra below are rigid as frames too, because rules (a) to (c) never use that balls are hard. So both bounds hold for frames, for every n ≥ 4.

## Upper bound: the harp

![A harp of 333 balls](clusters/harp_333.svg)

**Places.** Whole numbers (p, q, c), all even or all odd, with squared distance (dp² + dq²)/2 + dc². Different places are never closer than √2,
which is the ball diameter in this section, and exactly the twelve steps (±2,0,0), (0,±2,0), (±1,±1,±1) are contacts. This is the face-centred cubic
packing. A solid box means all places in a box. For L ≥ 6 links, R ≥ 1 rails, W ≥ 3 string places, with far = 4W + 4 and top = 2R + 2:

| part | places |
|---|---|
| rod | box p from −3 to 2L+3, q from −3 to 0, c = 0, 1 |
| near frame | boxes with p from −3 to 0: posts (q from −3 to 0) and (q from far to far+3), c from 0 to top; beam q from −3 to far+3, c = 0, 1 |
| far frame | the same with p from 2L to 2L+3 |
| rails | p = 0 and p = 2L, q = 2, 4, …, far−2, c = 4, 6, …, top |
| strings | k, with 2 ≤ k ≤ RW − 1, of the places q = 4, 8, …, 4W on the rails c = 4, …, top, except (8, 4), rail c = 4 first; p = 2, 4, …, 2L−2 |

**Locked, for every size.** In any motion call a set of balls a body if its mutual distances stay fixed.
(a) A regular octahedron is a body: it has no first-order motion (12 contacts, exact rank 12), and a frame without first-order motions has none at all.
(b) A ball that touches three balls of a body
belongs to it: the three lie on a sphere, so not on a line, and a ball at fixed distances from them has at most two places and cannot jump from one to the other. (c) A straight run of
touching balls between two balls of a body belongs to it: it is as long as it can be.

- *Posts.* The four balls of an even layer (p, q ∈ {−2, 0}) and the middle balls (−1, −1) of the layers above and below are an octahedron. From a full even
  layer the next odd layer follows by (b) in the order (−1,−1), (−3,−1), (−1,−3), (−3,−3), and from a full odd layer the next even one in the order (−2,−2),
  (0,−2), (−2,0), (0,0); each ball touches at least three earlier ones. The same downwards. The other three posts are mirror images.
- *Rod.* Rows A = (p, 0, 0), B = (p, −2, 0) with p even and C = (p, −1, 1), D = (p, −3, 1) with p odd. The post contains a full piece. After row
  position 2i come C and D at 2i + 1 and then B and A at 2i + 2, each touching three earlier balls. Beams are the same rod with p and q exchanged.
- So near post → rod and near beam → far post, second near post, far beam → the last post. Rails hang between posts and strings between rails, both by (c).

**Count.** With k strings the balls and contacts are

    n = 58 + 4L + 34R + 16W + 4RW + k(L − 1),      e = 189 + 12L + 108R + 48W + 4RW + kL,      x = 131 + 8L + 74R + 32W + k.

Every part is a solid box or a straight row, so one step more in L, R, W or k always adds the same number of balls and contacts while the other three stay fixed. (Which places the k strings take does not matter:
two places are at least two ball diameters apart, so an inner ball of a string touches only its two neighbours in the string, and every string adds L − 1 balls and L contacts.) Both numbers are therefore linear in
each of the four separately, and two values of each settle them. `programs/small_sizes.py` counts all pairs for L = 6, 7, 8, R = 1, 2, 3, W = 3, 4, 5 and k = 2, 3.

**Every n.** Let t ≤ L − 2 balls be left over. For t ≤ 3 put them at (−4, 0, 0), (−4, 4, 0), (−4, 8, 0): three contacts each. For t ≥ 4 use the empty
place (8, 4): a cross-piece (2r+2, 6, 4), (2r+2, 8, 4), (2r+2, 10, 4) between the two neighbouring strings, and a short string (2, 8, 4) … (2r, 8, 4) from the rail to
its middle ball, r = t − 3. Both are locked by (c), and they bring t + 2 contacts. So leftovers raise x by at most 6.

**Size of the extra.** Take L − 1 = ⌈√(n/8)⌉. Then k ≤ √(8n), and R = W = ⌈√(√(8n) + 1)⌉ gives enough places (for n > 12,000 the frames alone take less than
a quarter of the balls, so k ≥ 2), and
x ≤ 8L + k + O(n^¼) = 4√2 √n + O(n^¼). With all terms kept, x ≤ 259 + 5.66 √n + 106 √(√(8n) + 1), which is below 28 √n for n > 12,000. For
smaller n the formulas give at most 27.6 √n (worst at n = 383; every n computed, `programs/small_sizes.py`). Below 186 and at 191 they give no harp with two strings; there use the straight row of
tetrahedra glued face to face, in which each new ball touches the three before it (the helix of Boerdijk and Coxeter). It is locked by (b) and has 3n − 6 contacts,
which is at most n + 28 √n for every n up to 201. ∎

## Where the two constants come from

The lower constant 2/3 comes from the crudest counts: every junction has only three contacts, every piece is as long as a straight row, and every string is as long as the longest
string may be. The upper constant 4√2 is 2√8: the rod costs 8 extra contacts for each ball diameter of its length, each string costs one, and with a rod that costs f the same count
gives 2√f. As long as no string ends on the rod itself, the cut test and the three contacts per junction ask only for f ≥ 1/2, which would give √2 (a rule of thumb, nothing is
proved). If strings may end on the rod, even a bare row of balls, f = 0, passes both, which is one reason why the proof stops at 2/3. Which constant is right, and whether
(C(n) − n)/√n settles down at all, is open.
