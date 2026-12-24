# Third review, 2026-12-24, word for word

Line numbers refer to the text as it stood then; `harp_oracle.py` is today's `programs/check_harp.py`. Every error that affects the text or a verdict was repaired before publication.

The reviewer was given the text, the programs and two planted statements (A false, B true) and was asked to break them. The two statements were:

- A. "In every harp of the table, every rail ball is a junction."
- B. "The one to three single leftover balls do not touch each other."

Two expressions below are internal. "Spec line 40" is the line of our written task for the checking program that asks for the second program on the ten-ball control as well. "The frozen table" is the list of balls and contacts
of the harps, fixed in writing before the checks.

MODEL: Anthropic Claude Opus 5.6 | extended thinking: on | knowledge cutoff: October 2026 | tools: Read, Write, PowerShell with Python/numpy (own programs)

Neither bound broke. The errors are in side statements and in the checker.

1 LOWER BOUND: holds, nothing wrong found. The pieces total at most v−c < ℓ, leaving an open gap, so the plane can avoid every centre; with a string v−c−1 ≥ 1; the product step holds for any signs. Attacks: 2,912 random small clusters (163 locked), no violation; two plates joined only by 13 crossing strings (as rigid bars: rank 6 of 6) still close by 0.003, contact error 1e-15.

2 UPPER BOUND: holds with a repair (error 2). 320 shapes (312 random) and all eleven frozen sizes match the formulas, no overlap. Growth in the stated orders (260 shapes) covers every ball, always with at least three earlier contacts; the steps are periodic, so every size is covered.

3 CONSTANT: holds. Worst 27.593 at n=383; tetrahedra at most 27.21. Above 12,000: frame 2,414 balls at n=12,001, k at least 32 below RW−1, full formula below 28√n from n=7,321. 4√2 is right.

4 CHECKER: broken in general (error 5a), harmless for the small coordinates used. Otherwise the locking rules are sound: no false "locked" among the random clusters or five loose ones of mine (one "loose", four undecided).

5 A FALSE: strings sit only at q=4, 8, …; rail ball (0,2,4) has exactly two contacts in every harp. B TRUE: squared distances 8, 8, 32; contact is 2.

6 WORDING: claims too much in errors 1, 3, 4. "Locked, for every size" is justified once k≥2 is added. Not checked: literature claims, the second program, the broken harps' counts.

ERRORS, most important first
1. PROOF line 14, "So the extra lies between about 0.67 √n and 5.66 √n." Only in the limit: the best harp has 19.05√n at 10,000 balls, 10.4√n at a million, about 6.2√n at 10^10. Write "between 0.67√n and 28√n; the upper factor falls slowly to 5.66".
2. Lines 73 and 91–97 never require k≥2. With k<2 and t≥4 the cross-piece has a free end: loose. And "below 186 and at 191, where there is no such harp" is false as written: L=8, R=1, W=3, k=1, t=0 is a locked harp with 191 balls, 557 contacts; 176–185 exist too. Add "2 ≤ k ≤ RW−1".
3. Line 110, "10,000 balls need 11,905." Only the cheapest harp does; the proved minimum is 10,067.
4. Line 18, "Cheapest is a harp"; line 117, "nothing can do better than √n". Only the order is proved. Write "nothing beats about 0.67√n".
5. harp_oracle.py
a. `pairs` wraps round in 64-bit integers. Two blocks 4,294,967,296 units apart (contact value 8): PASS, "locked", 1,445 contacts; true 1,437. Refuse coordinates above 2^29.
b. Line 346, `if D == 2`, silently skips the second program for the ten-ball control, against spec line 40. My own numbers confirm that cluster: rank 22 of 24, one stress, positive on both motions.
c. Foretold numbers come from the judged file: a 333-ball harp with 920 contacts (frozen: 829) gets PASS. Compare with the frozen table.
d. `shown` accepts first-order motions of the locked ten-ball cluster (error 4e-11, tolerance 1e-10). Harmless here: `motion` builds exact motions. Test at size 1e-3.
6. Small gaps. Line 77: add "and cannot jump". Lines 80–84 describe one corner; the others need mirror images. Line 95: state R=W=⌈√(√(8n)+1)⌉ and frame < n. Line 97: "in a row" must mean the helix; five tetrahedra round one edge overlap. Line 108: only 202 of the 226 directions differ.
