# How few contacts can lock n equal balls?

**AI-generated (models: Claude Opus 5.6 and Claude Fable 5.2, by Anthropic) and not peer reviewed.** The question was worked out, checked and written up by sessions of these
models from 22 to 24 December 2026. No person has checked the mathematics. Please read it as a claim to be tested, and report mistakes in the
issue tracker of this repository.

## The answer

Put n equal hard balls together so that some of them touch, and let every touching pair stay in touch: they may roll on each other but not come
apart. How few touching pairs are enough to make the whole thing rigid? Counting equations suggests 3n − 6. The true number is about **one per ball,
plus an extra that grows like the square root of n**. With C(n) for the smallest number of contacts, for every n ≥ 4

    n + (√(36n − 8) − 1) / 9   ≤   C(n)   ≤   n + 28 √n

    for large n:   C(n)   ≤   n + 5.66 √n + (smaller terms)

The harps built here come down to 5.66 slowly: their extra is 19 √n at 10,000 balls and still 6.2 √n at 10,000,000,000.

![A locked cluster of 333 balls with 829 contacts](clusters/harp_333.svg)

**In plain words.** A straight string of touching balls between two fixed points is already as long as it can be, so it cannot move, and it costs
only one contact per ball. But strings only pull. Something solid has to push the two ends apart, and the solid parts used here cost three contacts per
ball; whether something cheaper can push is the open question at the end. Long strings need a long rod, many strings need many places to end. The best compromise
found here is a harp: about √n strings, each about √n balls long.
The lower bound says that no other design can do better than about 0.67 √n.

| balls | contacts in the harp built here | proved: at least | usual count 3n − 6 |
|---|---|---|---|
| 333 | 829 | 346 | 993 |
| 1,000 | 1,815 | 1,021 | 2,994 |
| 10,000 | 11,905 | 10,067 | 29,994 |

The same two bounds hold for rigid frames of n points joined by bars of equal length in space, where the bars may cross.

## What is proved and how it was checked

| statement | status |
|---|---|
| lower bound, every n ≥ 4 | Proved, about one page of elementary geometry ([PROOF.md](PROOF.md)). Two other AI sessions were given the definitions, published contact numbers for small n and six statements, one of them this bound and two of them false ([word for word](reviews/statements.txt)); each wrote its own proof ([A](reviews/blind_A/arguments.txt), [B](reviews/blind_B/arguments.txt)). |
| upper bound, every n ≥ 4 | Proved by an explicit construction for every size. Both blind sessions found constructions of the same kind, with the same constant 4√2 = 5.66 for large n. |
| the harps really are locked | 11 harps from 186 to 10,000 balls, checked ball by ball in whole numbers by two programs that share no code. Six deliberately broken harps come out loose, each with an explicit motion. |
| the right constant | **Open.** The two bounds on the extra C(n) − n differ by a factor of 8.5 in the limit (by 29 for the harp with 10,000 balls). |

Both blind sessions rejected exactly the two false statements. A third session then attacked the text and the programs. It broke neither bound, caught a planted false statement, and
corrected several side remarks and four weak spots of the checking program ([report](reviews/third_review.md)). A fourth followed both proofs line by line, rebuilt 5,214 harps with code of
its own, sorted five test statements correctly and asked for smaller corrections, which are made here ([report](reviews/fourth_review.txt)). Last, a model of another company, GPT-6 (OpenAI, in Codex), was given only
the page with the six statements. It judged all six as we do, with its own proofs of the true ones, a counterexample to one false one and a construction of its own that refutes the other, and then found no error in the
lower bound of [PROOF.md](PROOF.md). It did not check the constants of the upper bound.

What to keep in mind:

- All these checkers are AI models, and all but one are of the same family, so their agreement counts for less than that of independent people. There is no computer-verified proof.
- **"Locked" is a statement about exact contacts.** A string holds because a straight run of touching balls is as long as it can be, not because anything presses on it. It ends on a ball
  whose other contacts are at right angles to it, so it can carry no force, and the harps are therefore not rigid at second order, a stronger notion that often serves as the certificate for frames with
  so few contacts. In the harp with 186 balls the middle ball of a string can be pushed a tenth of a diameter out of line while no contact changes its length by more than 0.000003 diameters
  (found by computer): with real balls this lock would be soft. The lower bound holds for the stronger notion too, because that asks for more. Whether n + K √n contacts can be enough for it
  is not shown here.

## Check it yourself

Python 3.10 or newer with numpy.

    cd programs
    python run_all.py                  # builds and checks 19 clusters, about a minute;
                                       # ends with "19 of 19 as foretold"
    python small_sizes.py              # the formulas for balls and contacts, and the
                                       # constant 28 for every n up to 12,000; seconds
    python make_harp.py 2500 my.json   # a harp of your own size (186 balls or more, except 191) ...
    python check_harp.py my.json       # ... and its check

`clusters/harp_333.txt` lists the balls, the parts they belong to, and all contacts of the cluster in the picture.

## Known before, and credit

- Miranda Holmes-Cerfon, *Enumerating rigid sphere packings*, [arXiv:1407.3285](https://arxiv.org/abs/1407.3285): rigid clusters with fewer than 3n − 6 contacts, a family that
  saves two contacts for every four added balls, and an example credited to Robert Kusner, a shell crossed by straight columns, whose number of contacts grows like n. **The use of
  straight columns is theirs**, and so is the remark that nothing can grow more slowly than n. What is added here is the size of the next term, from below and from above.
- Rigid frames of equal bars: Solymosi and White, [arXiv:1808.04005](https://arxiv.org/abs/1808.04005); Dewar, Grasegger, La Porta, Legerský and Nixon,
  [arXiv:2610.06246](https://arxiv.org/abs/2610.06246), who also study contact graphs of equal balls (marble graphs). Neither asks for the fewest bars. The same holds for two surveys by Maehara
  with a section on such frames, *Geometry of frameworks* (Yokohama Math. J. 47, special issue, 41, 1999) and *Distance graphs and rigidity* (Contemporary Mathematics 342, 149, 2004).
- Single frames of equal bars without triangles: Maehara (Math. Japonica 36, 681, 1991), rigid in the plane though not at first order, with 353 joints and 676 bars, fewer than the usual count
  2 · 353 − 3 = 703; Maehara and Tokushige (Graphs and Combinatorics 12, 341, 1996), rigid in space with 26 joints and 78 bars. Known here from the surveys and from Solymosi and White, not from
  the papers themselves.
- The exact test used for the ten-ball control cluster is that of Connelly and Whiteley for frames that are rigid only at second order (SIAM J. Discrete Math. 9, 453, 1996; known here
  from its summary and from later papers).
- No earlier statement of a square-root term was found. That means: not found in a limited number of searches of arXiv, OpenAlex, Semantic Scholar (citations of four papers), zbMATH (titles and
  reviews), GitHub, Zenodo and the web. **Not searched or not read:** Google Scholar, MathSciNet, the book *Research Problems in Discrete Geometry* by Brass, Moser and Pach, and Maehara's
  papers on frames of equal bars of 1991 and 1992. If the result is in one of them, please say so in an issue.

## Open

1. The constant. The rod costs 8 extra contacts for each ball diameter of its length, and that alone makes the 4√2; a rod that costs f gives 2√f. Is there a cheaper rod? A row of
   tetrahedra costs only 2√10 ≈ 6.3, but its length does not fit a whole number of string links.
2. Does (C(n) − n)/√n settle down to one number?
3. The same question in the plane, where two contacts already hold a disk whose neighbours are fixed, so that this proof does not apply.

## Corrections

Open an issue. A gap in an argument, a wrong number or a missed reference is exactly what this repository asks for. Corrections are recorded with a date next to the claim they
change; published text is not rewritten in silence.

## Licence

Text, data and pictures: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Programs: MIT licence. See `LICENSE`.
