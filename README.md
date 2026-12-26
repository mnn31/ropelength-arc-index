# A 4/sqrt 5 linear lower bound for ropelength by arc index

Manan Gupta, 25 December 2026

Not peer reviewed. The argument depends on [V], which is itself not peer reviewed.

## Result

Ropelength R(K) in the unit tube radius convention, arc index alpha(K), crossing number c(K).

    R(K) >= (4/sqrt 5) alpha(K)             for every nontrivial knot K
    R(K) >= (4/sqrt 5) (c(K) + 2)           for every nontrivial alternating knot K

4/sqrt 5 = 1.78885. For entry 22b of the list "Optimization constants in mathematics"
(https://teorth.github.io/optimizationproblems/constants/22b.html) this reads C_22b >= 4/sqrt 5; the bound there
before was sqrt 2 = 1.41421, from [V].

## How it relates to [V]

[V] = A. Varlamov, "A sqrt 2 linear ropelength lower bound for alternating knots via square-grid open-book
collapse", preprint, 6 December 2026, https://github.com/ArseniyVarlamov/ropelength-crossing-number (folder
v2026-22b-sqrt2). That paper puts a thick curve into a square grid of side just below sqrt 2, shows that the number
of wall crossings is at most length / side in a suitable position, and turns the curve into an open book with one
page per wall crossing. This note keeps the whole method and shows that the side can be taken up to 4/sqrt 5.
Section 5 of NOTE.md lists what is used from [V] as it stands and what is new.

## Files

* NOTE.md: the full text (statement, sections 1 to 4 with all proofs, the list of what is taken from [V],
  remarks, references).
* LINKS.md: the same bound for links, R(L) >= (4/sqrt 5) alpha(L) for every link L and
  R(L) >= (4/sqrt 5)(c(L) + 2) for every alternating link L. Not peer reviewed; it uses NOTE.md and [V].
* sim/: float checks. NOT part of the proof.
  * lemma21_check.py, lemma21_out.txt: random test of Lemma 2.1 (far pairs in a cell). `python3 lemma21_check.py`
  * curve.py: thick polygons of torus knots.
  * reduce_test.py, reduce_out.txt: steps 1 and 2 of section 3 run on thick polygons in 1,800 random positions,
    with the properties (P0), (P1), the assignment of crossings and the knot type checked at the end.
    `python3 reduce_test.py p q a positions seed`, for example `python3 reduce_test.py 2 3 1.75 200 1`
  * vcheck_book_links.py, vcheck_book_links_out.txt: random test of the open book step for links (section 7.3 of
    LINKS.md). `python3 vcheck_book_links.py 5 "12,12" 400 2`
  Needs Python 3 with numpy.

## What is and is not checked

The proofs are written arguments with no computer part, and were prepared with the help of Claude (Anthropic).
They are not peer reviewed and not formally verified. The float
checks above found no violation, but the sample curves are loose (their wall count is far above the arc index), so
the runs test the bookkeeping of the reduction, not the bound itself.
