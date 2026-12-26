# A 4/sqrt 5 linear lower bound for ropelength by arc index

Manan Gupta, 25 December 2026

Not peer reviewed. The argument depends on [V], which is itself not peer reviewed.

## Abstract

Let R(K) be the ropelength of a knot K in the unit tube radius convention, alpha(K) its arc index and c(K) its
crossing number. Varlamov [V] proved R(K) >= sqrt 2 alpha(K) for every nontrivial knot, by counting the crossings
of a thick curve with the walls of a square grid of side just below sqrt 2 and collapsing every column of the grid
into an open book. We show that the same collapse works for every side below 4/sqrt 5. This gives

    R(K) >= (4/sqrt 5) alpha(K)                      for every nontrivial knot K,
    R(K) >= (4/sqrt 5) (c(K) + 2)                    for every nontrivial alternating knot K,

with 4/sqrt 5 = 1.78885. In the notation of the list of optimization constants [T], entry 22b: C_22b >= 4/sqrt 5.
Three things are new. Each cell is cut into two halves, to which the reduction of [V] applies as it stands, so
that a column holds at most two points of the curve at every height. Two different passes that share a height in
a cell must then sit in opposite corners. And the wall crossings near each corner line are slid along their walls
into the order of their heights, after which every column can be made flat.

## 0. Statement and conventions

Ropelength R(K) is the infimum of the length of C^{1,1} curves of thickness 1 in the class of K, thickness being
the radius of the largest embedded normal tube (unit tube RADIUS; in the unit diameter convention all lengths
below are halved). The arc index alpha(K) is the least number of pages of an open book presentation of K with one
arc per page [C1, C2].

Theorem. For every nontrivial knot K, R(K) >= (4/sqrt 5) alpha(K).

Corollary. For every nontrivial alternating knot K, R(K) >= (4/sqrt 5)(c(K) + 2). Hence C_22b >= 4/sqrt 5.
Proof of the corollary. alpha(K) >= c(K) + 2 for alternating knots, by the inequality of Morton and Beltrami [MB]
and the a-spread of the Kauffman polynomial of a reduced alternating diagram [Th, C2] (with [BP]: alpha = c + 2).
This is used exactly as in [V]. []

The theorem is Theorem 4.2 below. Results of [V] are quoted with the numbering of the preprint: Lemma 2.1
(separation), Lemma 2.2 (real-analytic approximation), Lemma 2.3 (chord in tube), Lemma 3.2 (genericity and
Crofton bound), Lemma 4.1 (column non-return), Proposition 4.2 (monotone passes), Proposition 5.1 (open book).
A lemma quoted without [V] is a lemma of this note.

## 1. Setting

K is a knot, gamma a real-analytic curve of thickness 1 and length L in its class (unit tube radius), as in
[V, Lemma 2.2]. Facts used from [V]:
* [V, Lemma 2.1] separation: arc distance D <= pi gives distance >= 2 sin(D/2); arc distance >= pi gives distance >= 2.
  So two points of gamma at distance < 2 have arc distance < pi. Call a pair NEAR if its distance is < 2, FAR if >= 2.
* [V, Lemma 2.3] chord in tube: arcs of length < pi with disjoint interiors can be replaced by their chords; the
  result is isotopic to gamma.
* [V, Lemma 3.2] generic position (G1 to G3) and Crofton: the mean number of crossings of a family of parallel
  walls of spacing a, over rotations and shifts, is L/(2a).
* [V, Lemma 4.1, Prop. 4.2] in a grid of cells of diameter < 2 the curve can be reduced, by chords, to monotone
  passes with pairwise disjoint height ranges in every cell.
* [V, Prop. 5.1, steps 2(c), 3, 4] if in every shrunk cell the passes are flat straight arcs at distinct heights and
  the connectors through the walls are graphs over pairwise disjoint simple plan arcs, the knot has an arc
  presentation with one arc per wall crossing.
For a > sqrt 2 a square cell has diameter >= 2 and [V, Prop. 4.2] is lost. The way out: halve the cells, where it
holds again (section 3), and treat the far pairs of a whole cell by hand (sections 2, 4).

Throughout: sqrt 2 < a < a0 := 4/sqrt 5 = 1.78885, Q = [0,a]^2 a cell, eps := a - sqrt(4 - a^2).
For a corner X of Q with opposite corner X': C_X := {p in Q : |p - X'| >= 2} and T_X := the closed triangle with
vertex X and legs of length eps on the two sides of Q at X.
HALVES of Q: Q1 = [0,a] x [0,a/2] and Q2 = [0,a] x [a/2,a]; their common side is the MID-WALL. A half has
diameter a sqrt 5 / 2, which is < 2 exactly when a < a0. A HALF-WALL is one of the two halves of a side of Q, from
a corner to the midpoint (on the sides x = 0, a these are sides of the halves).

## 2. Far pairs in a cell

Lemma 2.1. (i) C_X is contained in T_X. (ii) eps < a/2, so the four triangles T_X are pairwise disjoint, and opposite
ones have distance > 0. (iii) If p, q in Q and |p - q| >= 2, then there is a corner X with p in C_X and q in C_X';
both coordinates of q - p are non-zero. (iv) Q contains no three points with pairwise distances >= 2.

Proof. (i) Take X = (0,0), X' = (a,a). The points (eps,0), (0,eps) have distance 2 from X' since (a-eps)^2 + a^2 = 4.
The part {x + y >= eps} of Q is the convex hull of (eps,0), (0,eps), (a,0), (0,a), (a,a); the last three are inside
the open disc of radius 2 about X' (a < 2). A closed disc is strictly convex, so every point of the hull other than
(eps,0), (0,eps) is in the open disc. Hence |p - X'| >= 2 forces x + y <= eps.
(ii) eps < a/2 iff a/2 < sqrt(4 - a^2) iff a^2 < 16/5.
(iii) Let d = q - p. If a coordinate of d were 0, then |d| <= a < 2. Take both positive (the other cases are mirror
images) and X = (0,0). Then X' - p >= d and q - X >= d coordinate by coordinate, so |X' - p| >= 2 and |q - X| >= 2.
(iv) Let p, q, r be pairwise far. By (iii), p in C_X, q in C_X' and p in C_Y, r in C_Y'. By (i), (ii), X = Y. So
q, r lie in T_X', whose diameter is eps sqrt 2 < 2. Contradiction. []

Remark. For a0 <= a < 2 cos 15 deg = 1.93185 statements (iii), (iv) still hold but corner regions of neighbouring
corners overlap. Then a chord between two near points can lead from one corner region to the next one while a far
partner is present (example: partner at the middle of the south side, chord from the NW to the NE region), and the
separation used in sections 3 and 4 is lost. This is why the note stops at a0.

## 3. Reduction: at most two points per height in a column

Grids. COARSE lines x = t1 (mod a), y = t2 (mod a). FINE lines: the coarse ones and y = t2 + a/2 (mod a). Every
coarse cell is the union of its two halves, which are the fine cells. Coarse passes (PASSES) and fine passes (LEGS)
are the components of the curve in the closed coarse and fine columns. A pass is a chain of legs joined at
mid-wall crossings. h = number of coarse wall crossings = number of passes.

Step 0 (position). The proof of [V, Lemma 3.2] treats the two families of walls one by one and works for spacings
a and a/2. So for almost every rotation and shift, (G1) to (G3) hold for the fine grid. The mean number of COARSE
crossings is L/(2a) + L/(2a) = L/a. Fix a position, generic for the fine grid, with h0 <= L/a coarse crossings.

Step 1 (fine reduction). [V, Lemma 4.1] and [V, Prop. 4.2] are stated for squares of side < sqrt 2. Their proofs use
only: the cells are convex with disjoint interiors; their diameter is 2r < 2; delta = 2 arcsin r; L > 4 delta (true,
L > 4 pi); and (G1) to (G3). Apply them to the fine grid, r = a sqrt 5 / 4 < 1. Result: a family of arcs of gamma of
length < pi with disjoint interiors, replaced by horizontal chords inside fine cells; the new curve is isotopic to
gamma; its wall crossings are some of the original ones; in every fine cell the legs are monotone in height and
their height ranges are pairwise disjoint closed intervals.
After step 1 the COARSE count is still at least 2 ([V, Prop. 4.2] gives this for the fine count only). If the curve lay
in one coarse column, every height would have at most two points, one per closed half. Two local maxima at heights
M1 > M2 would give four points just below M2 (two at the lower maximum, and one on each of the two arcs that come
down from the higher one). So the height would have one maximum and one minimum on the curve, and K would be
trivial.

Step 2 (only far pairs between passes). A point of the current curve is ORIGINAL if it is a point of gamma that is
not inside a replaced arc (ends of replaced arcs and wall crossings are original). RULE: if x, y are original
points at one height in one closed coarse cell Q, on different passes of Q (a wall crossing belongs to the pass of
Q that ends there), and |x - y| < 2, then replace the shorter arc of gamma between x and y (length < pi) by the
chord xy and drop the older arcs inside it. If afterwards the curve comes to a wall crossing e and leaves it on
the same side, e is a TOUCHING vertex: it is no longer counted as a crossing and belongs to the pass of that cell
that runs through it. Repeat while possible. Only when the loop has stopped, push every touching vertex a
little into its cell. A touching vertex e stays an original point during the loop, but it is in no further pair:
the chord that starts at e crosses the mid-wall, so at the height of e the pass of e is in both halves and no
other pass of the cell is present.
* Chord in tube applies: x, y are not inside older arcs, so every older arc lies inside the new one or has
  disjoint interior.
* x and y lie in different halves, not on the mid-wall: by the outcome of step 1 (kept, see below) a closed half
  holds at one height points of one leg only, and a leg lies in one pass. So the chord is in Q and crosses the
  mid-wall once.
* h drops by at least 2 and stays >= 2: the replaced part of the current curve runs from x on a pass s to y on a
  pass p of the same column. Two passes of one column are never consecutive along the curve, so the replaced part
  contains a complete pass of another column, and the two crossings at its ends disappear (also if one of them is
  x or y). The rest of the curve, from y back to x, does not stay in Q (else x, y would be on one pass; at most
  one of x, y is a wall crossing, crossing heights being distinct), so a crossing remains, and h is even.
* The outcome of step 1 survives: in each half the leg through x (through y) is cut there and continued by a piece
  of the chord, still monotone, its range inside the old one (if x is a wall crossing and its leg lies inside the
  replaced arc, the piece of the chord alone is the new leg, at the one height of x, which was in no other range
  of that half); legs inside the replaced arc disappear; the others are untouched.
The loop stops because h drops.

Outcome. The curve is isotopic to gamma, and
* (P0) in every half the legs are monotone with pairwise disjoint height ranges; so at every height a closed half
  holds points of one leg only (one point, or at finitely many heights a horizontal path of chords);
* (P1) original points at one height in one closed cell on different passes of that cell are far;
* (P2) 2 <= h <= h0 <= L/a, and the coarse crossings are some of the original ones (distinct heights).

Lemma 3.1 (two passes). Let s, p be different passes of Q whose height ranges meet in [b, m], b < m. Then:
(a) no third pass of Q has a point at a height in [b, m]; neither s nor p meets the mid-wall at such a height;
(b) there is a corner X such that s over [b, m] is a monotone piece of one leg inside T_X x [b, m], and p over
[b, m] a monotone piece of one leg inside T_X' x [b, m];
(c) if b is the lowest (m the highest) height of s, then s ends there at a wall crossing, which lies in C_X; the
same for p with C_X'.
Proof. Let z be in [b, m]. Each closed half holds at height z points of one leg only (P0), and a leg belongs to
one pass. Both s and p are present, so one half holds only s and the other only p; a third pass has no place, and
a point on the mid-wall would put one pass into both closed halves. The set of z at which s is in Q1 and the set
at which it is in Q2 are closed, disjoint and cover [b, m]; so one is empty: s over [b, m] lies in one half, and
there it is covered by legs with disjoint closed ranges, hence by one leg. The same for p. This is (a) and the
first half of (b). Corner: at height z take original points x of s and y of p (points where the curve is not on a
chord, or ends of chords). By (P1) and Lemma 2.1 (iii) there is a corner X(z) with y in C_X(z)' and every original
point of s at height z in C_X(z); by Lemma 2.1 (ii) it is unique. Chords of s at height z join such points, and
T_X is convex; so s at height z lies in T_X(z), and p in T_X(z)'. The piece of s over [b, m] is connected and lies in
the union of the four disjoint closed sets T_X x [b, m]; so X(z) is constant. (c): the leg of s over [b, m] cannot
go below b, so it starts at height b at a fine wall crossing, which by (a) is a coarse one; it is an original
point, and p has an original point at height b. []

Step 3 (polygon, general position). Pass to the inscribed polygon as in [V, Prop. 5.1, step 1]. Every horizontal
path of chords lies in a thin slab in which each closed half that it visits, of either column if the path runs
through a coarse crossing, contains nothing else (P0). Inside
such slabs move the vertices a little, so that every leg becomes strictly monotone, a pass turns only at a vertex
on the mid-wall (a CAP or a CUP), and all vertex heights are distinct; wall crossings keep their place and height.
The heights of the wall crossings do not change, and the height ranges of legs and passes change as little as we
like (so which ranges meet, and which crossing heights lie in which ranges, does not change). From now on:
* (C) at EVERY height a closed half holds at most one point of the curve; a column holds at most two.
After step 3, and after the slides of 4.1, Lemma 3.1 is used in this form: (a); (b) without the triangles (s
over [b, m] is a piece of one leg in one half, p over [b, m] a piece of one leg in the other half); (c) without
"which lies in C_X". These parts use only (P0). The corners X, and the statement that a crossing lies in C_X, are
taken from the position BEFORE step 3 and kept as labels. Which ranges meet does not change in step 3: where two
passes of a cell are present at one height neither turns (a turn is at a mid-wall point, which lies in both closed
halves), so only heights at which a pass is alone in its column move. In detail: two ranges of passes of one
cell never meet in one point only, and no crossing height of the column is an end of the range of another pass
that is present there. For at such a height both passes are present, so both are off the mid-wall; an end of a
range off the mid-wall is a coarse crossing; and two coarse crossings never have the same height.

Lemma 3.2 (one arc with two points per height). Let K be a convex polygon and A a polygonal arc in K x [z0, z1],
with distinct vertex heights, no horizontal edge, at most two points at every height, and nothing else of the
curve in K x [z0, z1]. Then A can be moved inside K x [z0, z1], with fixed ends, to a strictly monotone arc and
then to the straight segment between its ends.
Proof. Induction on the number of caps and cups. Let V be a cap at height M, A1 and A2 the two limbs going down
from it, and c the larger of the two heights at which A1, A2 first end or turn. On (c, M) both limbs are
present, so A has no other point there. At height c one limb, say A1, has a cup or an end. A cup is impossible:
just above c there would be a third point. So A1 ends at an end e of A, and A has exactly the points e and A2(c)
at height c; A2 goes on downwards. For c <= z <= M let A(z) be A with the part above z replaced by the level
segment from A1(z) to A2(z); these are embedded arcs (only two points at that level, K convex), they depend
continuously on z, and A(c) has lost the cap. Tilt the last segment so that it descends from e to a point of A2
just below c (no other point of A is that close below c, vertex heights being distinct). The count of points per
height has not grown. Cups in the same way. A strictly monotone arc is straightened as in [V, Prop. 5.1, step 2 (b)]. []

## 4. Slides, the order rule, and the flat form

Fix the position after step 3. STRAND = pass of the column under study.

4.1 Slide. Let q be a coarse wall crossing, z its height, E the half-wall on which it lies, F1 and F2 the two
fine cells that have E in a side (one in each of the two columns at that wall; on a wall y = const, E is half of
their common side), q' another point of E. In F1 and in F2 the
leg that ends at q is the only one with z in its range (P0); so for a small eta the slab |height - z| <= eta of F1
and of F2 contains only the end pieces of these two legs, each a monotone arc from a point u1 (u2) to q. Replace
them by the segments from u1 and u2 to q'. This is an isotopy: the slab over the union of F1 and F2 is
convex and contains nothing but the arc u1, q, u2, which has at most one turn (at q); it is moved to the arc
u1, q', u2 with q sliding along E. It changes nothing in (C), (P2), the ranges, or Lemma 3.1 in the form of step 3.
Crossings at other heights on E are passed above or below. So: every crossing can be put anywhere on its half-wall.

4.2 Assignment and order rule. A crossing q is ASSIGNED to the corner line v if, before step 3, in one of its two
columns another pass has an original point at the height of q. Then by (P1) and Lemma 2.1, q lies in C_X for a
corner X of that column; X is an end of the wall of q, v is the line over X, and q is within eps < a/2 of v. So v
is unique (also if both columns assign q), and q lies on the half-wall at v.
ORDER RULE. Slide every crossing along its half-wall so that, u being the distance from the corner line v of the
half-wall: the crossings assigned to v lie in 0 < u < a/4, and their heights increase with u; all other crossings
of the half-wall lie in a/4 <= u < a/2. All crossings of a wall, assigned or not, get distinct places.

Proposition 4.1 (flat form). After the order rule, in every column the strands can be moved, by an isotopy of the
column that fixes the walls, to the flat form: inside the shrunk cell every strand is a straight segment at its
own height.
Proof. Collar. Let N(d) be the set of points of Q within d of the walls. Choose delta so small that every strand
meets N(2 delta) only in its two END EDGES, that 2 delta is less than a tenth of the distance between any two of the wall
crossings and corners of the column, and that the end edges are straight and perpendicular to their walls, from the wall
crossing to its INNER END at depth 2 delta (make them so by a small move), and that no point of a strand at the
height of a wall crossing of the column, other than that crossing, lies in N(2 delta) (finitely many points, none
on a wall), and that the heights along an end edge include no crossing height of the column other than that of its
own crossing (true for small delta: the end edges are straight with bounded slope). The end edges then have
disjoint plans. Let rho be a continuous function on Q, 0 on the walls,
positive inside, 1 outside N(delta). INVARIANT: every strand not yet lifted meets N(2 delta) only in its end edges.
Lift. To LIFT a strand s by c is to apply (x, y, z) -> (x, y, z + c rho(x, y)) to s alone. It moves points straight
up. It is an isotopy if (i) no point of a strand not yet lifted is straight above a point of s, and (ii) the
strands lifted before were lifted by more than c + Z, Z the height of the whole picture. Every lift is by
more than Z, so that a lifted strand is, outside N(delta), above everything not yet lifted. Indeed, outside N(delta)
the earlier ones are higher than s can get; inside N(delta) they lie over their own end edges, which s does not
meet in plan. After the lift the part of s outside N(delta) is a translate of one arc, alone in its slab over the
convex set Q minus N(delta), with at most two points per height (C); by Lemma 3.2 it is moved to a straight
segment and then made flat as in [V, Prop. 5.1, step 2 (c)]. The connectors are graphs over the end edges.
Order. Take the strands in the order of their lowest heights, highest first, with lifts c1 > c2 > ... > Z, more
than Z apart, and chosen so that the flat heights reached are distinct over ALL cells, not only inside
one column ([V, Prop. 5.1, step 2 (c) and step 3] put all cells of one colour into one disc).
INVARIANT, second part. When a strand is treated, let b' be the lowest height of the strand treated just
before it. Every strand not yet lifted is unchanged below b' and has at most two points per height everywhere.
Reason: a strand is changed only in case B of an earlier step, as the partner p of that step and only above the
height m of that step, which is above the lowest height of the strand treated then, hence above b'; the change
keeps at most two points per height; and all unlifted strands other than that p lie below the
lowest height of that step, so every later common range of two unlifted strands lies below b'. So Lemma 3.1 (in the
form of step 3) is only used where the strands are unchanged, and Lemma 3.2 where the count holds.
Let s be the next one and b its lowest height. Every other strand not yet lifted has a lower lowest point
and its heights form an interval; if it reaches above b it has a point at height b. By (C) there is at most one
such strand p, and then s has one point at height b.
Case 0: no such p. Everything not yet lifted and different from s is below b. Lift s.
Otherwise the ranges of s and p meet in [b, m], m the smaller of their highest heights (these differ: both are
crossing heights by Lemma 3.1 (c)). By Lemma 3.1, s over [b, m] is a piece of one leg in one half and p over
[b, m] a piece of one leg in the other half.
Case A: m is the highest height of p. A point of p straight above a point of s would have its height in (b, m],
and the point of s below it a height in [b, m); these lie in different halves. Lift s.
Case B: m is the highest height of s. Then s is one strictly monotone leg from a crossing e1 at height b to a
crossing e2 at height m. Both are assigned to the same corner X (Lemma 3.1 (b), (c) before step 3: both lie in
C_X, and p is present at their heights). So after the order rule e1, e2 lie within a/4 of X on the half-walls at
X. The strand p has one point at each height of [b, m], so p minus its piece over [b, m] has two parts: one below
b, and one above m, P_high, an arc from the point p(m) to the upper end w of p, a crossing of height > m.
 (1) Let sigma be the part of the boundary of Q between e1 and e2: the two segments e1 X, X e2 if e1, e2 lie on
 different walls, the segment e1 e2 if on one wall. CLAIM: w is not on sigma. If w were on sigma it would lie
 within a/4 of X, so it would be assigned to X by the order rule, and its height would be below that of e1 or of
 e2 (different walls: w is nearer to X than the e_i of its wall), or between b and m (one wall). But its height
 is > m.
 (2) Straighten s: both s and the monotone arc s0 over the plan path "end edge at e1, straight segment, end edge
 at e2" lie in (half of X) x [b, m], where there is nothing else (p is in the other half; by (C) the only wall
 crossings of the column with heights in [b, m] are e1, e2, so the strands lifted before, whose lowest points are
 above b, have all their points above m); replace s by s0. Let l be the line through
 the inner ends of the two end edges. The plan path lies on l or on the corner side of l (the side of the wall,
 if e1, e2 lie on one wall): the straight segment is on l, and each end edge runs from l to its wall.
 (3) Straighten P_high: its part outside N(2 delta) is an arc in (Q minus N(2 delta)) x [m, top], alone there (s0
 and the piece of p over [b, m] end at height m, the other unlifted strands are below b, the lifted ones are
 higher or over N(delta)), with at most two points per height. By Lemma 3.2 replace it by the straight segment
 from p(m) to the inner end t of the end edge at w. The plan of this segment misses the plan of s0: p(m)
 lies in the other half and deeper than 2 delta (choice of the collar), so strictly beyond l; by (1) w is on a wall at X beyond e1
 or e2 (and more than 20 delta from the corners and the other crossings, by the choice of the collar), or on
 another wall, so t is strictly beyond l, or (one wall, w on the same wall) on
 l outside the stretch between the two inner ends. So the segment meets l at most in t, which is not on the path.
 The end edge at w is disjoint from the path too. The invariant is kept: the new piece is deeper than 2 delta
 except at t, and P_high, now a monotone segment and the end edge at w, has at most two points per height (two only
 if the end edge goes down from t to w); at these heights no other strand is left that is not yet lifted.
 (4) Now no point of P_high, of p over [b, m] (other half), or of anything below b is straight above s0. Lift s0.
After the last strand the column is in flat form. []

Theorem 4.2. For every nontrivial knot K and every a with sqrt 2 < a < 4/sqrt 5: alpha(K) <= L/a for
every thick real-analytic representative of length L. Hence R(K) >= (4/sqrt 5) alpha(K), and for alternating knots
(alpha = c + 2) R(K) >= (4/sqrt 5)(c(K) + 2), so C_22b >= 4/sqrt 5 = 1.78885.
Proof. Steps 0 to 3, the order rule, Proposition 4.1 in every column (the isotopies of different columns have
disjoint supports), then [V, Prop. 5.1, steps 3, 4]: alpha(K) <= h <= L/a. The passage from R(K) to analytic curves
is [V, Lemma 2.2] as in the proof of the main theorem of [V]. []

## 5. What is taken from [V] and what is new

Taken from [V] as it stands:
* Lemma 2.1 (separation) and Lemma 2.3 (chord in tube): used word for word.
* Lemma 2.2 (real-analytic curves of thickness 1 with length close to R(K), and L > 4 pi): used word for word.
* Lemma 3.2 (generic position, Crofton): his proof, read for two families of walls with spacings a and a/2. The
  spacing enters his proof in one place only (the sets E_k).
* Lemma 4.1 (non-return) and Proposition 4.2 (Stages A and B): his proofs, applied to cells a x a/2. They use only
  convex cells with disjoint interiors, diameter < 2, L > 4 delta, and (G1) to (G3).
* Proposition 5.1: step 1 (polygon), step 2 (b), (c) (straight, flat), steps 3 and 4 (the two comb trees and the
  open book; step 4 as read in remark 4 of section 6), used for flat arcs in the shrunk cells and connectors that are graphs over disjoint
  plan arcs. His bound R(K) >= sqrt 2 alpha(K) is the case of this note in which nothing new is needed.

New here:
* The halving of the cells, so that the reduction works up to side 4/sqrt 5 instead of sqrt 2 (section 3, steps 0
  and 1), with the count taken on the coarse walls only.
* Lemma 2.1 of this note (far pairs sit in opposite corner triangles, which are disjoint below 4/sqrt 5), the RULE
  of step 2, Lemma 3.1.
* Lemma 3.2 of this note (an arc with two points per height), the slide, the assignment and the order rule,
  Proposition 4.1.

## 6. Remarks

1. Why the wall crossings must be moved (the hook). Take two strands s (long) and s' (short) in one column. s'
cuts off a corner X of the cell. s enters through a side at X, between the corner and the end of s', lower than
s'; goes under s' to the opposite triangle; stands there while s' passes; comes back over s' and leaves through a
side at X, again between the corner and s'. Close s by a path on the walls around the corner line and s' by a
path outside the column: the linking number is 1, and in a flat form it is 0. So with the wall points where they
are, the column cannot be made flat. The order rule moves the upper end of s to the far side of the end of s'
(case B, claim (1)). The far pairs are used in the proof in exactly one place: both ends of a short strand that is
nested in the height range of its partner lie in C_X of ONE corner.

2. Why 4/sqrt 5. It is the side at which a half a x a/2 reaches diameter 2, and also the side at which the corner
triangles of neighbouring corners meet (eps = a/2). With k strips a x a/k step 1 works for a < 2/sqrt(1 + 1/k^2)
(1.897 for k = 3), but beyond 4/sqrt 5 a wall crossing can be assigned to different ends of its wall in its two
columns, and the order rule cannot always be met. Up to 2 cos 15 deg = 1.93185 a cell still holds no three
pairwise far points; that range needs a further idea.

3. Float checks, which are not part of the proof, are in the folder sim/: a run of steps 1 and 2 on thick polygons
with the knot type compared before and after, and a random test of Lemma 2.1.

4. How step 4 of [V, Prop. 5.1] is read. There the curve becomes a union of h arcs, one in each of h strips
C_theta x R, where C_theta are the circular arcs in the plane between two poles, and the binding is given as the two
vertical lines over the poles together with infinity. Those two lines and infinity form two circles that share a
point, not one, so the last sentence needs a short repair; the statement alpha(K) <= h is not affected. Put the poles
at (-rho, 0), (rho, 0), rho > 1, and squeeze all heights into [-1, 1]. Let C be the round circle of radius rho about 0
in the plane y = 0, and let the pages be the spherical caps bounded by C (the standard open book with unknotted
binding). The cap of the sphere with centre (0, k, 0) meets the plane z = t in a circular arc between
(-lambda rho, 0, t) and (lambda rho, 0, t), lambda = sqrt(1 - t^2/rho^2), with centre (0, k, t). Its bipolar angle
theta' satisfies cot theta' = k/(lambda rho), while at t = 0 the angle theta of the same cap has cot theta = k/rho.
So the level preserving map that scales the plane at height t by lambda and then moves every bipolar arc of angle
theta to the one with cot theta' = (cot theta)/lambda is a homeomorphism of the slab |z| <= 1, continuous in t and the
identity at t = 0. It is isotopic to the identity (replace t by st, 0 <= s <= 1, in lambda), takes the two pole lines
into C and every strip into one cap. The curve is now a union of h arcs, one in each of h pages, with ends on the
binding C, and every end point is used by exactly two arcs: an arc presentation with h arcs.

## References

* [BP] Y. Bae, C.-Y. Park, An upper bound of arc index of links, Math. Proc. Cambridge Philos. Soc. 129 (2000),
  491-500.
* [C1] P. R. Cromwell, Embedding knots and links in an open book I: Basic properties, Topology Appl. 64 (1995),
  37-58.
* [C2] P. R. Cromwell, Arc presentations of knots and links, in: Knot Theory (Warsaw, 1995), Banach Center Publ.
  42 (1998), 57-64.
* [MB] H. R. Morton, E. Beltrami, Arc index and the Kauffman polynomial, Math. Proc. Cambridge Philos. Soc. 123
  (1998), 41-48.
* [T] D. Davis, P. Ivanisvili, T. Tao and contributors, Optimization constants in mathematics, entry 22b (Tight
  alternating knot constant), 2026, https://teorth.github.io/optimizationproblems/constants/22b.html
* [Th] M. B. Thistlethwaite, On the Kauffman polynomial of an adequate link, Invent. Math. 93 (1988), 285-296.
* [V] A. Varlamov, A sqrt 2 linear ropelength lower bound for alternating knots via square-grid open-book
  collapse, preprint, 6 December 2026, https://github.com/ArseniyVarlamov/ropelength-crossing-number (folder
  v2026-22b-sqrt2, commit 3c9b1a831d64ce7f62dd3c64e9362d223785b99c).
