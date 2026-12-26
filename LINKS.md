# The same bound for links: R(L) >= (4/sqrt 5) alpha(L)

Manan Gupta, 25 December 2026

Not peer reviewed. The argument depends on [V], which is itself not peer reviewed, and on NOTE.md of this folder.

This text extends the theorem of NOTE.md ("A 4/sqrt 5 linear lower bound for ropelength by arc index", called NOTE
below, cited by section numbers) from knots to links. It is written to be read next to NOTE and Varlamov's
preprint [V]. Section 1 lists every fact that is quoted and not proved here.

## 0. Statements

A LINK is a finite disjoint union of simple closed curves in R^3. R(L) is the ropelength with unit tube radius
(infimum of length/thickness, thickness as in [CKS]); alpha(L) is the arc index (the least number of pages of an
arc presentation, each page holding one arc of L [C1]); c(L) is the crossing number; a0 := 4/sqrt 5 = 1.78885.

Theorem L. For every link L, R(L) >= (4/sqrt 5) alpha(L).

Corollary L. For every alternating link L, R(L) >= (4/sqrt 5)(c(L) + 2).

For a knot this is Theorem 4.2 of NOTE, and for the unknot it is 2 pi >= 2 a0. What [V, Corollary 1.2] has for
links: R(L) >= alpha(L), and R(L) >= sqrt 2 alpha(L) if every component is knotted.

Condition (H) on a link L: no component K of L is an unknot that is split from L - K (split: some 2-sphere
separates K from L - K). For a knot, (H) says that it is not trivial.

Theorem L' (the core). Let L satisfy (H), let sqrt 2 < a < a0, and let gamma be a real-analytic link of
thickness 1 in the class of L, all of whose components are non-planar, of total length Lambda. Then
alpha(L) <= Lambda/a.

Plan: section 2 reduces Theorem L to links with (H); section 3 gives the length of the components; section 4
the analytic representative; section 5 the position of the grid; section 6 goes through section 3 of NOTE;
section 7 through section 4 of NOTE and the open book; section 8 puts the proofs together; section 9 says what
is and is not checked.

## 1. Quoted facts

Geometry of thick links.
* (Q1) [CKS, section 1]: a link of positive thickness is C^{1,1}; for a C^{1,1} link the thickness is the minimum of
  the least radius of curvature and half the least distance of a doubly critical pair (a pair x, y of distinct
  points with x - y perpendicular to both tangents); the open normal tube of radius = thickness is embedded.
  Consequences used: in a link of thickness 1 every component is a closed curve of thickness >= 1 with curvature
  <= 1; the open unit tubes of different components are disjoint; points of different components are at
  distance >= 2 (a nearest pair is doubly critical).
* (Q2) Fenchel: a closed curve has total curvature >= 2 pi. Fary and Milnor: a knotted one has total curvature
  > 4 pi. With curvature <= 1: length >= 2 pi, and > 4 pi if knotted.
* (Q3) [CKS, Theorem 10 with n = 1, and the line "Clearly P_1 = 2 pi" before it; the number is that of arXiv
  version 3, in versions 1 and 2 it is Theorem 3.3], in the form in which its proof uses the hypothesis: let K be
  a component of a link of thickness 1 and A a sublink of the other components such that A meets every cone over
  K (the union of the segments from a point p to the points of K). Then K has length >= 2 pi + P_1 = 4 pi.
  (The theorem says that A is "topologically linked" to K; the paper does not define the words. The proof takes
  a point p with cone angle 2 pi from its Lemma 9 and uses the hypothesis in one sentence, for the cone of this
  one p: the sublink "must puncture this spanning cone in some point". The rest is distances and its Lemma 8.
  Lemma 3.1 below shows that A meets EVERY cone over K when K is not split from A, which is more than is used.)
From [V], each for ONE closed curve of thickness >= 1 (the proofs use the thickness only through curvature <= 1,
the embedded open unit tube, and distance >= 2 at arc distance >= pi):
* (Q4) [V, Lemma 2.1] separation: distance < 2 implies arc distance < pi, and then distance >= 2 sin(D/2);
  distance <= 2r < 2 implies arc distance <= 2 arcsin r.
* (Q5) [V, Lemma 2.3] chord in tube: arcs of length < pi with disjoint interiors can be replaced by their chords
  by an isotopy supported in the open unit tube of the curve.
* (Q6) [V, Lemma 2.2, proof]: the estimates for the heat kernel smoothing gamma_t of a C^{1,1} unit speed closed
  curve gamma_0 of thickness >= 1: gamma_t is real-analytic, |gamma_t - gamma_0| = O(sqrt t),
  |gamma_t' - gamma_0'| = O(sqrt t), |gamma_t'| <= 1, curvature <= K_t -> 1, and every doubly critical pair of
  gamma_t on this curve has distance >= 2 - O(sqrt t).
* (Q7) [V, Lemma 3.1]: the zero set of a real-analytic function, not identically zero, on a connected
  real-analytic surface lies in countably many smooth curves. Also Sard's theorem and Fubini's theorem.
* (Q8) [V, Lemma 3.2]: the statements (G1) to (G3) and the Crofton count for one non-planar real-analytic
  closed curve. (For pairs of points on two components it is proved again in section 5.)
* (Q9) [V, Lemma 4.1] column non-return, for one closed curve of thickness >= 1 and length > 4 delta in a grid
  of convex cells with disjoint interiors and diameter 2r < 2, delta = 2 arcsin r.
* (Q10) [V, Prop. 4.2], proof (Stages A and B). It is reread for links in 6.1.
* (Q11) [V, Prop. 5.1, steps 2 (c), 3, 4], read as in remark 4 of section 6 of NOTE. Reread for links in 7.3.
From NOTE: Lemma 2.1 (far pairs in a cell; plane geometry, nothing to change), and the text of sections 3 and 4,
which is reread for links in sections 6 and 7.
Knot theory.
* (Q12) Let a link L have a connected alternating diagram D without nugatory crossings, with c(D) crossings
  (c(D) = 0 is allowed: then D is a circle, L is the unknot and alpha(L) = 2). Then alpha(L) >= c(D) + 2. For
  c(D) >= 1 this is two statements together:
  * [MB, Theorem 5]: "For every link L we have spr_v(F_L) <= alpha(L) - 2", where F_L is the Kauffman polynomial
    and spr_v its spread in the variable v (often written a);
  * for D as above, spr_v(F_L) >= c(D). This is the Proposition of [C2, section 5], deduced there "from
    Corollary 1.1 of" [Th]: for an irreducible connected alternating link diagram the highest terms of the two
    boundary polynomials phi^+_D, phi^-_D are monic, of degrees that add up to c(D); so the spread of F_L mod 2 is
    >= c(D), and that of F_L is at least as large. ([Th] is the paper on adequate links, not the one in Topology.)
  [MB, Corollary 6] puts the two together as "Let L be an alternating link with crossing number c(L); then
  alpha(L) >= c(L) + 2", with no hypothesis on splitness; so does [JL, Theorem 1.4]. In the proof of Corollary L
  only the form with a connected diagram is used. NOT needed: the upper bound alpha(L) <= c(L) + 2 of [BP] for
  non-split links, Menasco's theorem on split alternating links, and the additivity of the arc index.

## 2. Reduction to links with (H)

Lemma 2.1. Let L = L1 u K, K an unknot split from L1 (L1 may be empty). Then R(L) >= R(L1) + 2 pi and
alpha(L) <= alpha(L1) + 2 (with R = alpha = 0 for the empty link).
Proof. Take a representative of L of thickness 1. Its part in the class of L1 has thickness >= 1, hence length
>= R(L1); its part K has curvature <= 1, hence length >= 2 pi (Q2). Arc index: take an arc presentation of L1
with n pages in the open book whose binding is the z-axis and whose pages are the half-planes at the axis. Move
the binding points to heights > 0, and each arc, inside its page, into z > 0. Add two points of the axis with
z < 0 and two arcs joining them in two new pages inside z < 0. This is an arc presentation with n + 2 pages of
the split union of L1 and an unknot, which is L. []

Proof of Theorem L from Theorem L'. Induction on the number of components. If L satisfies (H), Lemma 4.1 below
gives for every eta > 0 a curve as in Theorem L' with Lambda <= (1 + eta) R(L); so alpha(L) <= (1 + eta) R(L)/a
for all eta > 0 and all a < a0, and R(L) >= a0 alpha(L). If not, L = L1 u K as in Lemma 2.1, and
R(L) >= R(L1) + 2 pi >= a0 alpha(L1) + 2 a0 >= a0 alpha(L), since 2 pi > 2 a0 = 3.578. []

## 3. The length of a component

Lemma 3.1. Let gamma be a link of thickness 1 in the class of a link L with (H). Then every component of gamma
has length >= 4 pi.
Proof. Let K be a component. If K is knotted, (Q2). If L = K, then K is knotted by (H). Otherwise K is an unknot
and, by (H), not split from A := gamma - K. CLAIM: A meets every cone over K. Let p be a point and suppose that the
cone from p over K misses A. Then p is not on A (p lies on the cone), and a ball B about p misses A. The curves
K_t := p + t (K - p), 0 < t <= 1, are embedded, lie on the cone, hence in the complement of A, and K_t lies in B for
small t; fix such a t_0. Let N be the compact set swept by the K_t, t_0 <= t <= 1, let chi be a smooth function on
R^3 with compact support that is 1 near N and 0 near A, and let X_t(x) := (x - p)/t, the velocity field of the
homotheties (a point x = p + t (y - p) moves with velocity y - p = (x - p)/t). The flow of the field chi X_t, run
from t = 1 down to t_0, is an isotopy of R^3 that is fixed near A and moves K to K_{t_0}, inside B. (No smoothness
of K is needed.) Then the preimage of the boundary of B is a sphere that separates K from A: K is split from A. This
proves the claim, and (Q3) gives length >= 4 pi. []

## 4. The analytic representative

Lemma 4.1. Let L be a link and eta > 0. There is a real-analytic link gamma in the class of L, of thickness 1
and total length <= (1 + eta) R(L), every component of which is non-planar.
Proof. We may assume eta <= 1.
(a) Start. As in [V, Lemma 2.2]: by [CKS] there is a C^{1,1} link gamma_0 in the class of L, of thickness 1 and
length Lambda_0 <= (1 + eta/3) R(L), each component with unit speed.
(b) Smoothing. Convolve every component with the heat kernel of its own circle, at the same time t. By (Q6),
for every component: analytic, close to the old one in C^1 by O(sqrt t), not longer, curvature <= K_t -> 1, and
doubly critical pairs on one component at distance >= 2 - O(sqrt t). A doubly critical pair on two different
components has distance >= 2 - O(sqrt t) because the components of gamma_0 are at distance >= 2 (Q1). So by (Q1)
the thickness of gamma_t is >= 1 - O(sqrt t). For small t, gamma_t is C^1 close to gamma_0 and in the same class.
Fix such a t with thickness tau >= 1 - eta/9, and write beta := gamma_t.
(c) Planar components. Let beta_j be a component that lies in a plane, n the unit normal of the plane, s the arc
length on beta_j, l its length. The functions "affine function of the point beta_j(s)" form a space of
dimension <= 3, and cos(2 pi k s / l), k = 1, 2, 3, 4, are linearly independent; choose k such that
phi(s) := cos(2 pi k s / l) is not such a function. Put beta_j^e := beta_j + e phi n. For e not 0 it is non-planar:
if m . beta_j^e = d with a vector m not 0, then m . beta_j + e phi (m . n) = d; m . n = 0 would put beta_j on a
line, and m . n not 0 would make phi an affine function of beta_j. Do this for every planar component, with one
e; the other components are not changed. The new link beta^e is real-analytic and tends to beta in C^2 as e -> 0.
(d) Thickness of beta^e. Curvature: at most 1/tau + o(1) =: K_e. Doubly critical pairs x, y of beta^e: on two
components, |x - y| >= 2 tau - 2e. On one component, let D be the length of the shorter arc of beta^e between
them; if D < pi/K_e then (y - x) . T(x) >= sin(K_e D)/K_e > 0 (the tangent turns by at most K_e u after arc
length u), which contradicts the criticality; so D >= pi/K_e, and the corresponding points of beta_j have arc
distance D' >= (1 - o(1)) pi tau. By (Q4) for beta_j, scaled by 1/tau: either their distance is >= 2 tau, or
D' < pi tau and their distance is >= 2 tau sin(D'/(2 tau)) = 2 tau - o(1). So |x - y| >= 2 tau - o(1), and all
the o(1) are uniform over the pairs. By (Q1) the thickness of beta^e is >= tau - o(1), its length is
<= Lambda_0 + o(1), and for small e it is in the class of L.
(e) Fix e small, scale by 1/thickness and parametrize every component by arc length: a real-analytic link of
thickness 1, every component non-planar, of length <= (Lambda_0 + o(1))/(tau - o(1)) <= (1 + eta) R(L); here
(1 + eta/3)/(1 - eta/9) < 1 + eta because eta <= 1. []

Remark. Planar components do occur in tight links (the two round circles of the tight Hopf link), so (c) is
needed. [V, proof of Corollary 1.2] mentions this step in half a sentence.

## 5. Position of the grid

Notation. gamma is a link as in Theorem L', with components gamma_j : S_j -> R^3 (S_j a circle of length L_j,
unit speed, tangent T_j). For a rotation with rows e_1, e_2, e_3 let x = . e_1, y = . e_2, z = . e_3 (z is the
HEIGHT). FINE GRID with shift t = (t_1, t_2): the lines x = t_1 (mod a) and y = t_2 (mod a/2); the COARSE lines
are x = t_1 (mod a) and y = t_2 (mod a).

Lemma 5.1. For almost every rotation and shift:
* (G1) the plan of gamma avoids the vertices of the fine grid, meets the fine lines transversely in finitely
  many points, and none of these is a double point of the plan of gamma (double points between two components
  included);
* (G2) on every component z is not constant and has finitely many critical points; all critical values, of all
  components together, are distinct;
* (G3) the heights of all crossings of fine lines, of all components together, are distinct, and none is a
  critical value of z on any component.
The mean number of crossings of COARSE lines, over rotations and shifts, is Lambda/a. Hence there is a position
with (G1) to (G3) and at most Lambda/a coarse crossings.

Proof. For points on ONE component this is (Q8), with the remark of NOTE, section 3, step 0 (two families of
lines of spacings a and a/2; the spacing enters only in the sets E_k below). It remains to treat pairs of points
on two different components i, j. Let V := S_i x S_j, a connected compact real-analytic surface (a torus; there is
no diagonal to remove), and v(s_1, s_2) := gamma_j(s_2) - gamma_i(s_1), which is never 0.

(G2), equal critical values on two components. If s_1, s_2 are critical points of z on gamma_i, gamma_j with the
same value, then e_3 is perpendicular to T_i(s_1), T_j(s_2) and v(s_1, s_2). Split V into three parts.
* V_1 := {T_i(s_1) x T_j(s_2) not 0}. There e_3 = +- Phi_1 := +- (T_i x T_j)/|T_i x T_j| and
  F := det(v, T_i(s_1), T_j(s_2)) = 0. F is real-analytic on V. It is not identically 0: fix s_2, let n := T_j(s_2),
  P the projection to the plane n-perp, and c(s_1) := P(gamma_i(s_1) - gamma_j(s_2)), a closed real-analytic curve in
  that plane with c' = P T_i. Then F = - det(c, c', n), and since c, c' are perpendicular to n, F = 0 means
  c x c' = 0. If this held for all s_1: c is not identically 0 (gamma_i is not on a line); on an interval where
  c is not 0 write c = rho u with |u| = 1; then c x c' = rho^2 u x u' = 0, so u is constant there, and c lies on a
  line through 0 on that interval, hence on the whole circle by analyticity. Then gamma_i lies in the plane
  through gamma_j(s_2) spanned by n and u, against non-planarity. By (Q7), F = 0 lies in countably many smooth
  curves of V; Phi_1 is smooth on the open set V_1; so the image has measure zero on the sphere.
* V_2 := {T_i x T_j = 0 and T_i(s_1) x v not 0}. There e_3 = +- Phi_2 := +- (T_i x v)/|T_i x v|. The function
  G := |T_i(s_1) x T_j(s_2)|^2 is real-analytic and not identically 0 on V (else T_i(s_1) = +- T_j(s_2) for all
  pairs, T_i would be constant, and gamma_i a line). By (Q7), V_2 lies in countably many smooth curves, Phi_2 is
  smooth on the open set {T_i x v not 0}, and the image has measure zero.
* V_3 := {T_i x T_j = 0 and T_i(s_1) x v = 0}. Here e_3 is perpendicular to T_i(s_1), and it is enough to show
  that the set of directions T_i(s_1), (s_1, s_2) in V_3, is countable (then e_3 lies on countably many great
  circles). Let Z_i := {T_i' = 0} and Z_j := {T_j' = 0}, finite sets (T' is analytic and not identically 0 on a
  closed curve). Let a sequence of points of V_3 converge to (s_1*, s_2*), all different from it, with unit
  displacement directions converging to (al, be). The limit is in V_3: v = lambda T_i(s_1*) with lambda not 0, and
  T_j(s_2*) = +- T_i(s_1*). The function Psi_1 := v x T_i(s_1) vanishes on the sequence and at the limit, so its
  derivative at the limit in the direction (al, be) is 0:
      al v x T_i'(s_1*) + be T_j(s_2*) x T_i(s_1*) = 0.
  (d/ds_1 gives - T_i x T_i + v x T_i' and d/ds_2 gives T_j x T_i.) The second term is 0 at the limit, so
  al lambda T_i x T_i' = 0 at s_1*, and since T_i' is perpendicular to T_i: al = 0 or s_1* in Z_i. In the same
  way Psi_2 := v x T_j(s_2) gives be = 0 or s_2* in Z_j. As (al, be) is not (0, 0): s_1* in Z_i or s_2* in Z_j. So
  every point of V_3' := V_3 minus (Z_i x S_j) minus (S_i x Z_j) is an isolated point of V_3, and V_3' is
  countable. On V_3 minus V_3' either s_1 is in Z_i, or s_2 is in Z_j and T_i(s_1) = +- T_j(s_2); these are finitely
  many directions.
So (G2) holds for almost every e_3, for all pairs of components (and for each component by (Q8)).

Double points of the plan between two components. The map v/|v| from V to the sphere is smooth; by Sard almost
every e_3 is a regular value of it, together with - e_3. The preimage of a regular value is a closed set of
isolated points of the compact surface V, hence finite. So for almost every e_3 the plans of gamma_i and gamma_j
meet in finitely many points.

(G1) and (G3). Fix e_3 as above (for all pairs and all components) and let th be the angle of (e_1, e_2) in the
plane e_3-perp. For every th:
* vertices are avoided for almost every t, the plan of each component being a curve;
* the lines are met transversely unless t_1 (mod a) is a critical value of x, or t_2 (mod a/2) one of y, on some
  component: finitely many lines in the square of shifts (x, y are not constant: non-planar);
* the finitely many double points of the plan, and the finitely many points of gamma whose height is a critical
  value of z on some component, lie on fine lines only for t on finitely many lines.
Equal heights of two crossings on components i, j: let D := {(s_1, s_2) in V : z(gamma_i(s_1)) = z(gamma_j(s_2))}.
By (G2) for the pair, at every point of D one of the two derivatives of z is not 0, so D is a smooth
real-analytic curve in V. If one crossing is on a line x = t_1 (mod a) and the other on a line y = t_2 (mod a/2),
then t, modulo the lattice, is in the image of the curve D under a smooth map into a torus: measure zero, for
every th. If both are on lines of one family, say x: then v . e_1(th) = k a for an integer k (for the family y:
k a/2). Let E_k := {(p, th) in D x circle : v(p) . e_1(th) = k a}. For p in D, v(p) is not 0 and is perpendicular to
e_3, so th -> v(p) . e_1(th) is not constant; thus the defining function of E_k is not identically 0 on any
component of the real-analytic surface D x circle, and by (Q7) E_k lies in countably many smooth curves. Its
image under (p, th) -> (th, x(gamma_i(s_1)) mod a) has measure zero in the (th, t_1) torus. Union over k, the
same for y, and Fubini: (G1) to (G3) hold for almost every rotation and shift.

Count. For every component and each of the two coarse families the mean number of crossings is L_j/(2a) (the
computation in (Q8)); the sum is Lambda/a. The count is an integer, and the good positions have full measure. []

## 6. Section 3 of NOTE for links

Fix a position as in Lemma 5.1 and move it to the standard one. Let r := a sqrt 5 / 4 < 1 (half the diameter of
a fine cell) and delta := 2 arcsin r < pi. By Lemma 3.1 every component has length >= 4 pi > 4 delta.
(L0) Points of different components are at distance >= 2 (Q1). So a NEAR pair (distance < 2) lies on one
component and has arc distance < pi there (Q4); every pair on two components is FAR.
PASSES and LEGS are, as in NOTE, the components of the link in the closed coarse and fine columns; a point is
ORIGINAL if it is a point of gamma that is not inside a replaced arc.

6.1 Step 1 (the fine reduction, (Q10) for links). Run Stage A and Stage B of [V, Prop. 4.2] on the fine grid,
with one family of arcs on all components. What has to be checked:
* Non-return. (Q9) is applied to one component at a time, with the arcs on that component; its hypotheses hold
  (L_j > 4 delta; the arcs have length <= delta, ends in the interior of one fine cell at one height, distinct
  heights). So at every stage every component crosses fine walls, an even number of times.
* Stage A, two passes of one fine cell with intersecting height ranges. As in [V], by (G2), (G3) and the
  distinct chord heights the two ranges share an open interval, and for a height z* in it, off the finitely many
  special heights, there are original points a, b of the two passes in the open cell at height z*, at distance
  <= 2r < 2. By (L0) the two passes are on ONE component. From here on Stage A is word for word [V]: the shorter
  arc of that component has length <= delta, the older arcs are inside it or disjoint from it, the count of the
  component drops by at least 2. Two passes on different components never have intersecting ranges.
* Stage B works on one pass (it has two ends, by non-return) and uses (Q4), (Q9) on its component.
* The replacements are isotopies of the link: by (Q5) each is supported in the open unit tube of its
  component, and these tubes are disjoint (Q1).
Result, as in NOTE: the new link is isotopic to gamma; its wall crossings are some of the original ones; in every
fine cell the legs, of all components together, are monotone with pairwise disjoint closed height ranges.
(Monotone is meant weakly: a leg is made of original arcs and level chords, and after Stage B it may begin or end
with a level chord at its wall crossing. So the height of a wall crossing can be a chord height.)

6.2 Every component crosses a coarse wall. Suppose that a component C has no coarse crossing after step 1. Then
C lies in one coarse column; let Q be its closed cell. By non-return C crosses fine walls, so its heights fill
an interval [m, M] with m < M (the heights of fine crossings are distinct).
* Two points at a height. By 6.1 a closed half of Q holds, at every height, points of at most one leg, and a
  monotone leg has one point at every height that is not a chord height. Let z in (m, M) be no chord height. C is
  a closed curve, so it has at least two points at height z. A point of C on the mid-wall of Q would lie in both
  closed halves and would be the only point of C at height z in each of them, hence the only one at all. So C has
  no point on the mid-wall at height z, and exactly one point in each open half.
* One leg in each half. Let H be a closed half of Q. The legs of C in H are finitely many, their closed ranges
  are pairwise disjoint, and by the first point these ranges cover (m, M) up to finitely many heights. Finitely
  many pairwise disjoint closed intervals that cover an open interval up to finitely many points: one of them
  contains it. So one leg of C in H has the range [m, M], and it is the only leg of C in H.
* C is an unknot. C lies in Q x R, so it is the union of these two legs: two monotone arcs, one in each half,
  both from the mid-wall crossing of C at height m to the one at height M. After a small tilt of its level
  chords C has one maximum and one minimum of the height.
* Nothing else is in the box. Every point of another component in Q x R lies on a leg in one of the two closed
  halves, and by 6.1 the range of that leg is disjoint from [m, M], the range of the leg of C in that half. So
  the box Q x [m, M] contains C and no other point of the link; the rest of the link is compact, so the boundary
  of a slightly larger box is a sphere that separates C from the rest.
So C is an unknot that is split from the rest of the link (or the link is C alone, an unknot). This contradicts
(H). Hence, for every component C, the coarse count h_C is >= 2 (and even).

6.3 Step 2 (the RULE). As in NOTE: if x, y are original points at one height in one closed coarse cell Q, on
different passes of Q, and |x - y| < 2, replace the shorter arc of gamma between x and y by the chord. By (L0)
x and y lie on one component, the shorter arc is the shorter arc of that component and has length < pi (Q4).
The four checks of NOTE, read for links:
* chord in tube: (Q5) on that component, as in 6.1;
* x, y lie in different halves: by the result of 6.1 a closed half holds at one height points of one leg only;
* the count: the replaced part of the component runs from the pass of x to another pass of the same column and
  so contains a complete pass of another column; the rest of the component, from y back to x, does not stay in
  Q, since otherwise x and y would be on one pass. So h_C drops by at least 2 and stays >= 2; the other
  components do not change;
* the result of 6.1 survives: as in NOTE (the argument is about the legs of the two halves of Q).
Touching vertices are treated as in NOTE. The loop stops because the total count drops.

Outcome, for the link:
* (P0) in every half the legs are monotone with pairwise disjoint height ranges;
* (P1) original points at one height in one closed cell on different passes of that cell are far (on one
  component: the loop has stopped; on two components: (L0));
* (P2) every component has h_C >= 2; the total count h is <= Lambda/a; the coarse crossings are some of the
  original ones, with distinct heights (G3). In particular every pass is an arc with two ends on walls.

6.4 The rest of section 3 of NOTE. Lemma 3.1 of NOTE (two passes) is proved from (P0), (P1) and Lemma 2.1 of
NOTE; its proof never asks whether s and p lie on one component. Step 3 (polygon, general position) is done in
thin slabs that contain nothing else, by (P0). Lemma 3.2 of NOTE is about one arc. So after step 3:
* (C) at every height a closed half holds at most one point of the link; a column holds at most two;
and Lemma 3.1 of NOTE is available in the form stated at the end of step 3 of NOTE.

## 7. Section 4 of NOTE for links, and the open book

7.1 Slides and the order rule (4.1, 4.2 of NOTE). The slide of a crossing q along its half-wall uses: in each of
the two fine cells at the half-wall, the leg that ends at q is the only one with the height of q in its range
(P0). Assignment: q is assigned to a corner line if in one of its two columns another pass has an original point
at the height of q; by (P1) and Lemma 2.1 of NOTE, q then lies in C_X for a corner X at an end of its wall, within
eps < a/2 of it; the corner is unique. The order rule is a rule for the places of the crossings on each
half-wall. None of this refers to components.

7.2 Proposition 4.1 of NOTE (flat form in one column). Its hypotheses, as they are used in the proof:
* the strands of the column are finitely many polygonal arcs, each with two ends at wall crossings (here: (P2),
  which rests on 6.2; the proof uses it in case B, for "the upper end w of p");
* (C), Lemma 3.1 of NOTE in the form of step 3, Lemma 3.2 of NOTE;
* distinct crossing heights (G3), and the order rule.
The proof, sentence by sentence, with strands of several components: the collar and the end edges
(one strand at a time); the lift and its two conditions (which strand is straight above which); the order by
lowest heights; the invariant; "by (C) there is at most one such strand p"; cases 0 and A; in case B, "both
crossings are assigned to the same corner X" (Lemma 3.1 (b), (c) of NOTE and "p is present at their heights":
(P1) covers p on another component), "p minus its piece over [b, m] has a part below b and a part above m,
which ends at a crossing w" (p has two ends on walls), claims (1) to (4). No sentence uses that two strands lie
on one curve. The proposition holds for the link.
The isotopies of different columns have disjoint supports, and the flat heights are chosen distinct over all
cells, as in NOTE.

7.3 The open book ((Q11) for links). After 7.2: in every shrunk cell the passes are straight level segments,
at heights distinct over all cells; the connectors are graphs over pairwise disjoint plan arcs, each crossing
one wall. Steps 3 and 4 of [V, Prop. 5.1] use exactly this picture:
* step 3 is plane topology: the discs D_A, D_B around the black and the white shrunk cells, and the connectors
  as disjoint arcs from the boundary of D_A to the boundary of D_B; every connector has one black and one white
  end and every level segment has two ends, so there are h/2 black and h/2 white segments;
* step 4 moves this picture to the standard one, turns every level segment into a V at its own binding point,
  and leaves every connector in its own page (understood as in remark 4 of section 6 of NOTE: binding = a
  round circle, pages = caps).
The result is an arc presentation with h pages and h binding points of the link drawn by the picture, whatever
its number of components. So alpha(L) <= h.
Machine test (not part of the proof): sim/vcheck_book_links.py builds random flat forms with two or three
components and compares linking numbers, determinant and the odd part of the Alexander polynomial at 2 with those
of the arc presentation read off in this way. Results in section 9.

## 8. Proofs

Proof of Theorem L'. Lemma 3.1 (lengths), Lemma 5.1 (position), 6.1 to 6.4, 7.1, 7.2 in every column, 7.3:
alpha(L) <= h <= Lambda/a. []

Proof of Theorem L. Section 2, with Lemma 4.1 and Theorem L'. []

Proof of Corollary L. Take an alternating diagram of L and remove its nugatory crossings; the result is an
alternating diagram D of L without nugatory crossings. Let D_1, ..., D_m be its connected pieces and L_k the link
drawn by D_k. Each D_k is a connected alternating diagram without nugatory crossings, so alpha(L_k) >= c(D_k) + 2 by
(Q12), and R(L_k) >= a0 (c(D_k) + 2) by Theorem L. Every representative of L of thickness 1 is the disjoint union of
representatives of the L_k of thickness >= 1, so R(L) >= sum of R(L_k). And c(D_1) + ... + c(D_m) = c(D) >= c(L).
Together: R(L) >= a0 (c(L) + 2m) >= a0 (c(L) + 2). []
Remark. The proof gives R(L) >= a0 (c(L) + 2m) for an alternating link with an alternating diagram of m connected
pieces. It does not use that the pieces are non-split links (Menasco [Me]), and it uses (Q12) for connected
diagrams only.

Test on known cases: the Hopf link has R = 8 pi = 25.13 [CKS] and alpha = 4, bound 7.16; a chain of n round rings
of length about 4 pi + 4 each has c = 2(n - 1), about 8.3 per crossing against 1.79.

## 9. What is and is not checked

* The proof is a written argument with no computer part, prepared with the help of Claude (Anthropic). Nothing is
  formally verified, and the text is not peer reviewed. It rests on [V], which is
  not peer reviewed either, and on NOTE.
* Section 5 is written out from the proof of [V, Lemma 3.2] line by line; the three parts of V and the sets E_k
  are his, with the torus S_i x S_j in place of the pairs on one circle. The only point where the two component
  case needs its own argument is "F is not identically 0" (for one curve [V] expands F at the diagonal, which the
  torus does not have); [V] gives this argument in one sentence in the proof of his Corollary 1.2.
* Section 4 (c), (d) is new in its details (the bump for planar components and its effect on the thickness);
  [V, proof of Corollary 1.2] mentions the step.
* Section 3: the statement of the theorem of [CKS], the value P_1 = 2 pi, the unit radius convention and the use
  of the hypothesis in its proof were read in the arXiv text (math/0103224, version 3, section 3). The claim that
  A meets every cone is proved here.
* Sections 6 and 7 follow NOTE and [V, Prop. 4.2, Prop. 5.1], read again with several components. The part that
  is new for links is 6.2.
* (Q12): [MB, Theorem 5 and Corollary 6], [C2, section 5] and [Th, Corollary 1.1] were read in the papers; the
  deduction of the Proposition of [C2] from [Th, Corollary 1.1] is taken from [C2].
* Machine test of 7.3 (sim/vcheck_book_links.py, sim/vcheck_book_links_out.txt; NOT part of the proof): 1,200 of
  1,200 random flat forms agree (5 x 5 grid with 12 + 12 passes: 400; 5 x 5 with 10 + 10 + 8: 300; 4 x 4 with
  14 + 14: 300; 6 x 6 with 16 + 14: 200); between 43 and 91 percent of the forms have a non-zero determinant, and
  a similar share a non-zero linking number; the self check (order around D_B = reverse of the order around D_A)
  never failed. Controls: with the white passes taken upwards 137 of 200 come out wrong, with the pages ordered
  by rows 193 of 200. The test sees the open book step only, not sections 5 to 7.2.

## References

* [V] A. Varlamov, A sqrt 2 linear ropelength lower bound for alternating knots via square-grid open-book
  collapse, preprint, 6 December 2026, https://github.com/ArseniyVarlamov/ropelength-crossing-number (folder
  v2026-22b-sqrt2, commit 3c9b1a831d64ce7f62dd3c64e9362d223785b99c).
* [CKS] J. Cantarella, R. Kusner, J. Sullivan, On the minimum ropelength of knots and links, Invent. Math. 150
  (2002), 257-286; arXiv math/0103224 (theorem numbers here are those of arXiv version 3).
* [C1] P. R. Cromwell, Embedding knots and links in an open book I: Basic properties, Topology Appl. 64 (1995),
  37-58.
* [MB] H. Morton, E. Beltrami, Arc index and the Kauffman polynomial, Math. Proc. Cambridge Philos. Soc. 123
  (1998), 41-48.
* [C2] P. R. Cromwell, Arc presentations of knots and links, in: Knot Theory (Warsaw, 1995), Banach Center Publ.
  42 (1998), 57-64.
* [Th] M. B. Thistlethwaite, On the Kauffman polynomial of an adequate link, Invent. Math. 93 (1988), 285-296.
* [BP] Y. Bae, C.-Y. Park, An upper bound of arc index of links, Math. Proc. Cambridge Philos. Soc. 129 (2000),
  491-500.
* [Me] W. Menasco, Closed incompressible surfaces in alternating knot and link complements, Topology 23 (1984),
  37-44.
* [JL] G. T. Jin, H. J. Lee, Prime knots whose arc index is smaller than the crossing number, arXiv 1106.2723.

## Files

* LINKS.md: this file.
* NOTE.md: the note for knots, which this text uses.
* sim/vcheck_book_links.py, sim/vcheck_book_links_out.txt: the machine test of 7.3. NOT part of the proof.
  `python3 vcheck_book_links.py 5 "12,12" 400 2`
