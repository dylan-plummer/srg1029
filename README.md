# Strongly regular graphs on 1029 and 1030 vertices

This repository contains graphs, code and a short note (`note/srg1029.pdf`) for the results below
(Dylan Plummer, 24 November 2026; updated 25 November and 1 December 2026).

## Results

| parameters | status in Brouwer's table (checked 24 Nov 2026) | here |
|---|---|---|
| srg(1029, 500, 235, 250) and complement (1029, 528, 277, 264) | open (`?`) | a Cayley graph on SmallGroup(1029,13), plus a second, non-isomorphic graph |
| srg(1030, 490, 225, 240) and complement (1030, 539, 288, 275) | open (`?`) | switching of the regular two-graph |
| srg(1030, 525, 260, 275) and complement (1030, 504, 253, 240) | open (`?`) | switching of the regular two-graph |
| regular two-graph on 1030 points | new (its existence was equivalent to the 1029 row) | Seidel spectrum 49^309, (−21)^721; 134 inequivalent ones |

Lower bounds on the number of non-isomorphic graphs (exact counts for the constructions in Section 4 of the note;
complements counted once):

| parameters | 80 earlier seeds | 54 new seeds (25 Nov) | total |
|---|---|---|---|
| (1029, 500, 235, 250) | 1,040 | 1,134 | 2,174 |
| (1030, 490, 225, 240) | 58,218,240 | 65,495,520 | 123,713,760 |
| (1030, 504, 253, 240) | 135,935,346,986,552 | 155,851,232,873,030 | 291,786,579,859,582 |

The degree-504 counts break down as follows.

| switching family | 80 earlier seeds | 54 new seeds |
|---|---|---|
| point classes | 9,827,862,212,192 | 11,056,344,663,132 |
| parallel lines | 110,235,112,869,600 | 124,014,501,978,300 |
| triangles | 10,692,159,521,400 | 10,419,905,349,000 |
| two pencils | 5,180,212,383,360 | 10,360,424,766,720 |
| radial (1 Dec) | — | 56,115,878 |

## Construction

Let E be the 21 edges of K7 on Z7, and let π be this permutation of E (lexicographic indices):

    0 1 7 3 18 14 20 19 17 2 8 5 16 6 9 12 13 15 11 4 10

Define labellings L_t(e) = π(e − t) for t in F7 and L_∞(e) = e, one for each slope of AG(2,7). Under them, any two
distinct edges meet in exactly 4 of the 8 labellings. Define the graph on E × F7^2 by
(e,z) ~ (f,w) iff e ≠ f and either z = w, or the labels L_t(e) and L_t(f) are disjoint, where t is the slope of w − z.
A Fourier computation over F7^2 turns each character into a 21×21 block of the form −3(J−I) + 7·KG(7,2), or
25(J−I) for the trivial character. The spectrum is therefore 500^1, 10^720, (−25)^308.

## Properties

- **Symmetry.** The graph is a Cayley graph of UT3(7) ⋊ C3 = SmallGroup(1029,13), and its connection set is not
  closed under conjugation. |Aut| = 6174 (bliss and nauty agree).
- **Cliques and cocliques.**
  - The 21 label classes are Hoffman cocliques of size 49, and the 49 point classes are Delsarte cliques of size 21.
    Both partitions are equitable, with 25 and 10 neighbors per class respectively.
  - The point classes are the only 21-cliques, so the graph is not a pg(20,24,10).
- **The 1030 graphs.**
  - Because k = 2μ, adding an isolated point gives a regular two-graph Ω on 1030 points, with |Aut Ω| = 6174, fixing
    the added point.
  - Switching on any 10 label classes gives srg(1030,490,225,240). Switching on any 25 point classes gives
    srg(1030,525,260,275).
  - The descendant of Ω at an ordinary point is a second srg(1029,500,235,250), with |Aut| = 6.
- **Cyclic schedules (25 Nov).**
  - Dropping the condition that π commutes with e ↦ 2e, an exhaustive search over all labelings L_t(e) = π(e − t),
    L_∞ = id finds 11 unordered schedules. Two independent enumerations agree.
  - Eight schedules come from the 16 earlier starters, and three are new (`counts/schedule_trades_20261125/new_starters.json`).
  - The new schedules give 54 seed graphs (|Aut| 2058 three times, 294 otherwise) and 54 new two-graphs, with
    1,134 new descendants on 1029 vertices.
  - Nauty confirms (`code/independent_new_classes.py`) that the 1,134 descendants are pairwise non-isomorphic and
    that none is isomorphic to an earlier seed. So the new two-graphs are new.
- **Triangle switching (25 Nov).**
  - Choose three directions and a partition E = F1 ∪ F2 ∪ F3, with each Fi a 2-factor of K7 in its own labeling.
  - Choose lines ℓi of those directions forming a triangle, and 18 of the 31 points off the triangle.
  - Switching on (F1 × ℓ1) ∪ (F2 × ℓ2) ∪ (F3 × ℓ3) ∪ (E × the 18 points) gives srg(1030,525,260,275).
  - On the new seeds every such graph has a trivial automorphism group, and there are exactly 10,419,905,349,000 of them.
  - `code/independent_triangle.py` rebuilds this from the text, including the 966/980/1001 partition counts.
- **Two-pencil switching (25 Nov).**
  - Choose two directions d, e and a set F of seven labels that is a 2-factor of K7 in both labelings.
  - Choose h ∈ {1,2,3} lines of direction d (union S) and h lines of direction e (union T), with m = h(7 − h).
  - Switching on F × (S∖T), (E∖F) × (T∖S) and E × (25 − m points in both or neither) gives srg(1030,525,260,275).
  - The families are told apart by the numbers of points with 7 and with 14 labels:
    - (0,0) point classes;
    - (7,7) parallel lines;
    - (15,3) triangles;
    - (6,6), (10,10), (12,12) two pencils with h = 1, 2, 3.
  - `code/independent_pencils.py` rebuilds random examples on an earlier starter and on the new schedules. It also
    recomputes the plane-orbit counts 2,945,447,068, 116,343,288 and 21,669,396 by Burnside's lemma, the common-factor
    counts, and the new-seed totals.
  - The earlier-seed pencil and triangle totals come from the companion's two independent stabilizer counts
    (`counts/affine_switches_20261125/`).
- **Radial switching (1 Dec).**
  - Fix a point o. For each direction d choose a set B_d of labels whose images under L_d form a spanning regular
    subgraph of K7, with every label in exactly four of the eight B_d.
  - Switching on (E × {o}) ∪ ⋃_d B_d × (line of direction d through o, minus o) gives srg(1030,525,260,275).
  - Counted family on the 51 new seeds with |Aut| 294: on four labelings B_d is a triangle plus a disjoint 4-cycle,
    on the other four the complement of one, with equal label sums. There are 548,428, 550,930 and 551,109 balanced
    choices for the three new schedules, giving 2 · 17 · 1,650,467 = 56,115,878 graphs, each with |Aut| = 6.
  - Points with 7 and 14 labels: (24,24), so the family is disjoint from all earlier ones.
  - Conversely, every degree-525 switching set invariant under the scalings about a point is radial.
  - `counts/radial1030_20261201/` (construction, counts, audit); `code/independent_radial.py` rebuilds it from the text.
- **No induced srg(189,100,55,50) (1 Dec).**
  - None of the 134 seed graphs contains an induced srg(189,100,55,50), the complement of the template target
    (189,88,37,44). So no regular two-graph on 190 points with Seidel eigenvalues 9 and −21 lies in one of the 134
    two-graphs through ∞.
  - Proof: Hoffman forces 9 vertices in each label class, each attaining the bound; an exhaustive census of the
    21,225 affine classes of 9-sets in AG(2,7) shows that no label class can host such a set
    (`counts/radial1030_20261201/restriction/`).
  - Independent check (`code/no189/`): Burnside's count of the 21,225 orbits, our own partner test on every orbit
    representative (lists identical to the census), and the final step read off the stored adjacency of all 134 seeds.
- **Counts.**
  - The 16 starters, with their eight labellings assigned to the slopes in any order, give 80 non-isomorphic seed
    graphs (|Aut| 294, 882 or 6174) and 80 inequivalent two-graphs.
  - In every one of them, ∞ is determined intrinsically by 5-set counts, so the switchings and descendants of
    different seeds never coincide.
  - Within a seed, Burnside's lemma on the seed group counts them exactly.
  - "Mixed" switchings vary in both coordinates and add many more graphs (Section 4 of the note).
- **Template.** The construction is one case of a general recipe: Q+1 cospectral SRGs on the parallel classes of
  AG(2,Q), with their sum a multiple of J−I.
  - A projection (fusion-frame) argument shows hd = n−1 or hd−(n−1) ≥ d for each restricted multiplicity d.
  - This kills the template for (189,88,37,44) and (576,245,112,98). The table rows themselves stay open.
  - (640,315,170,140) would need a Hadamard matrix of order 10.
  - The open template targets with v ≤ 1300 are (416,165,64,66), from five srg(26,10,3,4), and (576,225,84,90), from
    five srg(36,14,4,6). Symmetric searches for both found nothing.

## Files

- `graphs/`: graph6 files (vertex 49e + 7x + y for the 1029 graph; the added point is vertex 1029 in the 1030 graphs),
  and `connection_set.tsv`.
- `code/construct_1029.py`: the original constructor (NumPy, NetworkX).
- `code/independent_rebuild.py`: an independent rebuild from π alone.
- `code/audit_1029.py`: a pure-Python audit (group multiplication, difference counts).
- `code/symmetry_1029.py`, `code/group_id.g`: automorphism group and group identification (igraph, pynauty, GAP).
- `code/fano_starter.cpp`: the starter search (`--all` lists all 16 starters).
- `code/switchings.py`: rebuilds the two-graph members and the second descendant.
- `code/verify_srg.py`: the generic all-pairs verifier.
- `code/tdecomp.py`: CP-SAT search for balanced families of copies of T(m).
- `counts/`: the counting scripts, certificates and outputs as run. Run `audit_counts.py` in
  `counts/srg1029_geometry_20261124` and `mixed_orbits.py` in `counts/srg1029_transfers_20261124`. Also includes the
  80 seed graphs (`counts/srg1029_geometry_20261124/srg1029_affine_80.g6`).
- `graphs/srg1030_*_mixed.g6`: one mixed-switching witness of each degree (|Aut| 14 and 7).
- `graphs/srg1030_504_253_240_triangle.g6`: a triangle switching (lines y = 0, y = x, y = 2x + 1), |Aut| = 1.
- `graphs/srg1030_504_253_240_pencils_h{1,2,3}.g6`: two-pencil switchings (data in
  `counts/affine_switches_20261125/pencil_examples.json`).
- `counts/affine_switches_20261125/`: the two-pencil construction, the triangle count on the earlier seeds, and
  per-seed counts for all 134 seeds (`old_combined.tsv`, `new_combined.tsv`), with independent audits.
- `counts/schedule_trades_20261125/`: the cyclic-schedule search, the 54 new seeds (`graphs/srg1029_affine_new54.g6`),
  example graphs for each new schedule, the counts and their audits (see its `RESULTS.txt`). The 1,134 descendants
  (74 MB) are not stored. `export_deck.py` regenerates them, with a SHA-256 per record in `descendant_index.tsv`.
- `graphs/srg1030_525_260_275_radial.g6`, `graphs/srg1030_504_253_240_radial.g6`: a radial switching and its
  complement (|Aut| = 6).
- `counts/radial1030_20261201/`: the radial construction, its counts and audit, and the 189 restriction
  (`restriction/`).
- `code/independent_triangle.py`, `code/independent_pencils.py`, `code/independent_new_classes.py`,
  `code/independent_radial.py`, `code/no189/`: our independent checks of the new results.
- `verify_all.sh`: runs every check (`PYTHON=... ./verify_all.sh`; needs numpy, networkx and ortools for the template
  search only).

## Use of AI

AI assistants were used for the search and verification programs and a first draft of the text. Specifically, the
construction was proposed by GPT-6.2 Astra and further audited by Claude Opus 5.5, which the author worked with to
draft the first version of the note. The author has verified and finalized all results and text independently.
