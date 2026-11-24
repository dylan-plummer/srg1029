# Strongly regular graphs on 1029 and 1030 vertices

This repository contains graphs, code and a short note (`note/srg1029.pdf`) for the results below
(Dylan Plummer, 24 November 2026).

## Results

| parameters | status in Brouwer's table (checked 24 Nov 2026) | here |
|---|---|---|
| srg(1029, 500, 235, 250) and complement (1029, 528, 277, 264) | open (`?`) | a Cayley graph on SmallGroup(1029,13), plus a second, non-isomorphic graph |
| srg(1030, 490, 225, 240) and complement (1030, 539, 288, 275) | open (`?`) | switching of the regular two-graph |
| srg(1030, 525, 260, 275) and complement (1030, 504, 253, 240) | open (`?`) | switching of the regular two-graph |
| regular two-graph on 1030 points | new (its existence was equivalent to the 1029 row) | Seidel spectrum 49^309, (−21)^721; 80 inequivalent ones |

Lower bounds on the number of non-isomorphic graphs (exact counts for the constructions in Section 4 of the note;
complements counted once):

| parameters | class switchings | mixed switchings | total |
|---|---|---|---|
| (1029, 500, 235, 250) | descendants of 80 two-graphs | | 1,040 |
| (1030, 490, 225, 240) | 16,124,160 | 42,094,080 | 58,218,240 |
| (1030, 504, 253, 240) | 9,827,862,212,192 | 110,235,112,869,600 | 120,062,975,081,792 |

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
- `verify_all.sh`: runs every check (`PYTHON=... ./verify_all.sh`; needs numpy, networkx and ortools for the template
  search only).

## Use of AI

AI assistants were used for the search and verification programs and a first draft of the text. Specifically, the
construction was proposed by GPT-6.2 Astra and further audited by Claude Opus 5.5, which the author worked with to
draft the first version of the note. The author has verified and finalized all results and text independently.
