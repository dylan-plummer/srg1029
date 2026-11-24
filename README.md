# Strongly regular graphs on 1029 and 1030 vertices

This repository contains graphs, code and a short note (`note/srg1029.pdf`) for the results below
(Dylan Plummer, 24 November 2026).

## Results

| parameters | status in Brouwer's table (checked 24 Nov 2026) | here |
|---|---|---|
| srg(1029, 500, 235, 250) and complement (1029, 528, 277, 264) | open (`?`) | a Cayley graph on SmallGroup(1029,13), plus a second, non-isomorphic graph |
| srg(1030, 490, 225, 240) and complement (1030, 539, 288, 275) | open (`?`) | switching of the regular two-graph |
| srg(1030, 525, 260, 275) and complement (1030, 504, 253, 240) | open (`?`) | switching of the regular two-graph |
| regular two-graph on 1030 points | new (its existence was equivalent to the 1029 row) | Seidel spectrum 49^309, (−21)^721 |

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
- **Template.**
  - The same construction with other balanced families of graphs on the parallel classes reaches only three other
    open rows with v ≤ 1300:
    - (189,88,37,44): 4 copies of T(7);
    - (576,245,112,98): 5 copies of T(9);
    - (640,315,170,140): impossible, since it would need a Hadamard matrix of order 10.
  - It reproduces (96,20,4,4) and (250,81,24,27) as controls (`code/tdecomp.py`).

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
- `verify_all.sh`: runs every check (`PYTHON=... ./verify_all.sh`; needs numpy, networkx and ortools for the template
  search only).

## Use of AI

AI assistants were used for the search and verification programs and a first draft of the text. Specifically, the
construction was proposed by GPT-6.2 Astra and further audited by Claude Opus 5.5, which the author worked with to
draft the first version of the note. The author has verified and finalized all results and text independently.
