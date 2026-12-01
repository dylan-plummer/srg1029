# Regular graphs from the eight lines through a point

The construction gives **56,115,878 additional pairwise nonisomorphic strongly regular graphs with parameters (1030,525,260,275)** and their degree-504 complements. Their full automorphism groups are cyclic of order six. The campaign's lower bound for this complementary pair rises from 291,786,523,743,704 to **291,786,579,859,582**. The two-graphs and the existence of the row were established earlier. [Earlier catalogue](../../README.md) · [Brouwer's table](https://aeb.win.tue.nl/graphs/srg/srgtab1001-1050.html)

## The construction

Use one of the balanced schedules of eight labellings of the 21 edges of the complete graph on seven symbols. The ordinary vertices are pairs consisting of an edge label and a point of the affine plane over the field of seven elements. Add the isolated vertex at infinity of the earlier construction.

Fix the plane origin. Give each of the eight lines through it a spanning regular subgraph of the complete graph on the seven symbols, interpreted in that line's labelling. Require every edge label to occur on exactly four of the eight lines. Switch on all 21 labels at the origin. At each other point switch on exactly the labels assigned to the unique line joining it to the origin. Leave infinity outside the cut. Every label occurs at the origin and at 24 other points.

For the counted family use the first four charts of each schedule on one side and the remaining four on the other. Independently select a triangle and a disjoint four-cycle in every chart. Require the four edge sets on either side to have the same sum of indicator vectors on the 21 labels. Use these subgraphs on the first side and their complements on the second. Interchanging the sides gives another family. The eight regular subgraphs then meet the four-occurrences condition.

## Why the graph is strongly regular

Write $A$ for the 1029-vertex adjacency before switching and $f(z)$ for the column of 21 indicators at the plane point $z$. Let $N_d$ be the edge-by-symbol incidence matrix of chart $d$. The cross block for distinct points joined in direction $d$ is $K_d=J+I-N_dN_d^T$. Its entries indicate disjoint edges. Balance says $\sum_d K_d=4(J-I)$. Within a point the adjacency is $J-I$.

For each direction let $t_d(z)$ be the sum of the label indicators on the affine line through $z$ in direction $d$. Denote its total multiplicity by $|t_d(z)|$. If the assigned subgraph is $B_d$, the central line has multiplicity vector $\mathbf1+6\mathbf1_{B_d}$. Any parallel noncentral line meets the other seven central lines once each, giving $4\mathbf1-\mathbf1_{B_d}$. Both have equal degrees at the seven symbols in chart $d$. Consequently

$$
 K_dt_d(z)=t_d(z)+\frac{3}{7}|t_d(z)|\mathbf1.
$$

The eight lines through $z$ count every other point once and $z$ eight times. Since each label occurs 25 times, $\sum_dt_d(z)=25\mathbf1+7f(z)$. The total size of the cut is 525. Direct substitution gives

$$
 (Af)(z)=-3(J-I)f(z)+\sum_d K_dt_d(z)=250\mathbf1+10f(z).
$$

The bordered Seidel matrix $S$ therefore has $\mathbf1-2f$ in its $-21$ eigenspace, extending $f$ by zero at infinity. After switching, every row sum is $-21$, giving degree 525. The restricted adjacency eigenvalues are 10 and $-25$, since the Seidel roots are 49 and $-21$. Their sum and product give $\lambda=260$ and $\mu=275$.

There is also a converse for all cuts invariant under scalar multiplications about the origin, normalized to omit infinity. A degree-525 cut has size 525 and satisfies $Af=250\mathbf1+10f$. Distinct label fibres contribute 25 neighbours each and the fibres themselves are independent. Summing that equation over one fibre shows that its cut size is 25. The scalar orbits there have sizes one and six, so the centre is selected and exactly four of the eight six-point orbits are selected. To see why chart regularity is necessary, sum the adjacency equation on two parallel lines and take the difference. If $u$ denotes the difference in their multiplicity vectors, all nonparallel directions cancel, giving

$$
 (7K_d-3(J-I))u=10u,\qquad 7N_dN_d^T u=4Ju .
$$

Since $N_d^TN_d=5I+J$ and $N_d\mathbf1=2\mathbf1$, the coordinates of $N_d^Tu$ are constant. Taking one central and one noncentral line gives $u=7\mathbf1_{B_d}-3\mathbf1$, so $B_d$ is regular. Thus the eight-regular-subgraph description characterizes every scalar-invariant cut of this degree at the fixed centre.

## Counting and distinguishing ordinary graphs

There are $\binom73\cdot3=105$ triangle–four-cycle factors in each chart. For a fixed choice of the two groups of four charts, the two enumeration programs tally all $105^4=121,550,625$ ordered four-factor choices on each side. Joining the two tallies on their full 21 edge multiplicities gives the following counts.

| Unordered schedule in the campaign catalogue | Balanced choices for the specified four charts on each side |
|---|---:|
| 1 | 548,428 |
| 2 | 550,930 |
| 3 | 551,109 |

Each schedule has 17 distinct direction placements whose full two-graph group has order 294. The known translations and nonzero scalar multiplications already give 294 automorphisms fixing infinity and acting trivially on labels. Hence these exhaust the two-graph group in each of those placements. The placements represent 51 different two-graphs. [Seed classification and the intrinsic infinity certificate](../schedule_trades_20261125/RESULTS.txt) · [Placements](../schedule_trades_20261125/placements.tsv)

A graph isomorphism must preserve the two-graph. Within a placement it fixes infinity, so it maps the normalized cut to the normalized cut. The unique point carrying 21 negative labels determines the centre. A group element fixing that centre acts by a scalar and preserves all eight rays and all labels. Each assignment in the count therefore gives a separate ordinary isomorphism class and its full group is precisely the six scalars. Reversing the sides interchanges which four directions have seven labels and is also distinct. This gives $2\cdot17\cdot(548428+550930+551109)=56,115,878$.

The ordered numbers of plane points carrying seven and fourteen negative labels are $(24,24)$. The earlier families have $(0,0)$, $(7,7)$, $(15,3)$, $(6,6)$, $(10,10)$ or $(12,12)$. The two-graph isomorphisms preserve the point partition and the normalized cut, so these counts distinguish every new graph from each family in the earlier lower bound. [Earlier disjointness and counts](../affine_switches_20261125/RESULTS.txt)

## Replay

Run these commands in this directory with the campaign's srg Python environment. The first reconstructs the two graph6 witnesses from the compact recipe. The second also regenerates the recipe and the three counts using C++. The third checks all 529,935 unordered vertex pairs in each exported file with bitset intersections, checks complementation, computes the full group orders with bliss, verifies the six scalar permutations, checks every affine line, and independently recomputes all three counts with NumPy.

```sh
python construct.py
python construct.py --count
python audit.py --count
```

[Degree-525 graph](srg1030_525.g6) · [Degree-504 complement](srg1030_504.g6) · [Recipe](recipe.json) · [Audit output](audit.log)
