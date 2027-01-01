# Reproducing the numerical checks

Extract the archive into an empty directory. In that directory run

```sh
python -B replay.py
```

Use Python 3.12 with assertions enabled. Only the standard library is required.
The script requires and checks the root SHA-256 manifest. It runs the seven
suites below and compares saved results line by line. A successful run ends with
`PASS all seven suites`. Run the checks before rebuilding the PDF, since a new
build may change its hash.

| Entry under `supplement/` | Checks |
|---|---|
| [bridge.py](supplement/bridge.py) | Unperturbed pivots, rational examples, three shortest-path searches and the cover formula |
| [fixed_star.py](supplement/fixed_star.py) | The Section 7 factor of three for the fixed reference target, using row cuts and direct pivots |
| [network/verify.py](supplement/network/verify.py) | One-sided and bounded networks, degenerate lifts, ranks, facets and block decomposition |
| [transport/cover/verify.py](supplement/transport/cover/verify.py) | Cover recovery, the fixed destination and reward, and small shortest-path counts |
| [transport/replay.py](supplement/transport/replay.py) | Sufficient conditions for short paths, split widths and tree assignments |
| [star/replay.py](supplement/star/replay.py) | Contracted graph ranks, two pairs, the six-leaf chain and dense stars |
| [star/independent.py](supplement/star/independent.py) | Independent reconstruction from the manuscript data and checks on bipartite supports |

The fixed-target test checks 417 cases on 3 to 8 rows. These include the reference
table itself, permuted northwest-corner starts and private column swaps.
For each target cell it deletes the cell from the support union and uses all
row subset inequalities to decide whether a feasible flow remains. It checks
the three counts against D separately and the route length against their sum.
It uses the direct path implementation from bridge.py. The row cut test is
exponential and serves only as a small-instance check.

The star checks use [order.tex](paper/star/order.tex), [pairplot.tex](paper/star/pairplot.tex),
[example.tex](paper/star/example.tex), [trace.tex](paper/star/trace.tex) and
[family.tex](paper/star/family.tex). For each of four orientations the two programs
find 1,716 reachable states, 2,728 transitions and 581 dead ends under the
single-exit rule on the chain. No reachable state has an acyclic remainder.
They also verify the 14-edge path with the relaxed rule. For 8, 12 and 16
leaves, they check dense examples of lengths 60, 138 and 248 with peak exit
counts 2, 3 and 4, respectively.

In the star logs, mode 0 is the original instance and mode 3 applies both
transformations. The contracted check uses 1 for complementation and 2 for
swapping endpoints. The bipartite check uses the opposite numbering for
these two modes. It also uses the left-to-right order in the chain drawing.

These finite tests overlap and do not prove the general results. The direct
strict-improvement test uses unperturbed flows. Projection from a perturbed
network can produce steps on which the original reward is constant.
