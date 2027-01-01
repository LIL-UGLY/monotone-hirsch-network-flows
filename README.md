# Monotone Hirsch Bounds and Shortest Pivot Paths in Network Flow Polyhedra

**Kong Hanbo · Xiamen University**  
Research preprint · revised December 19, 2026 · [Version 1.1.0](https://github.com/LIL-UGLY/monotone-hirsch-network-flows/releases/tag/v1.1.0)

[Read the paper (PDF)](paper/preprint.pdf) · [LaTeX source](paper/preprint.tex) · [中文导读](README.zh-CN.md) · [Citation](CITATION.cff) · [Verification scripts](supplement/)

How short a path can we construct to a prescribed optimal network flow, and how hard is it to find the shortest one?

## What changed in version 1.1.0

The revision adds a fixed-target approximation guarantee in Section 7, a sufficient condition for the sharper transportation bound in Section 11 and two independent checks of the shared-star examples. The [first version](https://github.com/LIL-UGLY/monotone-hirsch-network-flows/releases/tag/v1.0.0) remains available with its original four suites.

## Results

For a starting vertex and a prescribed optimal vertex, let $F$ be their smallest common face, $D$ its dimension and $f(F)$ its number of relative facets.

- **Monotone paths.** The paper gives a path of at most $f(F)-D$ edges inside $F$ along which the objective never decreases. The construction allows degeneracy, ties and unbounded network flow polyhedra. Both endpoints are supplied. On an $r$ by $n$ transportation table this gives at most $r+n-1$ steps.
- **Approximation.** On a nondegenerate transportation table with a unique optimum, the algorithm constructs a strictly improving path at most five times as long as a shortest unrestricted path.
- **Shortest paths.** On a family of uniform transportation tables with $r\ge 3$ rows and $4r-1$ columns, the shortest-path problem is APX-complete under PTAS reductions for unrestricted, nondecreasing and strictly improving paths. For each size the reward and destination are fixed. In the reduction from vertex cover, the minimum length is $2m+\tau(G)$ for a simple graph $G$ on $r-1$ vertices with maximum degree at most three, $m$ edges and vertex cover number $\tau(G)$.
- **Fixed target.** On the uniform tables, the direct rule gives a factor of three from any start to the specified reference star. For the encoded starts the vertex-cover construction yields a factor of $4/3$.
- **Shared stars.** Section 11 gives a sufficient condition on ordered blocks of leaves for a path with at most $D+r-1$ pivots. Whether this bound holds for every transportation table remains open.

Sections 2–4 and 8–10 develop the network argument. Sections 5–7 establish the distance formula, approximation guarantees and hardness.

## Reproduce the checks

Download the [versioned archive](https://github.com/LIL-UGLY/monotone-hirsch-network-flows/releases/download/v1.1.0/monotone-hirsch-network-flows-v1.1.0.zip), extract it and run the following command from the directory containing this README. Use Python 3.12 with assertions enabled. No external Python packages, solver or network access are required.

```sh
python -B replay.py
```

The [verification guide](VERIFICATION.md) describes all seven suites and their scope. The runner checks [SHA-256 hashes](SHA256.txt) first and compares computed output with the saved results. Run it before rebuilding the paper. A new PDF build may produce different bytes.

| Entry point | What it checks |
| --- | --- |
| [Direct paths](supplement/bridge.py) | Direct pivots, graph searches under three edge rules, the cover formula and rational examples |
| [Fixed reference star](supplement/fixed_star.py) | Row cuts and direct paths for 417 cases on three to eight rows |
| [Networks](supplement/network/verify.py) | Bounds, lifts, ranks, facets and block decomposition |
| [Vertex cover](supplement/transport/cover/verify.py) | Fixed objective, construction from covers and small shortest-path counts |
| [Transportation](supplement/transport/replay.py) | Structural conditions, width splits and tree-edge assignments |
| [Shared-star examples](supplement/star/replay.py) | Ranks, short examples and the six-leaf chain |
| [Independent check](supplement/star/independent.py) | A second reconstruction from the manuscript tables and bipartite supports |

The direct test calls the route routine in [solver.py](supplement/network/solver.py) on unperturbed flows. Projected paths from the general solver can have flat steps. The finite tests check the implementation. The proofs are in the paper.

## Build the paper

In a separate copy of the repository, use Tectonic with TikZ.

```sh
cd paper
tectonic preprint.tex
```

The [author wrapper](paper/preprint.tex) loads the shared [manuscript](paper/main.tex).

## Related preprint

[The bounded Klee–Walkup polytope](https://github.com/LIL-UGLY/q4-circuit-hirsch/tree/v1.0.0) concerns maximal circuit steps, which may stop away from vertices. The network paths in this paper follow edges.

## Status and attribution

This is a preprint awaiting peer review. The paper discloses the use of OpenAI Codex in the research, writing and verification. Please cite the preprint using [CITATION.cff](CITATION.cff). See the [rights notice](LICENSE) for terms.
