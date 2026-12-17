# Monotone Hirsch Bounds and Shortest Pivot Paths in Network Flow Polyhedra

**Kong Hanbo · Xiamen University**  
Research preprint · December 17, 2026 · [Version 1.0.0](https://github.com/LIL-UGLY/monotone-hirsch-network-flows/releases/tag/v1.0.0)

[Read the paper (PDF)](paper/preprint.pdf) · [LaTeX source](paper/main.tex) · [Citation](CITATION.cff) · [Verification scripts](supplement/)

How short a path can we construct to a prescribed optimal network flow, and how hard is it to find the shortest one?

## Results

For a starting vertex and a prescribed optimal vertex, let $F$ be their smallest common face, $D$ its dimension and $f(F)$ its number of relative facets.

- **Monotone paths.** The paper gives a path of at most $f(F)-D$ edges inside $F$ along which the objective never decreases. The construction allows degeneracy, ties and unbounded network flow polyhedra. Both endpoints are supplied. On an $r$ by $n$ transportation table this gives at most $r+n-1$ steps.
- **Approximation.** On a nondegenerate transportation table with a unique optimum, the algorithm constructs a strictly improving path at most five times as long as a shortest unrestricted path.
- **Shortest paths.** On a family of uniform transportation tables with $r\ge 3$ rows and $4r-1$ columns, the shortest-path problem is APX-complete under PTAS reductions for unrestricted, nondecreasing and strictly improving paths. For each size the reward and destination are fixed. In the reduction from vertex cover, the minimum length is $2m+\tau(G)$ for a simple graph $G$ on $r-1$ vertices with maximum degree at most three, $m$ edges and vertex cover number $\tau(G)$.

Sections 2–4 and 8–10 give the network argument. Sections 5–7 prove the distance formula and hardness. The appendices establish the sharper $D+r-1$ bound under additional hypotheses. Its general validity remains open.

## Reproduce the checks

Download the [versioned archive](https://github.com/LIL-UGLY/monotone-hirsch-network-flows/releases/download/v1.0.0/monotone-hirsch-network-flows-v1.0.0.zip), extract it and run the following command from the directory containing this README. Use Python 3.12 with assertions enabled. No external Python packages, solver or network access are required.

```sh
python -B replay.py
```

The runner checks [SHA-256 hashes](SHA256.txt) first and compares computed output with the saved results. Run it before rebuilding the paper. A new PDF build may produce different bytes.

| Entry point | What it checks |
| --- | --- |
| [Direct paths](supplement/bridge.py) | Direct pivots, graph searches under three edge rules, the cover formula and rational examples |
| [Networks](supplement/network/verify.py) | Bounds, lifts, ranks, facets and block decomposition |
| [Vertex cover](supplement/transport/cover/verify.py) | Fixed objective, construction from covers and small shortest-path counts |
| [Transportation](supplement/transport/replay.py) | Structural conditions, width splits and tree-edge assignments |

The direct test calls the route routine in [solver.py](supplement/network/solver.py) on unperturbed flows. Projected paths from the general solver can have flat steps. The finite tests check the implementation. The proofs are in the paper.

## Build the paper

In a separate copy of the repository, use Tectonic with TikZ.

```sh
cd paper
tectonic preprint.tex
```

The [author wrapper](paper/preprint.tex) loads the shared [manuscript](paper/main.tex).

## Status and attribution

This is a preprint awaiting peer review. The paper discloses the use of OpenAI Codex in the research, writing and verification. Please cite the preprint using [CITATION.cff](CITATION.cff). See the [rights notice](LICENSE) for terms.
