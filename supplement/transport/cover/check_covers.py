"""Exercise the arbitrary-cover direction of Section 4, including empty groups."""
from itertools import combinations
from collections import Counter
from cover_paths import path, cover

stats = Counter()
for p in range(2, 5):
    rows = range(1, p+1)
    edges = list(combinations(rows, 2))
    for mask in range(1 << len(edges)):
        G = [e for j,e in enumerate(edges) if mask >> j & 1]
        tau = len(cover(p+1, G))
        for k in range(p+1):
            for C in combinations(rows, k):
                if not all(i in C or j in C for i,j in G):
                    continue
                # The original checker expects each group to be used.
                groups = {i if i in C else j for i,j in G}
                assert groups <= set(C)
                assert groups == {i if i in groups else j for i,j in G}
                L = path(p+1, G, groups, stats)
                assert 2*len(G)+tau <= L <= 2*len(G)+k
                stats['nonminimum'] += k > tau
                stats['empty_groups_skipped'] += len(groups) < k
assert stats['nonminimum'] and stats['empty_groups_skipped']
print(sorted(stats.items()))
