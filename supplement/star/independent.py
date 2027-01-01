"""Read the manuscript data and check the bipartite supports independently."""
from pathlib import Path
import re
if not __debug__:
    raise SystemExit("Run without -O")
base = Path(__file__).resolve().parents[2] / "paper" / "star"
def tex(name):
    return (base / (name + ".tex")).read_text(encoding="utf8")


# Leaf indices start at 0. Row n represents the hub.
def shares(d, z):
    y = list(d)
    for (i, j), value in z.items():
        y[i] -= value
        y[j] += value
    return y


def transform(d, w, u, mode):
    if mode & 1:  # exchange endpoints
        d = shares(d, u)
        u = {(j, i): a for (i, j), a in u.items()}
    if mode & 2:  # complementary shares
        d = [a-b for a, b in zip(w, d)]
        u = {(j, i): a for (i, j), a in u.items()}
    return d, u


class Table:
    """Expand to actual cells and check positive supports by traversal."""
    def __init__(self, d, w, u, modular=True):
        self.n, self.d, self.w, self.u = len(w), d, w, u
        self.cap = w + list(u.values())
        self.ends = [(i, self.n) for i in range(self.n)] + list(u)
        self.zero = dict.fromkeys(u, 0)
        self.margins = None
        self.start = self.verify(self.zero)
        self.end = self.verify(u)
        assert len(self.start | self.end) - len(self.start) == len(u)
        assert all(0 < a < b for a, b in zip(shares(d, u), w))
        if modular:
            r = self.n + 1
            assert all(v % r == 0 for v in self.cap)
            residues = {v % r for v in self.margins}
            assert residues in ({1}, {r-1})

    def verify(self, z, last=None):
        values = shares(self.d, z) + [z[e] for e in self.u]
        r = self.n + 1
        rows = [0]*r
        support = set()
        for col, ((i, j), total, a) in enumerate(zip(self.ends, self.cap, values)):
            for row, mass in ((i, a), (j, total-a)):
                assert mass >= 0
                rows[row] += mass
                if mass:
                    support.add((row, col+r))
        if self.margins is None:
            self.margins = rows
        assert rows == self.margins
        adj = [[] for _ in range(r + len(values))]
        for i, j in support:
            adj[i].append(j)
            adj[j].append(i)
        seen, queue = {0}, [0]
        for v in queue:
            for t in adj[v]:
                if t not in seen:
                    seen.add(t)
                    queue.append(t)
        assert len(seen) == len(adj) == len(support)+1
        if last is not None:
            # The union is connected, so one new cell gives cycle rank one.
            assert len(support-last) == 1
        return support

    def replay(self, moves, stop, verbose=False):
        z, support, peak = self.zero.copy(), self.start, 0
        closed = set()
        for k, (edges, amount) in enumerate(moves, 1):
            assert edges and amount > 0
            for e in edges:
                z[e] += amount
            support = self.verify(z, support)
            y = shares(self.d, z)
            block = {i for i, a in enumerate(y) if 0 < a < self.w[i]}
            opened = {e for e in z if 0 < z[e] < self.u[e]}
            exits = sum(i in block and j not in block for i, j in opened)
            if verbose:
                print(k, amount, y, "full", sum(z[e] == self.u[e] for e in z),
                      "closed", self.n-len(block), "exits", exits)
            if k <= stop:
                assert not closed & block
                closed = set(range(self.n))-block
                peak = max(peak, exits)
            if k == stop:
                rem = {e for e in z if z[e] < self.u[e]}
                assert len({i for i, j in opened}) == len(opened)
                # Repeatedly remove all remaining source tails.
                pending = rem.copy()
                while pending:
                    heads = {j for i, j in pending}
                    old = len(pending)
                    pending = {e for e in pending if e[0] in heads}
                    assert len(pending) < old
                if verbose:
                    assert y == [336, 143, 0, 0, 129, 336]
                    assert block == {1, 4} and opened == {(0, 1), (1, 2), (4, 3), (5, 4)}
                    assert rem-opened == {(2, 3)} and exits == 2
        assert z == self.u and support == self.end
        return peak


# Check the indicated edges and all six boundary vertices of each pair.
pairs = re.findall(r"/(\d+)/(\d+)/(Low|High)/(\d+)", tex("pairplot"))
assert [row[2] for row in pairs] == ["Low", "High"]
for t, q, name, a in pairs:
    t, q, a = map(int, (t, q, a))
    assert t == min(a, 72-a) and q == 72-t
    ij, ji = (0, 1), (1, 0)
    table = Table([a]*2, [72]*2, {ij: 72, ji: 72}, False)
    steps = [([ij], t), ([ij, ji], q), ([ji], t)]
    assert table.replay(steps, 2) == 1
    last = table.start
    for x, y in [(t, 0), (72, q), (72, 72), (q, 72), (0, t), (0, 0)]:
        last = table.verify({ij: x, ji: y}, last)
    print("Pair", name, "hexagon OK", t, q, t)


# Chain coordinates follow the drawing from left to right.
names = re.findall(r"/([abc]_[12])[,}]", tex("order"))
assert names == ["c_1", "b_1", "a_1", "a_2", "b_2", "c_2"]
labels = re.findall(r"\$(\d+)\s*/\s*(\d+)\$", tex("order"))
assert len(labels) == 4
bridge = re.findall(r"(?:first|defer)\s+(\d+)", tex("order"))
assert bridge == ["7", "7"]
labels.insert(2, (bridge[1], bridge[0]))
ordinary = {}
for i, (right, left) in enumerate(labels):
    ordinary[i, i+1], ordinary[i+1, i] = int(right), int(left)
triples = [list(map(int, m)) for m in re.findall(r"\((\d+),\s*(\d+),\s*(\d+)\)", tex("example"))]
spokes, start, goal = ([c, b, a, a, b, c] for a, b, c in triples[:3])
assert triples[3:] == [[0,143,336],[0,129,336]]
assert shares(start, ordinary) == goal
moves = {}
for k, text, delta in re.findall(r"(\d+)\s*&\s*\$([^$]+)\$\s*&\s*(\d+)", tex("trace")):
    assert re.fullmatch(r"[abc]_[12](?:\\to\s*[abc]_[12]){1,2}|[abc]_[12]\\leftrightarrow\s*[abc]_[12]", text)
    nodes = [names.index(name) for name in re.findall(r"[abc]_[12]", text)]
    if "leftrightarrow" in text:
        nodes.append(nodes[0])
    assert int(k) not in moves
    moves[int(k)] = (list(zip(nodes, nodes[1:])), int(delta))
assert sorted(moves) == list(range(1, 15))
assert moves[1] == ([(3, 2)], 7) and (2, 3) in moves[11][0]
print("Trace: step amount shares(c1 b1 a1 a2 b2 c2) full closed exits")
assert Table(start, spokes, ordinary).replay([moves[k] for k in sorted(moves)], 9, True) == 2


def census(mode):
    """Single-exit search via the unique sink of the oriented open tree."""
    d, u = transform(start, spokes, ordinary, mode)
    table = Table(d, spokes, u)
    todo = [tuple(table.zero.values())]
    seen = set(todo)
    transitions = dead = dag = 0
    while todo:
        z = dict(zip(u, todo.pop()))
        old = table.verify(z)
        y = shares(d, z)
        block = [6 if 0 < y[i] < spokes[i] else i for i in range(6)]
        forced = {block[i]: (i, j) for i, j in u if 0 < z[i, j] < u[i, j]}
        sink, = (set(block) | {6}) - forced.keys()
        assert len(forced) == sum(0 < z[e] < u[e] for e in u)
        # On the original bidirected path the only simple cycles are 2-cycles.
        dag += not any(z[i, j] < u[i, j] and z[j, i] < u[j, i] for i, j in u)
        choices = [e for e in u if z[e] == 0 and block[e[0]] == sink]
        dead += not choices
        for e in choices:
            path = [e]
            while block[path[-1][1]] != sink:
                path.append(forced[block[path[-1][1]]])
                assert len(path) <= 7
            drift = shares([0]*6, dict.fromkeys(path, 1))
            limits = [u[a]-z[a] for a in path]
            for i, sign in enumerate(drift):
                if sign:
                    assert block[i] == 6 and abs(sign) == 1
                    limits.append(y[i] if sign < 0 else spokes[i]-y[i])
            delta = min(limits)
            zz = z.copy()
            for a in path:
                zz[a] += delta
            table.verify(zz, old)
            transitions += 1
            state = tuple(zz.values())
            if state not in seen:
                todo.append(state)
                seen.add(state)
    print("chain", mode, "states transitions dead DAG", len(seen), transitions, dead, dag)
    assert (len(seen), transitions, dead, dag) == (1716, 2728, 581, 0)


for mode in range(4):
    census(mode)


def dense(n, mode):
    r = n+1
    K = 2*(n-2)+1
    W, g = (8*K+8)*r, (2*K+1)*r
    w = [W]*n
    d = [g+1 if i < n//2 else W-g+1 for i in range(n)]
    u = {(i, j): ((W+r if i < j else W) if i//2 == j//2 else (r if i < j else 2*r))
         for i in range(n) for j in range(n) if i != j}
    d, u = transform(d, w, u, mode)
    table = Table(d, w, u)
    c = shares(d, u)
    outer = {e: v for e, v in u.items() if e[0]//2 != e[1]//2}
    O = [sum(v for (a, b), v in outer.items() if a == i) for i in range(n)]
    I = [sum(v for (a, b), v in outer.items() if b == i) for i in range(n)]
    for i in range(n):
        assert min(d[i], c[i], W-d[i], W-c[i]) > max(O[i], I[i])
    a = shares(d, outer)
    low, high = [], []
    for i in range(0, n, 2):
        j = i+1
        assert min(u[i, j], u[j, i]) >= W
        if d[i]+d[j]+I[i]+I[j] < W:
            low.append((i, j))
        else:
            assert d[i]+d[j]-O[i]-O[j] > W
            high.append((i, j))
    # Reverse the external order, use the larger-index leaf first within each pair.
    steps = [([e], v) for e, v in reversed(list(outer.items()))]
    suffix = []
    for j, i in high + low:
        t = min(a[i], W-a[j])
        steps += [([(i, j)], t), ([(i, j), (j, i)], u[i, j]-t)]
        suffix.append(([(j, i)], u[j, i]-u[i, j]+t))
    peak = table.replay(steps+suffix, len(steps))
    assert peak == len(low) == n//4
    row = (n, len(u), peak, len(steps+suffix), len(u)+n)
    assert row[3] == len(u) + n//2
    print("Dense", mode, row, "high/low", len(high), len(low))
    return row


rows = [tuple(map(int, row)) for row in re.findall(
    r"(\d+)\s*&\s*(\d+)\s*&\s*(\d+)\s*&\s*(\d+)\s*&\s*(\d+)", tex("family"))]
assert len(rows) == 3 and [row[0] for row in rows] == [8, 12, 16]
for row in rows:
    for mode in range(4):
        assert dense(row[0], mode) == row
print("PASS")
