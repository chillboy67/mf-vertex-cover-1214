"""Exact minimum vertex cover for batches of up to 64 graphs (N <= 40).

Reads the batch from the only file in /input and writes one integer per
graph to /output/<id>.out, as graded.  With explicit file arguments, or
with no /input directory, it reads stdin and writes stdout instead, so
the public sample can be checked locally.

Method (answer = N - size of a maximum independent set):
  * bitmask adjacency throughout;
  * kernel reductions first: isolated vertices and leaves join the
    independent set (a leaf's neighbour leaves with it), and so does a
    degree-2 vertex whose two neighbours are adjacent;
  * the remaining core is split into connected components, each solved
    on its own (a cycle component contributes half its vertices);
  * a component is finished either by a bitset maximum-clique search
    on the complement graph with a greedy-colouring bound (BBMC style),
    or by branch-and-bound on a maximum-degree vertex with the same
    reductions and memoisation, whichever suits its degree profile:
    denser or near-regular cores take the clique search, sparse
    irregular cores take the branching search.
"""

import os
import sys

BITS = [1 << i for i in range(40)]


def alpha_clique(mask, adj, closed):
    """Maximum independent set size of the core `mask`, via maximum
    clique on the complement graph with a colouring bound."""
    cadj = [mask ^ a ^ b for a, b in zip(adj, BITS)]
    # Lower bound: greedy independent set, lowest degree first.
    verts = []
    m = mask
    while m:
        b = m & -m
        m ^= b
        verts.append(b.bit_length() - 1)
    verts.sort(key=lambda v: (adj[v] & mask).bit_count())
    best = 0
    cand = mask
    for v in verts:
        if (cand >> v) & 1:
            best += 1
            cand &= ~closed[v]

    def expand(depth, p):
        nonlocal best
        # Greedy colouring of the complement: one colour class is a
        # clique of the original graph, so the colour of a vertex
        # bounds any independent set drawn from it and earlier vertices.
        order = []
        colours = []
        rest = p
        colour = 0
        put_v = order.append
        put_c = colours.append
        while rest:
            colour += 1
            avail = rest
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                put_v(v)
                put_c(colour)
                rest ^= b
                avail &= ~cadj[v]
                avail ^= b
        for i in range(len(order) - 1, -1, -1):
            if depth + colours[i] <= best:
                return
            v = order[i]
            new_p = p & cadj[v]
            if new_p:
                expand(depth + 1, new_p)
            elif depth + 1 > best:
                best = depth + 1
            p ^= BITS[v]

    expand(0, mask)
    return best


def alpha_branch(mask, adj, closed):
    """Maximum independent set size of the core `mask`, by branching on
    a maximum-degree vertex (take it, or drop it) with leaf/triangle
    reductions and memoisation on the remaining mask."""
    memo = {}

    def search(mask):
        got = memo.get(mask)
        if got is not None:
            return got
        start = mask
        taken = 0
        while True:
            scan = mask
            changed = False
            branch_v = -1
            branch_d = 1
            while scan:
                b = scan & -scan
                v = b.bit_length() - 1
                scan ^= b
                if not b & mask:
                    continue
                nb = adj[v] & mask
                d = nb.bit_count()
                if d <= 1:
                    taken += 1
                    mask &= ~closed[v] if d else ~b
                    changed = True
                    if not mask:
                        break
                elif d == 2:
                    a = (nb & -nb).bit_length() - 1
                    c = (nb ^ BITS[a]).bit_length() - 1
                    if (adj[a] >> c) & 1:
                        taken += 1
                        mask &= ~(b | BITS[a] | BITS[c])
                        changed = True
                        if not mask:
                            break
                    elif d > branch_d:
                        branch_d = d
                        branch_v = v
                elif d > branch_d:
                    branch_d = d
                    branch_v = v
            if not mask or not changed:
                break
        if not mask:
            memo[start] = taken
            return taken
        take = 1 + search(mask & ~closed[branch_v])
        drop = search(mask ^ BITS[branch_v])
        result = taken + (take if take > drop else drop)
        memo[start] = result
        return result

    return search(mask)


def cover_size(n, adj):
    """Exact minimum vertex cover size of one graph."""
    if n == 0:
        return 0
    closed = [a | b for a, b in zip(adj, BITS)]
    mask = (1 << n) - 1
    taken = 0
    degs = [a.bit_count() for a in adj]
    if min(degs) <= 2:
        # Kernel reductions: isolated vertices, leaves, and degree-2
        # vertices in a triangle all join some maximum independent set.
        while True:
            scan = mask
            changed = False
            while scan:
                b = scan & -scan
                v = b.bit_length() - 1
                scan ^= b
                if not b & mask:
                    continue
                nb = adj[v] & mask
                d = nb.bit_count()
                if d <= 1:
                    taken += 1
                    mask &= ~closed[v] if d else ~b
                    changed = True
                    if not mask:
                        break
                elif d == 2:
                    a = (nb & -nb).bit_length() - 1
                    c = (nb ^ BITS[a]).bit_length() - 1
                    if (adj[a] >> c) & 1:
                        taken += 1
                        mask &= ~(b | BITS[a] | BITS[c])
                        changed = True
                        if not mask:
                            break
            if not mask or not changed:
                break
        if not mask:
            return n - taken
        degs = None
    alpha = taken
    remaining = mask
    while remaining:
        # Flood one connected component of the core, gathering its
        # degree profile on the way.
        comp = remaining & -remaining
        frontier = comp
        k = 0
        deg_sum = 0
        deg_min = 99
        deg_max = 0
        while frontier:
            expand = 0
            fr = frontier
            while fr:
                b = fr & -fr
                v = b.bit_length() - 1
                fr ^= b
                expand |= adj[v]
                d = degs[v] if degs is not None else (adj[v] & mask).bit_count()
                k += 1
                deg_sum += d
                if d < deg_min:
                    deg_min = d
                if d > deg_max:
                    deg_max = d
            frontier = expand & remaining & ~comp
            comp |= frontier
        remaining ^= comp
        if deg_max <= 2:
            alpha += k // 2  # a cycle
        elif deg_sum >= 6 * k or deg_max - deg_min <= 3:
            alpha += alpha_clique(comp, adj, closed)
        else:
            alpha += alpha_branch(comp, adj, closed)
    return n - alpha


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return []
    answers = []
    i = 1
    for _ in range(nums[0]):
        n = nums[i]
        m = nums[i + 1]
        i += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[i]
            v = nums[i + 1]
            i += 2
            adj[u] |= BITS[v]
            adj[v] |= BITS[u]
        answers.append(cover_size(n, adj))
    return answers


def main():
    argv = sys.argv
    in_path = None
    out_path = None
    if len(argv) > 1:
        in_path = argv[1]
        if len(argv) > 2:
            out_path = argv[2]
    else:
        try:
            names = os.listdir("/input")
        except OSError:
            names = []
        if names:
            name = min(names)
            in_path = "/input/" + name
            stem = name[:-3] if name.endswith(".in") else name
            out_path = "/output/" + stem + ".out"
    if in_path is None:
        data = sys.stdin.buffer.read()
    else:
        with open(in_path, "rb") as fh:
            data = fh.read()
    text = "".join("%d\n" % a for a in solve(data))
    if out_path is None:
        sys.stdout.write(text)
    else:
        try:
            with open(out_path, "w") as fh:
                fh.write(text)
        except FileNotFoundError:
            os.makedirs(os.path.dirname(out_path), exist_ok=True)
            with open(out_path, "w") as fh:
                fh.write(text)


if __name__ == "__main__":
    main()
