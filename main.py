"""Exact minimum vertex cover sizes for a batch of small graphs.

Minimum vertex cover = N - (maximum independent set size), so each graph
is solved as a maximum independent set (MIS) problem on bitmasks:

* connected components are solved separately (disjoint unions stay cheap);
* bipartite components are solved exactly by maximum matching (Koenig);
* very sparse leafy components use branch-and-bound with degree<=1
  reductions, branching on a maximum-degree vertex;
* everything else uses a Tomita-style maximum-clique search on the
  complement graph with a greedy-colouring bound (BBMC bitmask form),
  seeded with a greedy independent set as the initial lower bound and,
  unless dense, relabelled lowest-degree first so the colouring bound
  tightens on reducible graphs.

Reads the single .in file in MAKEFUN_INPUT_DIR (fallback /input) and
writes one answer per line to the matching .out file in
MAKEFUN_OUTPUT_DIR (fallback /output).
"""

import os
import sys

sys.setrecursionlimit(10000)


def greedy_independent(adj, degs):
    """Greedy MIS taking lowest-degree vertices first; a lower bound."""
    blocked = 0
    cnt = 0
    for v in sorted(range(len(adj)), key=degs.__getitem__):
        if not (blocked >> v) & 1:
            cnt += 1
            blocked |= adj[v] | (1 << v)
    return cnt


def bipartite_alpha(adj, n):
    """MIS size if the graph is bipartite, else None (Koenig: n - matching)."""
    color = [-1] * n
    for s in range(n):
        if color[s] >= 0:
            continue
        color[s] = 0
        stack = [s]
        while stack:
            v = stack.pop()
            mm = adj[v]
            cv = color[v] ^ 1
            while mm:
                lsb = mm & -mm
                u = lsb.bit_length() - 1
                mm ^= lsb
                if color[u] < 0:
                    color[u] = cv
                    stack.append(u)
                elif color[u] != cv:
                    return None
    match_r = [-1] * n

    def augment(v, seen):
        mm = adj[v]
        while mm:
            lsb = mm & -mm
            u = lsb.bit_length() - 1
            mm ^= lsb
            if seen[u]:
                continue
            seen[u] = True
            if match_r[u] < 0 or augment(match_r[u], seen):
                match_r[u] = v
                return True
        return False

    matching = 0
    for v in range(n):
        if color[v] == 0 and augment(v, [False] * n):
            matching += 1
    return n - matching


def branch_alpha(adj, n, degs):
    """MIS branch-and-bound: leaf reductions + branch on max-degree vertex."""
    best = greedy_independent(adj, degs)

    def rec(mask, depth):
        nonlocal best
        while mask:
            max_v = -1
            max_d = -1
            leaf_v = -1
            mm = mask
            while mm:
                lsb = mm & -mm
                v = lsb.bit_length() - 1
                mm ^= lsb
                d = (adj[v] & mask).bit_count()
                if d <= 1:
                    leaf_v = v
                    break
                if d > max_d:
                    max_d = d
                    max_v = v
            if leaf_v >= 0:
                # A vertex of degree <= 1 is in some maximum independent set.
                depth += 1
                mask &= ~(adj[leaf_v] | (1 << leaf_v))
                continue
            break
        if not mask:
            if depth > best:
                best = depth
            return
        if depth + mask.bit_count() <= best:
            return
        v = max_v
        rec(mask & ~(adj[v] | (1 << v)), depth + 1)  # take v
        rec(mask & ~(1 << v), depth)                 # drop v

    rec((1 << n) - 1, 0)
    return best


def clique_alpha(adj, n, degs):
    """MIS as max clique in the complement, colouring bound (Tomita/BBMC)."""
    if sum(degs) <= 10 * n:
        # Relabel lowest-degree first: the colouring scan then meets the
        # vertices that are hardest to cover first, which tightens the
        # bound a lot on leaf-heavy and reducible graphs. Dense graphs
        # skip this; their bound is already tight and relabelling costs
        # a pass over every edge.
        order = sorted(range(n), key=degs.__getitem__)
        pos = [0] * n
        for i, v in enumerate(order):
            pos[v] = i
        sub = [0] * n
        for i, v in enumerate(order):
            mm = adj[v]
            s = 0
            while mm:
                lsb = mm & -mm
                s |= 1 << pos[lsb.bit_length() - 1]
                mm ^= lsb
            sub[i] = s
        adj = sub
        degs = [degs[v] for v in order]
    full = (1 << n) - 1
    # closed[v] = complement closed neighbourhood of v (v plus its
    # non-neighbours in the original graph).
    closed = [full ^ adj[i] for i in range(n)]
    best = greedy_independent(adj, degs)

    def expand(depth, cand):
        nonlocal best
        # Greedy colouring of the complement: one colour class is a clique
        # of the original graph, so the colour count bounds any MIS inside.
        order = []
        colors = []
        uncolored = cand
        color = 0
        while uncolored:
            color += 1
            avail = uncolored
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                order.append(v)
                colors.append(color)
                uncolored ^= lsb
                avail &= ~closed[v]
        for i in range(len(order) - 1, -1, -1):
            if depth + colors[i] <= best:
                return
            v = order[i]
            new_cand = cand & (closed[v] ^ (1 << v))
            if new_cand:
                expand(depth + 1, new_cand)
            elif depth + 1 > best:
                best = depth + 1
            cand &= ~(1 << v)

    expand(0, full)
    return best


def component_alpha(adj, n):
    degs = [a.bit_count() for a in adj]
    avg = sum(degs) / n
    if avg <= 10.0:
        alpha = bipartite_alpha(adj, n)
        if alpha is not None:
            return alpha
    if avg <= 3.6 and min(degs) <= 2:
        # Very sparse and leafy: leaf reductions cascade and finish
        # before the colouring search gets going. Denser sparse graphs
        # (regular, triangle-free, reducible cores) go to the clique
        # search, whose degree-ordered colouring bound beats branching.
        return branch_alpha(adj, n, degs)
    return clique_alpha(adj, n, degs)


def relabel(adj, comp, n):
    verts = []
    mm = comp
    while mm:
        lsb = mm & -mm
        verts.append(lsb.bit_length() - 1)
        mm ^= lsb
    pos = [-1] * n
    for i, v in enumerate(verts):
        pos[v] = i
    sub = [0] * len(verts)
    for i, v in enumerate(verts):
        mm = adj[v] & comp
        s = 0
        while mm:
            lsb = mm & -mm
            s |= 1 << pos[lsb.bit_length() - 1]
            mm ^= lsb
        sub[i] = s
    return sub, len(verts)


def alpha_of(adj, n):
    mask = 0
    for i in range(n):
        if adj[i]:
            mask |= 1 << i
    if not mask:
        return n
    degs_sum = sum(a.bit_count() for a in adj)
    if degs_sum > 14 * n:
        # Dense: one search on the whole graph; colouring bound is tight
        # and component splitting would only add relabelling overhead.
        return component_alpha(adj, n)
    # Split into connected components over the non-isolated vertices.
    comps = []
    rest = mask
    while rest:
        comp = 0
        frontier = rest & -rest
        while frontier:
            comp |= frontier
            nb = 0
            mm = frontier
            while mm:
                lsb = mm & -mm
                nb |= adj[lsb.bit_length() - 1]
                mm ^= lsb
            frontier = nb & rest & ~comp
        comps.append(comp)
        rest &= ~comp
    isolated = n - mask.bit_count()
    if len(comps) == 1:
        if isolated == 0:
            return component_alpha(adj, n)
        sub, cn = relabel(adj, comps[0], n)
        return isolated + component_alpha(sub, cn)
    total = isolated
    for comp in comps:
        if comp & (comp - 1) == 0:
            total += 1
            continue
        sub, cn = relabel(adj, comp, n)
        total += component_alpha(sub, cn)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = list(map(int, fh.read().split()))
    answers = []
    idx = 1
    for _ in range(data[0]):
        n = data[idx]
        m = data[idx + 1]
        idx += 2
        adj = [0] * n
        for _ in range(m):
            u = data[idx]
            v = data[idx + 1]
            idx += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        answers.append(str(n - alpha_of(adj, n)))
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
