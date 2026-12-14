"""Minimum vertex cover sizes for a batch of small graphs.

Reads the only file in /input, writes one answer per graph to the
matching file in /output.  A minimum vertex cover is the complement
of a maximum independent set, so most graphs are solved that way:
sparse ones by branching on a vertex of most neighbours (taking a
vertex of at most one neighbour outright), denser ones as a maximum
clique in the complement graph with a greedy colouring bound.
Bipartite components are answered by a maximum matching (Koenig).
Adjacency is kept in Python integers used as bitsets.
"""

import os


def cover_bipartite(adj, verts, side):
    """Maximum matching size in a bipartite component (Kuhn)."""
    match_to = {}

    def augment(u, seen):
        nbrs = adj[u]
        while nbrs:
            lsb = nbrs & -nbrs
            v = lsb.bit_length() - 1
            nbrs ^= lsb
            if v in seen:
                continue
            seen.add(v)
            if v not in match_to or augment(match_to[v], seen):
                match_to[v] = u
                return True
        return False

    size = 0
    left = [u for u in verts if side[u] == 0]
    left.sort(key=lambda u: adj[u].bit_count(), reverse=True)
    for u in left:
        if augment(u, set()):
            size += 1
    return size


def cover_sparse(adj, mask):
    """n - alpha by branching; adj/mask are over the whole graph."""
    memo = {}

    def alpha(m):
        if not m:
            return 0
        got = memo.get(m)
        if got is not None:
            return got
        rest = m
        pick = -1
        pick_deg = -1
        while rest:
            lsb = rest & -rest
            v = lsb.bit_length() - 1
            rest ^= lsb
            deg = (adj[v] & m).bit_count()
            if deg <= 1:
                pick = v
                pick_deg = deg
                break
            if deg > pick_deg:
                pick_deg = deg
                pick = v
        if pick_deg <= 1:
            ans = 1 + alpha(m & ~((1 << pick) | adj[pick]))
        else:
            take = 1 + alpha(m & ~((1 << pick) | adj[pick]))
            leave = alpha(m & ~(1 << pick))
            ans = take if take > leave else leave
        memo[m] = ans
        return ans

    return mask.bit_count() - alpha(mask)


def cover_dense(adj, verts, reorder):
    """n - alpha as a maximum clique in the complement graph."""
    n = len(verts)
    if reorder:
        verts = sorted(verts, key=lambda v: adj[v].bit_count())
    pos = {v: i for i, v in enumerate(verts)}
    local = [0] * n
    for i, v in enumerate(verts):
        nbrs = adj[v]
        bits = 0
        while nbrs:
            lsb = nbrs & -nbrs
            w = lsb.bit_length() - 1
            nbrs ^= lsb
            j = pos.get(w)
            if j is not None:
                bits |= 1 << j
        local[i] = bits
    full = (1 << n) - 1
    comp = [full ^ local[i] ^ (1 << i) for i in range(n)]

    # Greedy independent sets give a lower bound on alpha to prune with.
    best = 0
    for mode in (0, 1):
        mask = full
        count = 0
        while mask:
            if mode == 0:
                rest = mask
                pick = -1
                pick_deg = 99
                while rest:
                    lsb = rest & -rest
                    v = lsb.bit_length() - 1
                    rest ^= lsb
                    deg = (local[v] & mask).bit_count()
                    if deg < pick_deg:
                        pick_deg = deg
                        pick = v
            else:
                pick = (mask & -mask).bit_length() - 1
            count += 1
            mask &= ~((1 << pick) | local[pick])
        if count > best:
            best = count

    best_box = [best]

    def expand(cands, depth):
        # Greedy colouring of the complement: one colour class is a
        # clique of the original graph, so colours bound alpha.
        order = []
        colours = []
        rest = cands
        colour = 0
        while rest:
            colour += 1
            avail = rest
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                order.append(v)
                colours.append(colour)
                rest &= ~lsb
                avail &= ~lsb
                avail &= ~comp[v]
        for i in range(len(order) - 1, -1, -1):
            if depth + colours[i] <= best_box[0]:
                return
            v = order[i]
            nxt = cands & comp[v]
            if nxt:
                expand(nxt, depth + 1)
            elif depth + 1 > best_box[0]:
                best_box[0] = depth + 1
            cands &= ~(1 << v)

    expand(full, 0)
    return n - best_box[0]


def solve_graph(adj, n):
    seen = [False] * n
    total = 0
    for start in range(n):
        if seen[start] or not adj[start]:
            seen[start] = True
            continue
        # One connected component, coloured as we walk it.
        verts = []
        side = {start: 0}
        stack = [start]
        seen[start] = True
        bipartite = True
        edge_ends = 0
        while stack:
            u = stack.pop()
            verts.append(u)
            edge_ends += adj[u].bit_count()
            nbrs = adj[u]
            while nbrs:
                lsb = nbrs & -nbrs
                v = lsb.bit_length() - 1
                nbrs ^= lsb
                if v not in side:
                    side[v] = side[u] ^ 1
                    seen[v] = True
                    stack.append(v)
                elif side[v] == side[u]:
                    bipartite = False
        if bipartite:
            total += cover_bipartite(adj, verts, side)
        else:
            avg_deg = edge_ends / len(verts)
            if avg_deg < 3.2:
                mask = 0
                for v in verts:
                    mask |= 1 << v
                total += cover_sparse(adj, mask)
            else:
                total += cover_dense(adj, verts, avg_deg < 4.0)
    return total


def main():
    names = os.listdir("/input")
    name = names[0]
    with open("/input/" + name, "rb") as fh:
        nums = list(map(int, fh.read().split()))
    out = []
    i = 1
    for _ in range(nums[0]):
        n, m = nums[i], nums[i + 1]
        i += 2
        adj = [0] * n
        for _ in range(m):
            u, v = nums[i], nums[i + 1]
            i += 2
            if u != v:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
        out.append(str(solve_graph(adj, n)))
    stem = name[:-3] if name.endswith(".in") else name
    with open("/output/" + stem + ".out", "w") as fh:
        fh.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
