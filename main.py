import os
import sys

BIT = [1 << i for i in range(64)]


def bbmc(adj, cadj, mask, degs):
    """Maximum clique size in the complement graph, restricted to mask.

    Bitset branch-and-bound (BBMC style): a greedy clique cover of the
    remaining graph (equivalently a greedy coloring of the complement)
    gives the upper bound for every branch vertex.
    """
    # Greedy incumbents: natural bit order, then ascending original degree.
    cand = mask
    best = 0
    while cand:
        lsb = cand & -cand
        best += 1
        cand &= cadj[lsb.bit_length() - 1]
    verts = []
    m = mask
    while m:
        lsb = m & -m
        verts.append(lsb.bit_length() - 1)
        m ^= lsb
    verts.sort(key=degs.__getitem__)
    bit = BIT
    cand = mask
    size = 0
    for v in verts:
        if (cand >> v) & 1:
            size += 1
            cand &= cadj[v]
            if not cand:
                break
    if size > best:
        best = size

    def expand(rsize, cand):
        nonlocal best
        if rsize + cand.bit_count() <= best:
            return
        # Greedy clique cover: each color class is a clique in the
        # original graph, so its members share one color in the
        # complement coloring bound.  Order entries pack (color, vertex).
        order = []
        uncolored = cand
        color = 0
        while uncolored:
            color += 1
            avail = uncolored
            cbase = color << 6
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                order.append(cbase | v)
                uncolored ^= lsb
                avail &= adj[v]
        if color == len(order):
            # Every class is a singleton: cand is a complement clique.
            if rsize + color > best:
                best = rsize + color
            return
        for code in reversed(order):
            if rsize + (code >> 6) <= best:
                return
            v = code & 63
            new_cand = cand & cadj[v]
            if new_cand:
                expand(rsize + 1, new_cand)
            elif rsize + 1 > best:
                best = rsize + 1
            cand ^= bit[v]

    if mask:
        expand(0, mask)
    return best


def solve_one(n, adj):
    """Exact minimum vertex cover size; adj is a list of neighbor bitmasks."""
    if n == 0:
        return 0
    degs = [a.bit_count() for a in adj]
    if max(degs) == 0:
        return 0
    if min(degs) == n - 1:
        return n - 1
    full = (1 << n) - 1
    mask = full
    offset = 0  # vertices forced into a maximum independent set
    if min(degs) <= 1:
        # Repeatedly take isolated vertices and leaves into the
        # independent set (a leaf's neighbor is then excluded).
        deg = degs[:]
        queue = [v for v in range(n) if deg[v] <= 1]
        while queue:
            v = queue.pop()
            if not (mask >> v) & 1:
                continue
            if deg[v] == 0:
                offset += 1
                mask &= ~BIT[v]
            elif deg[v] == 1:
                u = (adj[v] & mask).bit_length() - 1
                offset += 1
                mask &= ~BIT[v]
                mask &= ~BIT[u]
                nbrs = adj[u] & mask
                while nbrs:
                    lsb = nbrs & -nbrs
                    w = lsb.bit_length() - 1
                    nbrs ^= lsb
                    deg[w] -= 1
                    if deg[w] <= 1:
                        queue.append(w)
        if not mask:
            return n - offset
        verts = []
        m = mask
        while m:
            lsb = m & -m
            verts.append(lsb.bit_length() - 1)
            m ^= lsb
        cdegs = [(adj[v] & mask).bit_count() for v in verts]
    else:
        verts = list(range(n))
        cdegs = degs
    k = len(verts)
    # For a sparse, degree-irregular core, relabeling vertices by
    # ascending degree makes the bit-order branching far more effective
    # (and immune to adversarial input ordering).  Regular or dense
    # cores keep the input order and skip the relabeling cost.
    if k >= 24 and max(cdegs) - min(cdegs) >= 3 and sum(cdegs) <= 12 * k:
        order = sorted(range(k), key=cdegs.__getitem__)
        sorted_verts = [verts[i] for i in order]
        pos = [0] * n
        for i, v in enumerate(sorted_verts):
            pos[v] = i
        sub = [0] * k
        for i, v in enumerate(sorted_verts):
            nbrs = adj[v] & mask
            s = 0
            while nbrs:
                lsb = nbrs & -nbrs
                s |= BIT[pos[lsb.bit_length() - 1]]
                nbrs ^= lsb
            sub[i] = s
        full_k = (1 << k) - 1
        cadj = [full_k ^ sub[i] ^ BIT[i] for i in range(k)]
        alpha = offset + bbmc(sub, cadj, full_k, sorted(cdegs))
        return n - alpha
    cadj = [full ^ adj[i] ^ BIT[i] for i in range(n)]
    return n - offset - bbmc(adj, cadj, mask, degs)


def main():
    argv = sys.argv
    in_dir = argv[1] if len(argv) > 2 else "/input"
    out_dir = argv[2] if len(argv) > 2 else "/output"
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(in_dir, name), "rb") as f:
            nums = list(map(int, f.read().split()))
        out = []
        if nums:
            idx = 1
            bit = BIT
            for _ in range(nums[0]):
                n = nums[idx]
                m = nums[idx + 1]
                idx += 2
                adj = [0] * n
                seg = nums[idx:idx + 2 * m]
                idx += 2 * m
                for u, v in zip(seg[0::2], seg[1::2]):
                    adj[u] |= bit[v]
                    adj[v] |= bit[u]
                out.append(str(solve_one(n, adj)))
        with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as f:
            if out:
                f.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
