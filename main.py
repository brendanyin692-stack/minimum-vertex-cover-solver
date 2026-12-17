import os


def _solve_component_max_clique(comp_adj: list[int], k: int) -> int:
    """Return the maximum clique size of a k-vertex graph given by adjacency bitmasks."""
    if k <= 1:
        return k

    # Smallest-last degeneracy ordering: peel minimum-degree vertices first,
    # placing the dense core at low indices so it anchors tight color classes.
    rem = (1 << k) - 1
    deg = [comp_adj[i].bit_count() for i in range(k)]
    rev_order: list[int] = []
    for _ in range(k):
        best_v = -1
        best_d = k + 1
        m = rem
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            d = (comp_adj[v] & rem).bit_count()
            if d < best_d or (d == best_d and deg[v] > deg[best_v]):
                best_d = d
                best_v = v
            m ^= lsb
        rev_order.append(best_v)
        rem ^= 1 << best_v

    order = rev_order[::-1]
    pos = [0] * k
    for idx, v in enumerate(order):
        pos[v] = idx

    adj = [0] * k
    non_adj = [0] * k
    all_mask = (1 << k) - 1
    for i, u in enumerate(order):
        m = comp_adj[u]
        new_m = 0
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            new_m |= 1 << pos[v]
            m ^= lsb
        adj[i] = new_m
        non_adj[i] = all_mask ^ new_m ^ (1 << i)

    # Seed a strong initial lower bound using greedy clique expansion from top core vertices.
    best = 1
    seeds = min(k, 8)
    for start in range(seeds):
        cand = adj[start]
        sz = 1
        while cand:
            if sz + cand.bit_count() <= best:
                break
            best_u = -1
            best_common = -1
            m = cand
            while m:
                lsb = m & -m
                u = lsb.bit_length() - 1
                common = (adj[u] & cand).bit_count()
                if common > best_common:
                    best_common = common
                    best_u = u
                m ^= lsb
            sz += 1
            cand &= adj[best_u]
        if sz > best:
            best = sz

    def expand(cand: int, depth: int) -> None:
        nonlocal best
        if not cand:
            if depth > best:
                best = depth
            return

        if depth + cand.bit_count() <= best:
            return

        threshold = best - depth + 1
        verts: list[int] = []
        colors: list[int] = []
        uncolored = cand
        color = 0
        while uncolored:
            color += 1
            q = uncolored
            if color >= threshold:
                while q:
                    lsb = q & -q
                    v = lsb.bit_length() - 1
                    verts.append(v)
                    colors.append(color)
                    uncolored ^= lsb
                    q &= non_adj[v]
            else:
                while q:
                    lsb = q & -q
                    v = lsb.bit_length() - 1
                    uncolored ^= lsb
                    q &= non_adj[v]

        # When greedy coloring uses at most 2 colors, a clique of size `color`
        # is guaranteed (every color-2 vertex has a neighbor in color-1), and no
        # larger clique can exist inside `cand`.
        if color <= 2:
            if depth + color > best:
                best = depth + color
            return

        if depth + color <= best:
            return

        for idx in range(len(verts) - 1, -1, -1):
            c = colors[idx]
            if depth + c <= best:
                return
            v = verts[idx]
            cand ^= 1 << v
            nxt = cand & adj[v]
            if nxt:
                expand(nxt, depth + 1)
            elif depth + 1 > best:
                best = depth + 1

    expand(all_mask, 0)
    return best


def solve_graph(n: int, edges: list[tuple[int, int]]) -> int:
    """Return the exact minimum vertex cover size for an n-vertex graph."""
    if n == 0:
        return 0

    g_adj = [0] * n
    forced_vc = 0
    forced_mask = 0

    for u, v in edges:
        if u == v:
            if not ((forced_mask >> u) & 1):
                forced_mask |= 1 << u
                forced_vc += 1
        else:
            g_adj[u] |= 1 << v
            g_adj[v] |= 1 << u

    active = ((1 << n) - 1) ^ forced_mask
    if forced_mask:
        for u in range(n):
            g_adj[u] &= active

    # Iterative exact degree-0, degree-1, and degree-2 reductions on G.
    vc = forced_vc
    changed = True
    while changed and active:
        changed = False
        scan = active
        while scan:
            lsb = scan & -scan
            u = lsb.bit_length() - 1
            scan ^= lsb
            if not ((active >> u) & 1):
                continue
            nbrs = g_adj[u] & active
            deg = nbrs.bit_count()
            if deg == 0:
                active ^= lsb
                changed = True
            elif deg == 1:
                v_lsb = nbrs & -nbrs
                v = v_lsb.bit_length() - 1
                vc += 1
                active ^= lsb | v_lsb
                scan &= active
                vn = g_adj[v] & active
                while vn:
                    w_lsb = vn & -vn
                    w = w_lsb.bit_length() - 1
                    g_adj[w] &= ~(lsb | v_lsb)
                    vn ^= w_lsb
                changed = True
            elif deg == 2:
                x_lsb = nbrs & -nbrs
                y_lsb = nbrs ^ x_lsb
                x = x_lsb.bit_length() - 1
                y = y_lsb.bit_length() - 1
                if (g_adj[x] >> y) & 1:
                    # Triangle u-x-y: optimal cover can always take {x, y}.
                    vc += 2
                    rem_pair = lsb | x_lsb | y_lsb
                    active ^= rem_pair
                    scan &= active
                    m = (g_adj[x] | g_adj[y]) & active
                    while m:
                        w_lsb = m & -m
                        w = w_lsb.bit_length() - 1
                        g_adj[w] &= ~rem_pair
                        m ^= w_lsb
                else:
                    # Non-adjacent neighbors x, y: fold {u, x, y} into x with vc += 1.
                    vc += 1
                    active ^= lsb | y_lsb
                    scan &= active
                    yn = g_adj[y] & active
                    while yn:
                        w_lsb = yn & -yn
                        w = w_lsb.bit_length() - 1
                        g_adj[w] = (g_adj[w] & ~y_lsb) | x_lsb
                        yn ^= w_lsb
                    g_adj[x] = ((g_adj[x] | g_adj[y]) & active) & ~x_lsb
                changed = True

    # Solve each remaining connected component via complement max-clique.
    unvisited = active
    local_idx = [-1] * n
    while unvisited:
        seed = unvisited & -unvisited
        comp_mask = seed
        frontier = seed
        unvisited ^= seed
        while frontier:
            lsb = frontier & -frontier
            u = lsb.bit_length() - 1
            frontier ^= lsb
            nxt = g_adj[u] & unvisited
            if nxt:
                comp_mask |= nxt
                frontier |= nxt
                unvisited ^= nxt

        nodes: list[int] = []
        m = comp_mask
        while m:
            lsb = m & -m
            u = lsb.bit_length() - 1
            local_idx[u] = len(nodes)
            nodes.append(u)
            m ^= lsb

        k = len(nodes)
        if k <= 1:
            continue

        full_comp = (1 << k) - 1
        comp_adj = [0] * k
        for i, u in enumerate(nodes):
            nbr_mask = g_adj[u] & comp_mask
            mapped = 0
            while nbr_mask:
                lsb = nbr_mask & -nbr_mask
                v = lsb.bit_length() - 1
                mapped |= 1 << local_idx[v]
                nbr_mask ^= lsb
            comp_adj[i] = full_comp ^ mapped ^ (1 << i)

        max_indep = _solve_component_max_clique(comp_adj, k)
        vc += k - max_indep

    return vc


def main() -> None:
    input_dir = os.environ.get("INPUT_DIR", "/input")
    output_dir = os.environ.get("OUTPUT_DIR", "/output")

    entries = sorted(os.listdir(input_dir))
    in_files = [name for name in entries if name.endswith(".in")]
    input_name = in_files[0] if in_files else entries[0]
    stem = os.path.splitext(input_name)[0]

    input_path = os.path.join(input_dir, input_name)
    output_path = os.path.join(output_dir, f"{stem}.out")

    with open(input_path, "r", encoding="utf-8") as f:
        tokens = list(map(int, f.read().split()))

    t = tokens[0]
    pos = 1
    results: list[str] = []
    for _ in range(t):
        n = tokens[pos]
        m = tokens[pos + 1]
        pos += 2
        edges = [(tokens[pos + 2 * i], tokens[pos + 2 * i + 1]) for i in range(m)]
        pos += 2 * m
        results.append(str(solve_graph(n, edges)))

    os.makedirs(output_dir, exist_ok=True)
    with open(output_path, "w", encoding="utf-8") as f:
        f.write("\n".join(results) + "\n")


if __name__ == "__main__":
    main()
