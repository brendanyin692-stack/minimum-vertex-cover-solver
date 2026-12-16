import os, sys
sys.setrecursionlimit(10000)

def max_clique(n, adj):
    # adj: complement-graph adjacency bitmasks (no self loops)
    best = [0]

    def color_sort(P):
        # greedy coloring; returns (vertices, color bounds) in order
        verts = []
        bounds = []
        p = P
        color = 0
        while p:
            color += 1
            avail = p
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                verts.append(v)
                bounds.append(color)
                p ^= lsb
                avail &= ~lsb
                avail &= ~adj[v]
        return verts, bounds

    def expand(P, depth):
        verts, bounds = color_sort(P)
        for i in range(len(verts) - 1, -1, -1):
            if depth + bounds[i] <= best[0]:
                return
            v = verts[i]
            newP = P & adj[v]
            if newP:
                expand(newP, depth + 1)
            elif depth + 1 > best[0]:
                best[0] = depth + 1
            P &= ~(1 << v)

    # initial greedy clique lower bound, max-degree order
    order = sorted(range(n), key=lambda v: -adj[v].bit_count())
    cand = (1 << n) - 1
    cnt = 0
    for v in order:
        if cand >> v & 1:
            cnt += 1
            cand &= adj[v]
    best[0] = cnt
    expand((1 << n) - 1, 0)
    return best[0]

def solve_graph(n, adj):
    if n == 0:
        return 0
    full = (1 << n) - 1
    comp = [full & ~adj[v] & ~(1 << v) for v in range(n)]
    # vertices with no edges in original are in every MIS; they are universal in comp, fine as-is
    return n - max_clique(n, comp)

def main():
    name = os.listdir('/input')[0]
    with open('/input/' + name, 'rb') as fh:
        data = list(map(int, fh.read().split()))
    it = iter(data)
    t = next(it)
    out = []
    for _ in range(t):
        n = next(it); m = next(it)
        adj = [0] * n
        for _ in range(m):
            u = next(it); v = next(it)
            if u != v:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
        out.append(str(solve_graph(n, adj)))
    base = name[:-3] if name.endswith('.in') else name
    with open('/output/' + base + '.out', 'w') as fh:
        fh.write('\n'.join(out) + '\n')

if __name__ == '__main__':
    main()
