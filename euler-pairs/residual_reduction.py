"""Structural verification of the degree-three residual reduction.

This does not construct an Euler rectangle whose residual is the output triad.
"""
from collections import defaultdict


def replace_edges(edges):
    verts = sorted({u for e in edges for u in e})
    types = {u: 0 for u in verts}
    fresh = max(verts) + 1
    out = []
    edge_blocks = []
    for u, v in edges:
        aa = list(range(fresh, fresh + 3))
        bb = list(range(fresh + 3, fresh + 6))
        fresh += 6
        types.update({x: 1 for x in aa})
        types.update({x: 2 for x in bb})
        block = [(a, b) for i, a in enumerate(aa)
                 for j, b in enumerate(bb) if (i, j) != (0, 0)]
        block += [(u, aa[0]), (v, bb[0])]
        out.extend(block)
        edge_blocks.append((aa, bb, u, v))
    return out, types, edge_blocks


def build_hypergraph(edges, types):
    hyp = []
    for ei, (u, v) in enumerate(edges):
        missing = 3 - types[u] - types[v]
        for i in range(3):
            vertices = {types[u]: ('v', u, i), types[v]: ('v', v, i),
                        missing: ('e', ei)}
            hyp.append(tuple(vertices[t] for t in range(3)))
    return hyp


def verify(hyp):
    parts = [{t[i] for t in hyp} for i in range(3)]
    degs = [defaultdict(int) for _ in range(3)]
    pairs = [defaultdict(int) for _ in range(3)]
    for c, x, y in hyp:
        for i, v in enumerate((c, x, y)):
            degs[i][v] += 1
        for i, e in enumerate(((c, x), (c, y), (x, y))):
            pairs[i][e] += 1
    assert len({len(p) for p in parts}) == 1
    assert all(d == 3 for dd in degs for d in dd.values())
    assert all(m == 1 for pp in pairs for m in pp.values())
    cx = defaultdict(set)
    cy = defaultdict(set)
    for c, x in pairs[0]: cx[c].add(x)
    for c, y in pairs[1]: cy[c].add(y)
    triangles = {(c, x, y) for c in parts[0]
                 for x in cx[c] for y in cy[c] if (x, y) in pairs[2]}
    assert triangles == set(hyp)
    return dict(n=len(parts[0]), hyperedges=len(hyp),
                candidate_triangles=len(triangles),
                pair_edges=[len(p) for p in pairs])


def edge_coloring(edges):
    incident = defaultdict(list)
    for i, (u, v) in enumerate(edges):
        incident[u].append(i)
        incident[v].append(i)
    neigh = [{j for v in e for j in incident[v] if j != i}
             for i, e in enumerate(edges)]
    colors = [-1] * len(edges)
    def bt():
        if -1 not in colors: return colors.copy()
        todo = [(len({colors[j] for j in neigh[i] if colors[j] >= 0}), i)
                for i, c in enumerate(colors) if c < 0]
        _, i = max(todo)
        used = {colors[j] for j in neigh[i] if colors[j] >= 0}
        for c in range(3):
            if c not in used:
                colors[i] = c
                result = bt()
                if result is not None: return result
        colors[i] = -1
        return None
    return bt()


def extend_coloring(base_edges, phi, replacement, blocks, hyp):
    new_phi = {}
    for col, (aa, bb, u, v) in zip(phi, blocks):
        for i, a in enumerate(aa):
            for j, b in enumerate(bb):
                if (i, j) != (0, 0): new_phi[tuple(sorted((a, b)))] = (i+j+col) % 3
        new_phi[tuple(sorted((u, aa[0])))] = col
        new_phi[tuple(sorted((v, bb[0])))] = col
    colors = [(new_phi[tuple(sorted(e))] + i) % 3
              for e in replacement for i in range(3)]
    incidence = defaultdict(list)
    for h, col in zip(hyp, colors):
        for v in h: incidence[v].append(col)
    assert all(sorted(cc) == [0, 1, 2] for cc in incidence.values())


if __name__ == '__main__':
    cases = {
        'K4': [(i, j) for i in range(4) for j in range(i+1, 4)],
        'K33': [(i, j) for i in range(3) for j in range(3, 6)],
        'Petersen': [(i, (i+1)%5) for i in range(5)]
                    + [(i, i+5) for i in range(5)]
                    + [(5+i, 5+(i+2)%5) for i in range(5)]
    }
    for name, base in cases.items():
        replacement, types, blocks = replace_edges(base)
        hyp = build_hypergraph(replacement, types)
        phi = edge_coloring(base)
        if phi is not None:
            extend_coloring(base, phi, replacement, blocks, hyp)
        print(name, verify(hyp), 'base_3_colorable=', phi is not None)

