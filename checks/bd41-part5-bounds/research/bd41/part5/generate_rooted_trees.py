#!/usr/bin/env python3
"""Generate every unlabelled rooted tree on eight vertices, exactly.

Pruefer sequences enumerate all labeled trees.  Rooting each labeled tree at
each vertex and deduplicating by the canonical AHU rooted-tree encoding then
enumerates all unlabelled rooted trees.  Edges are oriented away from the root;
the strict poset relation is the ancestor relation.  No random choices are used.
"""
import argparse
import heapq
import itertools
import json
from pathlib import Path


def tree_from_prufer(sequence, n):
    degree = [1] * n
    for v in sequence:
        degree[v] += 1
    leaves = [v for v in range(n) if degree[v] == 1]
    heapq.heapify(leaves)
    adj = [[] for _ in range(n)]
    for v in sequence:
        leaf = heapq.heappop(leaves)
        adj[leaf].append(v)
        adj[v].append(leaf)
        degree[leaf] -= 1
        degree[v] -= 1
        if degree[v] == 1:
            heapq.heappush(leaves, v)
    u = heapq.heappop(leaves)
    v = heapq.heappop(leaves)
    adj[u].append(v)
    adj[v].append(u)
    return adj


def rooted_encoding(adj, root):
    def visit(v, parent):
        children = [visit(w, v) for w in adj[v] if w != parent]
        return "(" + "".join(sorted(children)) + ")"
    return visit(root, -1)


def rooted_relation(adj, root):
    n = len(adj)
    order = [root]
    parent = [-1] * n
    parent[root] = root
    for v in order:
        for w in sorted(adj[v]):
            if w == parent[v]:
                continue
            parent[w] = v
            order.append(w)
    assert len(order) == n
    rel = []
    depth = [0] * n
    for v in order[1:]:
        depth[v] = depth[parent[v]] + 1
        u = parent[v]
        while True:
            rel.append((u, v))
            if u == root:
                break
            u = parent[u]
    rel.sort()
    return rel, max(depth) + 1, order, parent


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=8)
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--metadata", type=Path, required=True)
    ap.add_argument("--max-radical-dim", type=int, default=24)
    args = ap.parse_args()
    n = args.n
    representatives = {}
    labeled_count = 0
    for sequence in itertools.product(range(n), repeat=n - 2):
        adj = tree_from_prufer(sequence, n)
        labeled_count += 1
        for root in range(n):
            code = rooted_encoding(adj, root)
            if code not in representatives:
                representatives[code] = (adj, root)
    records = []
    for code, (adj, root) in sorted(representatives.items()):
        rel, height, order, parent = rooted_relation(adj, root)
        records.append({
            "ahu": code, "height": height, "radical_dim": len(rel),
            "rel": rel, "root_old_label": root,
            "bfs_order_old_labels": order, "parent_old_labels": parent,
        })
    selected = [r for r in records if r["height"] >= 5
                and r["radical_dim"] <= args.max_radical_dim]
    with args.output.open("w") as f:
        f.write(str(len(selected)) + "\n")
        for r in selected:
            f.write(str(len(r["rel"])) + "".join(f" {a} {b}" for a, b in r["rel"]) + "\n")
    metadata = {
        "n": n, "labeled_trees": labeled_count,
        "rooted_labeled_candidates": labeled_count * n,
        "unlabelled_rooted_trees": len(records),
        "max_radical_dim": args.max_radical_dim,
        "selected_height_at_least_5": len(selected),
        "height_distribution_all": {str(h): sum(r["height"] == h for r in records)
                                    for h in sorted({r["height"] for r in records})},
        "selected_radical_dim_distribution": {str(m): sum(r["radical_dim"] == m for r in selected)
                                               for m in sorted({r["radical_dim"] for r in selected})},
        "records": records,
    }
    args.metadata.write_text(json.dumps(metadata, indent=2) + "\n")
    print(json.dumps({k: v for k, v in metadata.items() if k != "records"}, indent=2))


if __name__ == "__main__":
    main()
