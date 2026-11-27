"""Phylogenetic trees: Newick/Nexus parsing, rerooting, pruning and layouts.

Trees are stored array-style (one entry per node, parents before children) so they scale
to ~10⁵ tips and serialise cheaply into figure payloads. VIROMOSAIC visualises precomputed
trees; it does not infer them.
"""
from __future__ import annotations

import math
import os
import re
from dataclasses import dataclass, field

import numpy as np

__all__ = ["Tree", "parse_newick", "parse_nexus", "read_tree"]


@dataclass
class Tree:
    parent: np.ndarray                 #: int, -1 for the root
    length: np.ndarray                 #: branch length to parent (NaN if absent)
    name: list                         #: node labels (tips: taxon names; internal: label or None)
    support: np.ndarray                #: numeric internal labels interpreted as support (NaN if absent)
    comment: list = field(default_factory=list)  #: [&...] annotations (e.g. BEAST, HyPhy) per node, raw strings

    # --------------------------------------------------------------- structure
    @property
    def n_nodes(self) -> int:
        return len(self.parent)

    @property
    def root(self) -> int:
        return int(np.flatnonzero(self.parent < 0)[0])

    def children(self) -> list[list[int]]:
        ch: list[list[int]] = [[] for _ in range(self.n_nodes)]
        for i, p in enumerate(self.parent):
            if p >= 0:
                ch[p].append(i)
        return ch

    def is_tip(self) -> np.ndarray:
        has_child = np.zeros(self.n_nodes, bool)
        has_child[self.parent[self.parent >= 0]] = True
        return ~has_child

    def preorder(self) -> list[int]:
        ch = self.children()
        out, stack = [], [self.root]
        while stack:
            v = stack.pop()
            out.append(v)
            stack.extend(reversed(ch[v]))
        return out

    def postorder(self) -> list[int]:
        return self.preorder()[::-1]

    @property
    def tips(self) -> list[str]:
        t = self.is_tip()
        return [self.name[i] for i in self.preorder() if t[i]]

    def descendant_tips(self, node: int) -> list[str]:
        ch, t = self.children(), self.is_tip()
        out, stack = [], [node]
        while stack:
            v = stack.pop()
            if t[v]:
                out.append(self.name[v])
            stack.extend(ch[v])
        return out

    def find(self, name: str) -> int:
        for i, n in enumerate(self.name):
            if n == name:
                return i
        raise KeyError(name)

    def mrca(self, names) -> int:
        """Most recent common ancestor of the given tip names."""
        paths = []
        for n in names:
            v, path = self.find(n), []
            while v >= 0:
                path.append(v)
                v = int(self.parent[v])
            paths.append(path[::-1])
        common = None
        for level in zip(*paths):
            if all(x == level[0] for x in level):
                common = level[0]
            else:
                break
        return int(common)

    def depths(self) -> np.ndarray:
        """Root-to-node distance (branch lengths; 1 per edge where lengths are missing)."""
        L = np.where(np.isfinite(self.length), self.length, np.nan)
        if np.isnan(L[self.parent >= 0]).all():
            L = np.ones(self.n_nodes)
        L = np.nan_to_num(L, nan=0.0)
        d = np.zeros(self.n_nodes)
        for v in self.preorder():
            p = self.parent[v]
            if p >= 0:
                d[v] = d[p] + max(L[v], 0.0)
        return d

    # ----------------------------------------------------------- transforms
    def _rebuild(self, keep_order: list[int], parent_map: dict[int, int], length, name, support, comment) -> "Tree":
        idx = {old: new for new, old in enumerate(keep_order)}
        parent = np.array([idx[parent_map[o]] if parent_map[o] >= 0 else -1 for o in keep_order], dtype=np.int64)
        return Tree(parent, np.asarray([length[o] for o in keep_order], float), [name[o] for o in keep_order],
                    np.asarray([support[o] for o in keep_order], float), [comment[o] for o in keep_order])

    def _comments(self):
        return self.comment if len(self.comment) == self.n_nodes else [None] * self.n_nodes

    def ladderize(self, ascending: bool = True) -> "Tree":
        """Order children by clade size (small clades first if ascending)."""
        ch = self.children()
        size = np.ones(self.n_nodes, int)
        for v in self.postorder():
            if ch[v]:
                size[v] = sum(size[c] for c in ch[v])
        order, stack = [], [self.root]
        while stack:
            v = stack.pop()
            order.append(v)
            kids = sorted(ch[v], key=lambda c: size[c], reverse=not ascending)
            stack.extend(reversed(kids))
        pm = {int(v): int(self.parent[v]) for v in range(self.n_nodes)}
        return self._rebuild(order, pm, self.length, self.name, self.support, self._comments())

    def prune(self, keep) -> "Tree":
        """Keep only the named tips (and the nodes connecting them); unary nodes are merged."""
        keep = set(map(str, keep))
        t = self.is_tip()
        ch = self.children()
        alive = np.zeros(self.n_nodes, bool)
        for v in self.postorder():
            alive[v] = (t[v] and self.name[v] in keep) or any(alive[c] for c in ch[v])
        if not alive.any():
            raise ValueError("no tips to keep")
        length = np.nan_to_num(self.length, nan=0.0).copy()
        has_len = np.isfinite(self.length)
        pm: dict[int, int] = {}
        order: list[int] = []

        def visit(v, attach):
            kids = [c for c in ch[v] if alive[c]]
            if len(kids) == 1 and not t[v]:          # merge unary node into its child
                c = kids[0]
                length[c] += length[v] if attach >= 0 else 0.0
                visit(c, attach)
                return
            pm[v] = attach
            order.append(v)
            for c in kids:
                visit(c, v)

        import sys

        sys.setrecursionlimit(max(10000, self.n_nodes * 2 + 100))
        visit(self.root, -1)
        L = np.where(has_len | (length != 0), length, np.nan)
        return self._rebuild(order, pm, L, self.name, self.support, self._comments())

    def reroot(self, node: int | None = None, outgroup=None, midpoint: bool = False) -> "Tree":
        """Reroot on the branch above ``node`` (split at its midpoint), on the MRCA of an
        ``outgroup`` list of tip names, or at the midpoint of the longest tip-to-tip path."""
        if midpoint:
            node, frac = self._midpoint()
        else:
            if outgroup is not None:
                node = self.mrca(list(outgroup)) if len(list(outgroup)) > 1 else self.find(list(outgroup)[0])
            if node is None:
                raise ValueError("give node, outgroup or midpoint=True")
            frac = 0.5
        if node == self.root:
            return self
        n = self.n_nodes
        nbrs: list[list[tuple[int, float]]] = [[] for _ in range(n)]
        L = np.nan_to_num(self.length, nan=0.0)
        for v in range(n):
            p = self.parent[v]
            if p >= 0:
                nbrs[v].append((int(p), L[v]))
                nbrs[p].append((v, L[v]))
        p0, l0 = int(self.parent[node]), L[node]
        # new root sits on edge (p0, node)
        name = list(self.name) + [None]
        support = np.append(self.support, np.nan)
        comment = list(self._comments()) + [None]
        new_root = n
        parent = {new_root: -1}
        length = {new_root: np.nan}
        order = [new_root]
        stack = [(node, new_root, l0 * frac), (p0, new_root, l0 * (1 - frac))]
        seen = {node, p0}
        while stack:
            v, par, ln = stack.pop()
            parent[v] = par
            length[v] = ln
            order.append(v)
            for w, lw in nbrs[v]:
                if w in seen or (v in (node, p0) and w in (node, p0)):
                    continue
                seen.add(w)
                stack.append((w, v, lw))
        # support values belong to edges: move them with the edge orientation
        sup = {v: support[v] for v in order}
        for v in order:
            if v != new_root and self.parent[v] != parent[v] and parent[v] >= 0 and parent[v] < n and self.parent[parent[v]] == v:
                sup[v] = support[parent[v]]
        if p0 in sup:  # the split edge keeps the support it had above `node`
            sup[p0] = support[node]
        tr = Tree(np.zeros(0, int), np.zeros(0), [], np.zeros(0))
        idx = {o: k for k, o in enumerate(order)}
        tr.parent = np.array([idx[parent[o]] if parent[o] >= 0 else -1 for o in order], dtype=np.int64)
        tr.length = np.array([length[o] for o in order], float)
        tr.name = [name[o] for o in order]
        tr.support = np.array([sup[o] for o in order], float)
        tr.comment = [comment[o] for o in order]
        # drop the old root if it became unary
        return tr.prune(tr.tips)

    def _midpoint(self) -> tuple[int, float]:
        t = self.is_tip()
        tip_ids = np.flatnonzero(t)

        def farthest(src):
            L = np.nan_to_num(self.length, nan=1.0)
            nbrs: list[list[tuple[int, float]]] = [[] for _ in range(self.n_nodes)]
            for v in range(self.n_nodes):
                p = self.parent[v]
                if p >= 0:
                    nbrs[v].append((int(p), L[v]))
                    nbrs[p].append((v, L[v]))
            dist = {src: 0.0}
            prev = {src: -1}
            stack = [src]
            while stack:
                v = stack.pop()
                for w, lw in nbrs[v]:
                    if w not in dist:
                        dist[w] = dist[v] + lw
                        prev[w] = v
                        stack.append(w)
            far = max((v for v in tip_ids), key=lambda v: dist[v])
            return far, dist, prev

        a, _, _ = farthest(int(tip_ids[0]))
        b, dist, prev = farthest(a)
        half = dist[b] / 2
        v = b
        while prev[v] >= 0 and dist[prev[v]] >= half:
            v = prev[v]
        # midpoint lies on edge (v, prev[v]); express as fraction along v's parent edge
        u = prev[v]
        if self.parent[v] == u:
            node, edge = v, dist[v] - dist[u]
            frac = (dist[v] - half) / edge if edge > 0 else 0.5
        else:
            node, edge = u, dist[v] - dist[u]
            frac = (half - dist[u]) / edge if edge > 0 else 0.5
        return int(node), float(min(max(frac, 0.0), 1.0))

    def collapse(self, min_support: float) -> "Tree":
        """Collapse internal branches with support below ``min_support`` into polytomies."""
        t = self.is_tip()
        weak = (~t) & np.isfinite(self.support) & (self.support < min_support) & (self.parent >= 0)
        parent = self.parent.copy()
        length = self.length.copy()
        for v in self.preorder():
            p = parent[v]
            while p >= 0 and weak[p]:
                length[v] = np.nan_to_num(length[v]) + np.nan_to_num(length[p])
                p = parent[p]
            parent[v] = p
        keep = [v for v in self.preorder() if not weak[v]]
        pm = {v: int(parent[v]) for v in keep}
        return self._rebuild(keep, pm, length, self.name, self.support, self._comments())

    # --------------------------------------------------------------- export
    def to_newick(self) -> str:
        ch = self.children()

        def q(s):
            return s if re.fullmatch(r"[A-Za-z0-9_.|\-/]+", s) else "'" + s.replace("'", "''") + "'"

        def lab(v):
            s = ""
            if self.name[v]:
                s += q(str(self.name[v]))
            elif np.isfinite(self.support[v]):
                s += f"{self.support[v]:g}"
            if np.isfinite(self.length[v]):
                s += f":{self.length[v]:.10g}"
            return s

        out = {}
        for v in self.postorder():
            out[v] = ("(" + ",".join(out[c] for c in ch[v]) + ")" if ch[v] else "") + lab(v)
        return out[self.root] + ";"

    # --------------------------------------------------------------- layouts
    def layout(self, kind: str = "rectangular") -> dict:
        """Node coordinates. rectangular: x = depth, y = tip rank; circular: polar from the
        rectangular layout; unrooted: equal-angle algorithm."""
        ch = self.children()
        depth = self.depths()
        t = self.is_tip()
        y = np.zeros(self.n_nodes)
        k = 0
        for v in self.preorder():
            if t[v]:
                y[v] = k
                k += 1
        for v in self.postorder():
            if ch[v]:
                y[v] = (y[ch[v][0]] + y[ch[v][-1]]) / 2
        n_tips = max(k, 1)
        if kind == "rectangular":
            return {"x": depth, "y": y, "n_tips": n_tips}
        if kind == "circular":
            span = 2 * math.pi * (1 - 1 / max(n_tips, 8))
            theta = y / max(n_tips - 1, 1) * span
            return {"x": depth * np.cos(theta), "y": depth * np.sin(theta), "theta": theta, "r": depth,
                    "n_tips": n_tips}
        if kind == "unrooted":
            ntip = np.zeros(self.n_nodes)
            for v in self.postorder():
                ntip[v] = 1 if t[v] else sum(ntip[c] for c in ch[v])
            L = np.nan_to_num(self.length, nan=np.nan)
            if np.isnan(L[self.parent >= 0]).all():
                L = np.ones(self.n_nodes)
            L = np.nan_to_num(L, nan=0.0)
            x, yy = np.zeros(self.n_nodes), np.zeros(self.n_nodes)
            w0 = np.zeros(self.n_nodes)
            w = np.zeros(self.n_nodes)
            w[self.root] = 2 * math.pi
            for v in self.preorder():
                a = w0[v]
                for c in ch[v]:
                    w[c] = 2 * math.pi * ntip[c] / ntip[self.root]
                    w0[c] = a
                    mid = a + w[c] / 2
                    x[c] = x[v] + L[c] * math.cos(mid)
                    yy[c] = yy[v] + L[c] * math.sin(mid)
                    a += w[c]
            return {"x": x, "y": yy, "n_tips": n_tips}
        raise ValueError("layout must be 'rectangular', 'circular' or 'unrooted'")


# ------------------------------------------------------------------ parsing
_TOKEN = re.compile(r"\s*('(?:[^']|'')*'|\[[^\]]*\]|[(),:;]|[^(),:;\[\]'\s]+)")


def parse_newick(text: str) -> Tree:
    """Parse a Newick string: quoted labels, [&comments], branch lengths, and numeric
    internal labels (read as support values)."""
    text = text.strip()
    if not text.endswith(";"):
        text += ";"
    parent: list[int] = []
    length: list[float] = []
    name: list = []
    support: list[float] = []
    comment: list = []

    def new(p):
        parent.append(p)
        length.append(np.nan)
        name.append(None)
        support.append(np.nan)
        comment.append(None)
        return len(parent) - 1

    cur = new(-1)
    pos = 0
    expect_len = False
    stack = []
    labelled = set()
    for m in _TOKEN.finditer(text):
        tok = m.group(1)
        pos = m.end()
        if tok == "(":
            stack.append(cur)
            cur = new(cur)
        elif tok == ",":
            if not stack:
                raise ValueError(f"unbalanced ',' near position {pos}")
            cur = new(stack[-1])
            expect_len = False
        elif tok == ")":
            if not stack:
                raise ValueError(f"unbalanced ')' near position {pos}")
            cur = stack.pop()
            expect_len = False
        elif tok == ":":
            expect_len = True
        elif tok == ";":
            break
        elif tok.startswith("["):
            comment[cur] = (comment[cur] or "") + tok
        else:
            if expect_len:
                length[cur] = float(tok)
                expect_len = False
            else:
                lab = tok[1:-1].replace("''", "'") if tok.startswith("'") else tok
                if cur in labelled:
                    raise ValueError(f"unexpected token {tok!r} near position {pos}")
                labelled.add(cur)
                name[cur] = lab
    if stack:
        raise ValueError("unbalanced parentheses in Newick string")
    tr = Tree(np.array(parent, dtype=np.int64), np.array(length, float), name, np.array(support, float), comment)
    t = tr.is_tip()
    for i in range(tr.n_nodes):  # numeric internal labels → support
        if not t[i] and tr.name[i] is not None:
            try:
                tr.support[i] = float(tr.name[i].split("/")[0])
                tr.name[i] = None
            except ValueError:
                pass
    return tr


def parse_nexus(text: str) -> dict[str, Tree]:
    """Trees from a NEXUS TREES block (TRANSLATE tables applied)."""
    m = re.search(r"begin\s+trees\s*;(.*?)end\s*;", text, re.I | re.S)
    if not m:
        raise ValueError("no TREES block in NEXUS file")
    block = m.group(1)
    trans = {}
    tm = re.search(r"translate\s+(.*?);", block, re.I | re.S)
    if tm:
        for part in tm.group(1).split(","):
            bits = part.strip().split(None, 1)
            if len(bits) == 2:
                trans[bits[0]] = bits[1].strip().strip("'\"")
    trees = {}
    for k, tmatch in enumerate(re.finditer(r"tree\s+([^=\s]+)\s*=\s*(?:\[&[UR]\]\s*)?(.*?;)", block, re.I | re.S)):
        tr = parse_newick(tmatch.group(2))
        tr.name = [trans.get(n, n) if n is not None else None for n in tr.name]
        trees[tmatch.group(1).strip("'\"") or f"tree{k}"] = tr
    return trees


def read_tree(src) -> Tree:
    """A tree from a Newick/Nexus file path or string (first tree of a Nexus file)."""
    text = open(src).read() if (isinstance(src, (str, os.PathLike)) and os.path.exists(src)) else str(src)
    if text.lstrip().upper().startswith("#NEXUS"):
        return next(iter(parse_nexus(text).values()))
    return parse_newick(text)
