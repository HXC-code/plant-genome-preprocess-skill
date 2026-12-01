#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
tree_lib.py —— 零第三方依赖的轻量 Newick 工具库
被 step6_tree_compare.py / step6_duplication_events.py 共用。

支持：
  - 解析 Newick（单引号标签、内部支持值、枝长、[...]注释、[&R]/[&U]标记）
  - 输出 Newick
  - 剪枝（prune，自动压平单子节点）
  - 非平凡分裂集合 + Robinson-Foulds 距离（无根意义，与树如何定根无关）
  - 叶间拓扑距离（按边数，忽略枝长，避免不同树尺度不可比）
  - 姐妹群集合、三元组一致性
  - 按参考叶序旋转子树（画 tanglegram 用）
"""
from __future__ import annotations

from collections import deque
from itertools import combinations


class Node:
    __slots__ = ("name", "length", "children", "parent")

    def __init__(self, name: str = "", length=None, children=None, parent=None):
        self.name = name
        self.length = length
        self.children = list(children) if children else []
        self.parent = parent

    # ---------- 基本查询 ----------
    def is_leaf(self) -> bool:
        return not self.children

    def leaves(self) -> list:
        out, stack = [], [self]
        while stack:
            n = stack.pop()
            if n.is_leaf():
                out.append(n)
            else:
                stack.extend(reversed(n.children))
        return out

    def leaf_names(self) -> list:
        return [l.name for l in self.leaves()]

    def nodes(self) -> list:
        """前序遍历全部节点"""
        out, stack = [], [self]
        while stack:
            n = stack.pop()
            out.append(n)
            stack.extend(reversed(n.children))
        return out

    def leafset(self) -> frozenset:
        return frozenset(l.name for l in self.leaves())

    def copy(self) -> "Node":
        def rec(n, parent):
            m = Node(n.name, n.length, parent=parent)
            m.children = [rec(c, m) for c in n.children]
            return m
        return rec(self, None)


# ---------- 解析 ----------
def _strip_comments(s: str) -> str:
    # 去掉 [...] 注释（Newick 注释不允许嵌套），保留引号内内容由后续处理
    out, depth, in_q = [], 0, False
    for ch in s:
        if ch == "'":
            in_q = not in_q
            if depth == 0:
                out.append(ch)
            continue
        if not in_q:
            if ch == "[":
                depth += 1
                continue
            if ch == "]":
                depth = max(0, depth - 1)
                continue
        if depth == 0:
            out.append(ch)
    return "".join(out)


def parse_newick(text: str) -> Node:
    s = _strip_comments(text.strip())
    s = s.replace("\n", " ").replace("\r", " ")
    n = len(s)
    i = 0

    def skip_ws(pos):
        while pos < n and s[pos] in " \t":
            pos += 1
        return pos

    def read_label(pos):
        pos = skip_ws(pos)
        if pos < n and s[pos] == "'":
            pos += 1
            buf = []
            while pos < n:
                if s[pos] == "'":
                    if pos + 1 < n and s[pos + 1] == "'":
                        buf.append("'")
                        pos += 2
                        continue
                    pos += 1
                    break
                buf.append(s[pos])
                pos += 1
            return "".join(buf), pos
        buf = []
        while pos < n and s[pos] not in ",():;":
            buf.append(s[pos])
            pos += 1
        return "".join(buf).strip(), pos

    def read_number(pos):
        pos = skip_ws(pos)
        buf = []
        while pos < n and s[pos] not in ",();":
            buf.append(s[pos])
            pos += 1
        return "".join(buf).strip(), pos

    def parse_subtree(pos, parent):
        pos = skip_ws(pos)
        node = Node(parent=parent)
        if pos < n and s[pos] == "(":
            pos += 1
            while True:
                child, pos = parse_subtree(pos, node)
                node.children.append(child)
                pos = skip_ws(pos)
                if pos < n and s[pos] == ",":
                    pos += 1
                    continue
                if pos < n and s[pos] == ")":
                    pos += 1
                    break
                raise ValueError(f"Newick 括号不匹配，位置 {pos}: {s[max(0,pos-20):pos+20]!r}")
        label, pos = read_label(pos)
        if label:
            node.name = label
        pos = skip_ws(pos)
        if pos < n and s[pos] == ":":
            pos += 1
            num, pos = read_number(pos)
            try:
                node.length = float(num) if num not in ("", "NaN", "nan", "NA") else None
            except ValueError:
                node.length = None
        return node, pos

    root, pos = parse_subtree(0, None)
    # 严格性检查：根节点之后只允许空白和分号，否则多半是括号写错（例如根节点后又冒出 ",叶子"）
    p = skip_ws(pos)
    if p < n and s[p] == ";":
        p += 1
        p = skip_ws(p)
    if p < n:
        raise ValueError(
            "Newick 解析在根节点结束后仍有内容："
            f"{s[p:p+40]!r} …（常见原因：最外层少了括号，或把叶子写在了根节点之外）"
        )
    return root


def to_newick(node: Node, with_lengths: bool = True, internal_labels: bool = True) -> str:
    def fmt(name):
        if name == "":
            return ""
        if any(c in name for c in " ,:();'\"[]\t"):
            return "'" + name.replace("'", "''") + "'"
        return name

    def rec(n):
        if n.children:
            body = "(" + ",".join(rec(c) for c in n.children) + ")"
            if internal_labels and n.name:
                body += fmt(n.name)
        else:
            body = fmt(n.name)
        if with_lengths and n.length is not None:
            body += ":" + f"{n.length:.8g}"
        return body

    return rec(node) + ";"


# ---------- 剪枝/改名 ----------
def rename_map(root: Node, mapping: dict) -> None:
    for l in root.leaves():
        if l.name in mapping:
            l.name = mapping[l.name]


def prune(root: Node, keep) -> Node:
    keep = set(keep)

    def rec(n, is_root=False):
        if n.is_leaf():
            return n if n.name in keep else None
        kids = [rec(c) for c in n.children]
        kids = [k for k in kids if k is not None]
        if not kids:
            return None
        if len(kids) == 1 and not is_root:
            k = kids[0]
            k.length = (n.length or 0.0) + (k.length or 0.0)
            k.parent = n.parent
            return k
        m = Node(n.name, n.length, children=kids)
        for c in kids:
            c.parent = m
        return m

    r = rec(root, is_root=True)
    if r is None:
        raise ValueError("prune 后无任何叶节点，检查 keep 集合与树标签是否一致")
    r.parent = None
    if len(r.children) == 1:
        c = r.children[0]
        c.length = (r.length or 0.0) + (c.length or 0.0)
        c.parent = None
        r = c
    return r


# ---------- RF 距离 ----------
def nontrivial_splits(root: Node):
    """返回该树全部非平凡分裂(frozenset 的规范形式)。两侧都>=2叶才计入，
    因此同一无根拓扑无论怎么定根，结果一致。"""
    taxa = root.leafset()
    out = set()
    for nd in root.nodes():
        if nd.parent is None:
            continue
        a = nd.leafset()
        b = taxa - a
        if len(a) < 2 or len(b) < 2:
            continue
        ka, kb = tuple(sorted(a)), tuple(sorted(b))
        key = ka if (len(ka), ka) <= (len(kb), kb) else kb
        out.add(key)
    return out


def rf_distance(t1: Node, t2: Node) -> dict:
    s1, s2 = nontrivial_splits(t1), nontrivial_splits(t2)
    shared = len(s1 & s2)
    rf = len(s1 ^ s2)
    n = len(t1.leafset())
    max_rf = max(1, 2 * n - 6)
    union = len(s1 | s2)
    return {
        "n_taxa": n,
        "splits_1": len(s1),
        "splits_2": len(s2),
        "shared": shared,
        "rf": rf,
        "nrf": rf / max_rf,
        "shared_over_union": shared / union if union else 1.0,
    }


# ---------- 拓扑距离 ----------
def leaf_distance_matrix(root: Node):
    nodes = root.nodes()
    idx = {id(x): i for i, x in enumerate(nodes)}
    adj = {i: [] for i in range(len(nodes))}
    for x in nodes:
        if x.parent is not None:
            u, v = idx[id(x)], idx[id(x.parent)]
            adj[u].append(v)
            adj[v].append(u)
    leaves = root.leaves()
    names = [l.name for l in leaves]
    lidx = [idx[id(l)] for l in leaves]
    D = [[0] * len(names) for _ in names]
    for a in range(len(names)):
        dist = {lidx[a]: 0}
        dq = deque([lidx[a]])
        while dq:
            u = dq.popleft()
            for v in adj[u]:
                if v not in dist:
                    dist[v] = dist[u] + 1
                    dq.append(v)
        for b in range(len(names)):
            D[a][b] = dist.get(lidx[b], 10 ** 6)
    return names, D


def triplet_agreement(names, D1, D2) -> dict:
    total = agree = amb = 0
    for i, j, k in combinations(range(len(names)), 3):
        def pick(D):
            cand = [((i, j), D[i][j]), ((i, k), D[i][k]), ((j, k), D[j][k])]
            mn = min(v for _, v in cand)
            w = [p for p, v in cand if v == mn]
            return w[0] if len(w) == 1 else None
        a, b = pick(D1), pick(D2)
        if a is None or b is None:
            amb += 1
            continue
        total += 1
        if a == b:
            agree += 1
    return {"triplets_tested": total, "triplets_agree": agree,
            "triplet_agreement": (agree / total) if total else float("nan"),
            "ambiguous": amb}


def sister_set(root: Node, leaf_name: str) -> frozenset:
    target = next((l for l in root.leaves() if l.name == leaf_name), None)
    if target is None or target.parent is None:
        return frozenset()
    out = set()
    for s in target.parent.children:
        if s is not target:
            out |= {l.name for l in s.leaves()}
    return frozenset(out)


# ---------- 画图辅助 ----------
def postorder(root: Node) -> list:
    out, stack = [], [(root, False)]
    while stack:
        node, done = stack.pop()
        if done:
            out.append(node)
        else:
            stack.append((node, True))
            for c in reversed(node.children):
                stack.append((c, False))
    return out


def rotate_by_order(root: Node, order: dict) -> None:
    """按参考叶序旋转子树，尽量让两棵树的叶序一致（tanglegram 减交叉）"""
    for n in postorder(root):
        if not n.children:
            continue

        def rank(x):
            vals = [order.get(l.name, 10 ** 9) for l in x.leaves()]
            vals = [v for v in vals if v < 10 ** 9]
            return sum(vals) / len(vals) if vals else 10 ** 9

        n.children.sort(key=rank)


def layout(root: Node):
    """返回 (节点→(x=深度层, y=叶序坐标), 叶名列表)"""
    dy = {}
    for i, l in enumerate(root.leaves()):
        dy[id(l)] = float(i)
    dx = {id(root): 0}
    for n in postorder(root):
        if n.is_leaf():
            continue
        for c in n.children:
            dx[id(c)] = dx[id(n)] + 1
        dy[id(n)] = sum(dy[id(c)] for c in n.children) / len(n.children)
    pos = {id(n): (dx[id(n)], dy[id(n)]) for n in root.nodes()}
    return pos, [l.name for l in root.leaves()]
