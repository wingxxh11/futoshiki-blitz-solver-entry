# Futoshiki Blitz solver.
#
# Each cell's possible values are a bitmask (bit v set means value v is
# still possible). A processed singleton is stored negated, so propagation
# never re-scans its peers. Propagation is queue-driven:
#   * a singleton value leaves every cell in its row and column;
#   * an inequality a < b trims a below b's largest possible value and
#     b above a's smallest possible value, through empty cells too.
# Whenever propagation settles, only the rows/columns that changed are
# scanned for hidden singles (a value with one possible cell in a unit)
# and naked pairs (two cells holding the same two values lock them out
# of the rest of the unit). Search branches on the cell with the fewest
# possible values, ties broken by inequality degree, values ascending,
# copying the mask list per branch. Static inequality-chain bounds seed
# the initial masks.
import os

TABLES = {}


def tables(n):
    t = TABLES.get(n)
    if t is None:
        peers = []
        for r in range(n):
            for c in range(n):
                ps = [r * n + cc for cc in range(n) if cc != c]
                ps += [rr * n + c for rr in range(n) if rr != r]
                peers.append(tuple(ps))
        units = []
        for r in range(n):
            units.append(tuple(r * n + c for c in range(n)))
        for c in range(n):
            units.append(tuple(r * n + c for r in range(n)))
        unit_mask = [(1 << (i // n)) | (1 << (n + i % n))
                     for i in range(n * n)]
        t = (peers, units, unit_mask)
        TABLES[n] = t
    return t


def solve(n, givens, ineqs):
    peers, units, unit_mask = tables(n)
    m = n * n
    full = (1 << (n + 1)) - 2  # bits 1..n
    greater = [[] for _ in range(m)]  # cells that must exceed i
    smaller = [[] for _ in range(m)]  # cells that must stay below i
    for a, b in ineqs:
        greater[a].append(b)
        smaller[b].append(a)
    greater = [tuple(x) for x in greater]
    smaller = [tuple(x) for x in smaller]
    degree = [len(greater[i]) + len(smaller[i]) for i in range(m)]

    # Static chain bounds: a cell above a chain of k inequalities holds
    # at least k + 1, and symmetrically from the top.
    lo = [1] * m
    hi = [n] * m
    for _ in range(m):
        changed = False
        for a, b in ineqs:
            if lo[b] < lo[a] + 1:
                lo[b] = lo[a] + 1
                changed = True
            if hi[a] > hi[b] - 1:
                hi[a] = hi[b] - 1
                changed = True
        if not changed:
            break
    if any(lo[i] > hi[i] for i in range(m)):
        return None  # inequality chain longer than the value range
    dom = []
    for i in range(m):
        g = givens[i]
        if g:
            dom.append(1 << g)
        else:
            dom.append(full & ~((1 << lo[i]) - 1) & ((1 << (hi[i] + 1)) - 1))

    def propagate(dom, stack, dirty):
        # Returns the dirty-unit mask, or -1 on contradiction.
        while stack:
            i = stack.pop()
            d = dom[i]
            if d <= 0:
                continue  # already-processed singleton
            if d & (d - 1) == 0:
                dom[i] = -d
                for p in peers[i]:
                    pd = dom[p]
                    if pd > 0:
                        if pd & d:
                            nd = pd & ~d
                            if nd == 0:
                                return -1
                            dom[p] = nd
                            stack.append(p)
                            dirty |= unit_mask[p]
                    elif pd == -d:
                        return -1
            if greater[i]:
                mn = (d & -d).bit_length() - 1
                if mn > 1:
                    keep = ~((1 << (mn + 1)) - 1)  # values above mn
                    for g in greater[i]:
                        gd = dom[g]
                        if gd > 0:
                            nd = gd & keep
                            if nd != gd:
                                if nd == 0:
                                    return -1
                                dom[g] = nd
                                stack.append(g)
                                dirty |= unit_mask[g]
                        elif (-gd).bit_length() - 1 <= mn:
                            return -1
            if smaller[i]:
                mx = d.bit_length() - 1
                if mx < n:
                    keep = (1 << mx) - 1  # values below mx
                    for s in smaller[i]:
                        sd = dom[s]
                        if sd > 0:
                            nd = sd & keep
                            if nd != sd:
                                if nd == 0:
                                    return -1
                                dom[s] = nd
                                stack.append(s)
                                dirty |= unit_mask[s]
                        elif (-sd).bit_length() - 1 >= mx:
                            return -1
        return dirty

    def scan_unit(dom, unit):
        # Hidden singles and naked pairs in one row/column.
        # Returns changed cells, or None on contradiction.
        once = 0
        twice = 0
        assigned = 0
        pair_list = []
        for i in unit:
            d = dom[i]
            if d < 0:
                d = -d
                assigned |= d
            elif d & (d - 1) == 0:
                assigned |= d
            elif d.bit_count() == 2:
                pair_list.append(d)
            twice |= once & d
            once |= d
        if once != full:
            return None  # some value has no cell left in this unit
        changed = []
        singles = once & ~twice & ~assigned
        while singles:
            bit = singles & -singles
            singles ^= bit
            for i in unit:
                d = dom[i]
                if d > 0 and d & bit:
                    if d != bit:
                        dom[i] = bit
                        changed.append(i)
                    break
            else:
                return None
        if len(pair_list) > 1:
            seen = []
            for mask in pair_list:
                if mask in seen:
                    for i in unit:
                        d = dom[i]
                        if d > 0 and d != mask and d & mask:
                            nd = d & ~mask
                            if nd == 0:
                                return None
                            dom[i] = nd
                            changed.append(i)
                else:
                    seen.append(mask)
        return changed

    def fixpoint(dom, stack):
        dirty = 0
        for i in stack:
            dirty |= unit_mask[i]
        dirty = propagate(dom, stack, dirty)
        if dirty < 0:
            return False
        while dirty:
            lsb = dirty & -dirty
            dirty ^= lsb
            ch = scan_unit(dom, units[lsb.bit_length() - 1])
            if ch is None:
                return False
            if ch:
                for i in ch:
                    dirty |= unit_mask[i]
                dirty = propagate(dom, ch, dirty)
                if dirty < 0:
                    return False
        return True

    def search(dom):
        best = -1
        best_cnt = 99
        best_deg = -1
        for i in range(m):
            d = dom[i]
            if d > 0 and d & (d - 1):
                cnt = d.bit_count()
                if cnt < best_cnt or (cnt == best_cnt
                                      and degree[i] > best_deg):
                    best = i
                    best_cnt = cnt
                    best_deg = degree[i]
        if best < 0:
            return dom
        d = dom[best]
        while d:
            bit = d & -d
            d ^= bit
            nd = dom[:]
            nd[best] = bit
            if fixpoint(nd, [best]):
                r = search(nd)
                if r is not None:
                    return r
        return None

    if not fixpoint(dom, list(range(m))):
        return None
    sol = search(dom)
    if sol is None:
        return None
    return [(-d if d < 0 else d).bit_length() - 1 for d in sol]


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as f:
        nums = list(map(int, f.read().split()))
    pos = 1
    out_lines = []
    for _ in range(nums[0]):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        givens = nums[pos:pos + n * n]
        pos += n * n
        ineqs = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]
            pos += 4
            ineqs.append((r1 * n + c1, r2 * n + c2))
        sol = solve(n, givens, ineqs)
        for r in range(n):
            out_lines.append(" ".join(str(sol[r * n + c]) for c in range(n)))
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as f:
        f.write("\n".join(out_lines) + "\n")


if __name__ == "__main__":
    main()
