"""Futoshiki solver: bitmask domains, start bounds from the transitive inequality
order within each row and column, givens cleared from their rows and columns in
one batched pass at the root, queue-driven propagation, hidden singles (a
row/column is scanned only when a table sum of per-value counters shows a value
with zero or one place) and naked pairs (looked for only in rows/columns where a cell newly became
two-valued, and only when a counter sum shows two equal two-value cells), weighted MRV search (weights grow on failures, wipe-outs and hidden-single
conflicts, the
bump growing 1% per conflict so recent ones count more; last conflict first) that branches on a row/column value with two places left when
every open cell has three or more candidates (the heaviest such pair, fewer
candidates first; a place that fails at once gains weight; such values are found
by the same counter sums, with a fixed cell counting 3). Value order follows
the inequality chains: a cell with at least as many chain cells below it as
above tries its largest value first, and a pair branch on a high (low) value
tries the place leaning high (low) first when both places are the same size.

Reads every /input/<id>.in as bytes and writes /output/<id>.out (MAKEFUN_INPUT_DIR
and MAKEFUN_OUTPUT_DIR override the folders). With no input folder it reads stdin
and prints the grids.
"""
import os
import sys

_GEOM = {}


def geometry(n):
    g = _GEOM.get(n)
    if g is None:
        nn = n * n
        rows = [list(range(r * n, r * n + n)) for r in range(n)]
        cols = [list(range(c, nn, n)) for c in range(n)]
        peers = []
        for i in range(nn):
            r, c = divmod(i, n)
            peers.append([j for j in rows[r] if j != i] + [j for j in cols[c] if j != i])
        # ubit[i]: bit of i's row (0..n-1) and of its column (n..2n-1) in the unit list
        ubit = [(1 << (i // n)) | (1 << (n + i % n)) for i in range(nn)]
        units = rows + cols
        # each unit's cells as one bit mask; the two-value masks of size n
        g = _GEOM[n] = (units, peers, ubit, [sum(1 << j for j in u) for u in units],
                        frozenset((1 << x) | (1 << y) for x in range(n) for y in range(x)))
    return g


# _SP[n][d]: d's values spread into 6-bit counters, 1 per value of an open
# cell, 2 for the value of a fixed cell (at most 16, even while a pass has
# fixed cells whose peers are not cleared yet). Summing a unit's entries, a
# counter of 0 is a value with no place, a counter of 1 a hidden single (one
# open cell, no fixed one). A per-size dict in the table maps the counters'
# marker bits back to values, filled as they come up.
_SP = {}


def solve(n, givens, pairs):
    """givens: list of nn ints (0 = empty); pairs: list of (a, b) cell ids with a < b.
    Returns a list holding the first solution found (a list of values)."""
    nn = n * n
    full = (1 << n) - 1
    units, peers, ubit, umask, two = geometry(n)
    nu = 2 * n
    hm = 1 << (n // 2)
    hs = _SP.get(n)
    if hs is None:
        sp = [0] * (1 << n)
        for d in range(1, 1 << n):
            b = d & -d
            sp[d] = sp[d ^ b] + (1 << 6 * (b.bit_length() - 1))
        for v in range(n):
            sp[1 << v] = 2 << 6 * v
        # bit 5 of each counter after adding 30 (31): the count is at least 2 (1)
        k32 = sum(32 << (6 * v) for v in range(n))
        # search table: a fixed cell counts 3, so a counter of exactly 2 is a
        # value with two open places (peers of fixed cells are cleared there)
        sq = sp[:]
        for v in range(n):
            sq[1 << v] = 3 << 6 * v
        # pair table: a 4-bit counter per two-value mask; a unit can hold a
        # naked pair only when some counter reaches 2 (8 + 6 cannot carry)
        tp = [0] * (1 << n)
        q = 0
        for x in range(n):
            for y in range(x):
                tp[(1 << x) | (1 << y)] = 1 << 4 * q
                q += 1
        hs = _SP[n] = (sp.__getitem__, k32, k32 // 32 * 30, k32 // 32 * 31, {},
                       # a unit's cells as a slice of the domain list (rows, then columns)
                       [slice(r * n, r * n + n) for r in range(n)] + [slice(c, n * n, n) for c in range(n)],
                       sq.__getitem__, k32 // 32 * 2, tp.__getitem__,
                       sum(6 << 4 * r for r in range(q)), sum(8 << 4 * r for r in range(q)))
    spg, k32, k30, k31, cvt, getu, sqg, k2, tpg, k6p, k8p = hs
    up = [()] * nn    # cells that must be greater than i
    down = [()] * nn  # cells that must be smaller than i
    # Branching weight starts at 1 + the cell's inequality degree (see below).
    wt = [1.0] * nn
    for a, b in pairs:
        up[a] += (b,)
        down[b] += (a,)
        wt[a] += 1.0
        wt[b] += 1.0
    dom = [full] * nn
    # hv[i]: the cell sits above at least as many cells of its inequality
    # chains as below, so its larger values are tried first.
    hv = [False] * nn
    if pairs:
        # Transitive closure of "greater than". The row-mates (or column-mates)
        # known greater than a cell hold distinct values, so k of them cap the
        # cell at n - k; k smaller ones lift it to at least k + 1.
        def reach(i, nxt, memo):
            h = memo.get(i)
            if h is None:
                h = 0
                for j in nxt[i]:
                    h |= (1 << j) | reach(j, nxt, memo)
                memo[i] = h
            return h

        gt = {}
        lt = {}

        ineq = {c for p in pairs for c in p}
        for i in ineq:
            g = reach(i, up, gt)
            s = reach(i, down, lt)
            r = umask[i // n]
            c = umask[n + i % n]
            kg = max((g & r).bit_count(), (g & c).bit_count())
            kl = max((s & r).bit_count(), (s & c).bit_count())
            dom[i] = ((1 << (n - kg)) - 1) & ~((1 << kl) - 1)
            hv[i] = s.bit_count() >= g.bit_count()
    # Root, batched: each row's and column's given values are taken from its
    # open cells in one pass, so the givens need no peer loop of their own.
    fx = [0] * (2 * n)
    gv = []
    for i, v in enumerate(givens):
        if v:
            b = 1 << (v - 1)
            r = i // n
            c = n + i % n
            if (fx[r] | fx[c]) & b:
                return []
            fx[r] |= b
            fx[c] |= b
            dom[i] = b
            gv.append(i)
    queue = []
    if gv:
        for i in range(nn):
            if not givens[i]:
                d = dom[i] & ~(fx[i // n] | fx[n + i % n])
                if not d:
                    return []
                dom[i] = d
                if not d & (d - 1):
                    queue.append(i)
    if pairs:
        # every inequality cell once (not once per inequality it is in)
        queue += ineq

    def values(low):
        u = cvt[low] = sum(1 << v for v in range(n) if low >> (6 * v + 5) & 1)
        return u

    def propagate(dom, queue, pd=0, dirty=0):
        # Units (rows/columns) holding a cell that changed since their last
        # hidden-single scan; the others are known to be stable. pd: units with
        # a cell that became two-valued since the last naked-pair scan (only
        # there can a new pair appear; domains only shrink down the tree).
        while True:
            while queue:
                i = queue.pop()
                dirty |= ubit[i]
                d = dom[i]
                if d & (d - 1) == 0:
                    nb = ~d
                    for j in peers[i]:
                        e = dom[j]
                        if e & d:
                            f = e & nb
                            if not f:
                                return fail(j)
                            dom[j] = f
                            # Re-queue j only if it became a single or lost a
                            # bound one of its inequalities reads; otherwise
                            # only its row and column need a hidden-single scan.
                            g = f & (f - 1)
                            if not g:
                                queue.append(j)
                                continue
                            if not g & (g - 1):
                                pd |= ubit[j]
                            if (d == e & -e and up[j]) or (f < d and down[j]):
                                queue.append(j)
                            else:
                                dirty |= ubit[j]
                lo = d & -d
                if up[i]:
                    keep = ~((lo << 1) - 1)
                    for j in up[i]:
                        e = dom[j]
                        f = e & keep
                        if f != e:
                            if not f:
                                return fail(j)
                            dom[j] = f
                            if f in two:
                                pd |= ubit[j]
                            if f & (f - 1) == 0 or up[j]:
                                queue.append(j)
                            else:
                                dirty |= ubit[j]
                if down[i]:
                    keep = (1 << (d.bit_length() - 1)) - 1
                    for j in down[i]:
                        e = dom[j]
                        f = e & keep
                        if f != e:
                            if not f:
                                return fail(j)
                            dom[j] = f
                            if f in two:
                                pd |= ubit[j]
                            if f & (f - 1) == 0 or down[j]:
                                queue.append(j)
                            else:
                                dirty |= ubit[j]
            # hidden singles over rows and columns
            if not dirty:
                return True
            dd = dirty
            dirty = 0
            while dd:
                ui = dd & -dd
                dd ^= ui
                ui = ui.bit_length() - 1
                t = sum(map(spg, dom[getu[ui]]))
                low = (t + k30) & k32 ^ k32
                if not low:
                    continue
                unit = units[ui]
                if (t + k31) & k32 ^ k32:
                    # a value has no place left in this unit: share the bump
                    # among the unit's open cells
                    w = inc[0] / n
                    for c in unit:
                        d = dom[c]
                        if d & (d - 1):
                            wt[c] += w
                    inc[0] *= 1.01
                    return False
                u = cvt.get(low) or values(low)
                if u:
                    for c in unit:
                        d = dom[c]
                        x = d & u
                        if x and d != x:
                            if x & (x - 1):
                                return fail(c)
                            dom[c] = x
                            queue.append(c)
            if queue:
                continue
            # naked pairs: two cells of a unit left with the same two values
            # take those values from the rest of the unit; only a unit where a
            # cell became two-valued since the last scan can hold a new pair
            if not pd:
                return True
            dd = pd
            pd = 0
            while dd:
                ui = dd & -dd
                dd ^= ui
                ui = ui.bit_length() - 1
                if not (sum(map(tpg, dom[getu[ui]])) + k6p) & k8p:
                    continue
                unit = units[ui]
                seen = {}
                for c in unit:
                    d = dom[c]
                    if d in two:
                        o = seen.get(d)
                        if o is None:
                            seen[d] = c
                        else:
                            nb = ~d
                            for e in unit:
                                f = dom[e]
                                if f & d and e != c and e != o:
                                    f &= nb
                                    if not f:
                                        return fail(e)
                                    dom[e] = f
                                    if f in two:
                                        pd |= ubit[e]
                                    queue.append(e)
            if not queue:
                return True

    sols = []
    # Branching weight: starts at the cell's inequality degree and grows each time
    # a value tried on the cell fails at once, or the cell's own domain is the one
    # propagation wipes out (domain size / weight, smallest first). The bump
    # grows 1% per conflict, so recent conflicts count more (an aging scheme);
    # weights are scaled down together before the floats get large.
    inc = [1.0]

    def fail(c):
        wt[c] += inc[0]
        inc[0] *= 1.01
        return False
    # Last conflict: the cell whose every value failed is branched on first again
    # after backtracking, while it is still open.
    lc = [-1]

    def search(dom):
        if inc[0] > 1e100:
            for i in range(nn):
                wt[i] *= 1e-100
            inc[0] *= 1e-100
        best = lc[0]
        if best < 0 or not dom[best] & (dom[best] - 1):
            best = -1
            bc = 1e9
            for i in range(nn):
                d = dom[i]
                if d & (d - 1):
                    k = d.bit_count() / wt[i]
                    if k < bc:
                        bc = k
                        best = i
        if best < 0:
            sols.append([d.bit_length() for d in dom])
            return True
        d = dom[best]
        if d.bit_count() > 2:
            # A row or column value with only two places left: branch on those
            # two places instead (two branches instead of three or more). Of all
            # such values take the one whose two places weigh most together, and
            # try the place with fewer candidates first.
            pick = None
            top = -1
            for ui in range(nu):
                low = ((sum(map(sqg, dom[getu[ui]])) ^ k2) + k31) & k32 ^ k32
                if not low:
                    continue
                x = cvt.get(low) or values(low)
                unit = units[ui]
                while x:
                    v = x & -x
                    x ^= v
                    a = -1
                    for c in unit:
                        if dom[c] & v:
                            if a < 0:
                                a = c
                            else:
                                b = c
                                break
                    w = wt[a] + wt[b]
                    if w > top:
                        top = w
                        ka = dom[a].bit_count()
                        kb = dom[b].bit_count()
                        # equal sizes: a high value goes first to the place
                        # that leans high, a low value to the one that leans low
                        if ka == kb and hv[a] != hv[b] and hv[a] != (v > hm):
                            ka += 1
                        if ka <= kb:
                            pick = (a, b, v)
                        else:
                            pick = (b, a, v)
            if pick is not None:
                a, b, v = pick
                for c in (a, b):
                    nd = dom[:]
                    nd[c] = v
                    if propagate(nd, [c]):
                        if search(nd):
                            return True
                    else:
                        fail(c)
                return False
        hi = hv[best]
        while d:
            b = 1 << (d.bit_length() - 1) if hi else d & -d
            d ^= b
            nd = dom[:]
            nd[best] = b
            if propagate(nd, [best]):
                if search(nd):
                    return True
            else:
                fail(best)
        lc[0] = best
        return False

    if propagate(dom, queue, (1 << nu) - 1, (1 << nu) - 1):
        search(dom)
    return sols


def run(text):
    w = list(map(int, text.split()))
    out = []
    p = 1
    for _ in range(w[0]):
        n = w[p]
        k = w[p + 1]
        p += 2
        givens = w[p:p + n * n]
        p += n * n
        q = p + 4 * k
        # each inequality is r1 c1 r2 c2; read all four columns by strided slices
        pairs = [(r1 * n + c1, r2 * n + c2)
                 for r1, c1, r2, c2 in zip(w[p:q:4], w[p + 1:q:4], w[p + 2:q:4], w[p + 3:q:4])]
        p = q
        sol = solve(n, givens, pairs)[0]
        for r in range(0, n * n, n):
            out.append(" ".join(map(str, sol[r:r + n])))
    return "\n".join(out) + "\n"


def main():
    ind = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outd = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    if os.path.isdir(ind):
        for name in sorted(os.listdir(ind)):
            if name.endswith(".in"):
                with open(os.path.join(ind, name), "rb") as f:
                    data = f.read()
                # The numbers are parsed straight from the bytes (int() takes
                # ASCII digits): decoding as utf-8-sig would first import that
                # codec, a fixed cost of each run. A leading BOM is cut here.
                if data[:3] == b"\xef\xbb\xbf":
                    data = data[3:]
                res = run(data)
                with open(os.path.join(outd, name[:-3] + ".out"), "wb") as f:
                    f.write(res.encode())
    else:
        sys.stdout.write(run(sys.stdin.read()))
        sys.stdout.flush()
    # Every output file is written and closed by now: leave at once, without
    # the interpreter's teardown of the objects the run built.
    os._exit(0)


if __name__ == "__main__":
    main()
