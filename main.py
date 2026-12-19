import os
import sys

POP = [i.bit_count() for i in range(256)]
STR = ["0", "1", "2", "3", "4", "5", "6", "7", "8"]
_TC = {}


def _tables(n):
    t = _TC.get(n)
    if t is not None:
        return t
    m = n * n
    full = (1 << n) - 1
    peers = []
    for i in range(m):
        r, c = divmod(i, n)
        ps = []
        base = r * n
        for k in range(n):
            if k != c:
                ps.append(base + k)
            if k != r:
                ps.append(k * n + c)
        peers.append(tuple(ps))
    units = []
    for r in range(n):
        units.append(tuple(r * n + c for c in range(n)))
    for c in range(n):
        units.append(tuple(r * n + c for r in range(n)))
    # dbits[i]: row-unit bit | column-unit bit (dirty-unit mask).
    # HI[x]: values below max(x). LO[x]: values above min(x).
    dbits = [(1 << (i // n)) | (1 << (n + (i % n))) for i in range(m)]
    HI = [((1 << (i.bit_length() - 1)) - 1) if i else 0 for i in range(256)]
    LO = [(full ^ (((i & -i) << 1) - 1)) if i else full for i in range(256)]
    t = (peers, units, dbits, full, HI, LO)
    _TC[n] = t
    return t


class _Abort(Exception):
    pass


def solve_one(n, givens, nums, pos, k):
    peers, units, dbits, full, HI, LO = _tables(n)
    m = n * n
    # Ordered inequality pairs per endpoint: (smaller, larger), so
    # propagation never rebuilds the pair or tests which end popped.
    # Domain sizes are read off the masks with POP where they are
    # needed instead of being maintained in a parallel list: the
    # masks are at most 8 bits, and dropping the parallel list
    # removes a store from every trim and a copy from every branch.
    ineq = [[] for _ in range(m)]
    endpoints = []
    seen_ep = bytearray(m)
    for _ in range(k):
        a = nums[pos] * n + nums[pos + 1]
        b = nums[pos + 2] * n + nums[pos + 3]
        pos += 4
        pair = (a, b)
        ineq[a].append(pair)
        ineq[b].append(pair)
        if not seen_ep[a]:
            seen_ep[a] = 1
            endpoints.append(a)
        if not seen_ep[b]:
            seen_ep[b] = 1
            endpoints.append(b)
    ineq = [tuple(x) for x in ineq]

    dom = [full] * m
    initq = list(endpoints)
    for i, g in enumerate(givens):
        if g:
            dom[i] = 1 << (g - 1)
            if not seen_ep[i]:
                seen_ep[i] = 1
                initq.append(i)

    # Queue-driven propagation: singleton values leave their row and
    # column; each inequality trims the smaller cell below the
    # larger one's maximum and the larger above the smaller one's
    # minimum. When the queue drains, units touched since the last
    # scan are swept for hidden singles and naked pairs.
    def propagate(dom, queue):
        if not queue:
            return True
        inq = bytearray(m)
        dirty = 0
        qa = queue.append
        qp = queue.pop
        pop_ = POP
        hi = HI
        lo = LO
        peers_l = peers
        ineq_l = ineq
        dbits_l = dbits
        units_l = units
        full_l = full
        for i in queue:
            inq[i] = 1
            dirty |= dbits_l[i]
        while True:
            while queue:
                i = qp()
                inq[i] = 0
                mi = dom[i]
                if mi == 0:
                    return False
                if mi & (mi - 1) == 0:
                    nmi = ~mi
                    for p in peers_l[i]:
                        mp = dom[p]
                        nm = mp & nmi
                        if nm != mp:
                            if nm == 0:
                                return False
                            dom[p] = nm
                            dirty |= dbits_l[p]
                            if not inq[p]:
                                inq[p] = 1
                                qa(p)
                for a, b in ineq_l[i]:
                    ma = dom[a]
                    mb = dom[b]
                    na = ma & hi[mb]
                    if na != ma:
                        if na == 0:
                            return False
                        dom[a] = na
                        dirty |= dbits_l[a]
                        ma = na
                        if not inq[a]:
                            inq[a] = 1
                            qa(a)
                    nb = mb & lo[ma]
                    if nb != mb:
                        if nb == 0:
                            return False
                        dom[b] = nb
                        dirty |= dbits_l[b]
                        if not inq[b]:
                            inq[b] = 1
                            qa(b)
            if not dirty:
                return True
            d = dirty
            dirty = 0
            while d:
                bit = d & -d
                d ^= bit
                unit = units_l[bit.bit_length() - 1]
                once = 0
                twice = 0
                all_single = True
                seen = None
                pairmasks = None
                for c in unit:
                    mc = dom[c]
                    twice |= once & mc
                    once |= mc
                    pc = pop_[mc]
                    if pc > 1:
                        all_single = False
                        if pc == 2:
                            if seen is None:
                                seen = [mc]
                            elif mc in seen:
                                if pairmasks is None:
                                    pairmasks = [mc]
                                else:
                                    pairmasks.append(mc)
                            else:
                                seen.append(mc)
                if all_single:
                    continue
                if once != full_l:
                    return False
                hidden = once & ~twice
                if hidden:
                    # Each hidden value sits in exactly one cell of
                    # the unit, so one pass assigns them all.
                    for c in unit:
                        hb = dom[c] & hidden
                        if hb and dom[c] != hb:
                            dom[c] = hb
                            dirty |= dbits_l[c]
                            if not inq[c]:
                                inq[c] = 1
                                qa(c)
                if pairmasks:
                    for pm in pairmasks:
                        npm = ~pm
                        for c in unit:
                            mc = dom[c]
                            if mc != pm and mc & pm:
                                mc &= npm
                                if mc == 0:
                                    return False
                                dom[c] = mc
                                dirty |= dbits_l[c]
                                if not inq[c]:
                                    inq[c] = 1
                                    qa(c)

    def search(dom, queue, budget):
        budget[0] -= 1
        if budget[0] < 0:
            raise _Abort()
        if not propagate(dom, queue):
            return None
        # MRV first; the dynamic-degree tie-break (unresolved
        # peers, inequality neighbours weighted double) is computed
        # only for cells tied at the minimum domain size.
        bp = 100
        for i in range(m):
            pc = POP[dom[i]]
            if 1 < pc < bp:
                bp = pc
                if bp == 2:
                    break
        if bp == 100:
            return dom
        best = -1
        bd = -1
        for i in range(m):
            if POP[dom[i]] != bp:
                continue
            d = 0
            for p in peers[i]:
                dp = dom[p]
                if dp & (dp - 1):
                    d += 1
            for a, b in ineq[i]:
                dp = dom[b if a == i else a]
                if dp & (dp - 1):
                    d += 2
            if d > bd:
                bd = d
                best = i
        mm = dom[best]
        while mm:
            bit = mm & -mm
            mm ^= bit
            nd = dom[:]
            nd[best] = bit
            r = search(nd, [best], budget)
            if r is not None:
                return r
        return None

    def probe(dom):
        # Singleton consistency, used only if plain search exceeds
        # its node budget on a pathological puzzle.
        progress = True
        while progress:
            progress = False
            for i in range(m):
                if POP[dom[i]] <= 1:
                    continue
                mm = dom[i]
                while mm:
                    bit = mm & -mm
                    mm ^= bit
                    nd = dom[:]
                    nd[i] = bit
                    if not propagate(nd, [i]):
                        dom[i] &= ~bit
                        if dom[i] == 0:
                            return
                        progress = True
                        if not propagate(dom, [i]):
                            return
                        break

    propagate(dom, list(initq))
    try:
        sol = search(dom[:], [], [150])
    except _Abort:
        sol = None
    if sol is None:
        probe(dom)
        sol = search(dom, [], [10 ** 9])
    return [sol[i].bit_length() for i in range(m)]


def solve_batch(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    pos = 0
    t = nums[pos]
    pos += 1
    out_lines = []
    append = out_lines.append
    get = STR.__getitem__
    for _ in range(t):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        m = n * n
        givens = nums[pos:pos + m]
        pos += m
        grid = solve_one(n, givens, nums, pos, k)
        pos += 4 * k
        for r in range(n):
            append(" ".join(map(get, grid[r * n:(r + 1) * n])))
    return ("\n".join(out_lines) + "\n").encode()


def main():
    inp = None
    outp = None
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    for name in names:
        if name.endswith(".in"):
            inp = os.path.join("/input", name)
            outp = os.path.join("/output", name[:-3] + ".out")
            break
    if inp is not None:
        with open(inp, "rb") as f:
            data = f.read()
        result = solve_batch(data)
        os.makedirs("/output", exist_ok=True)
        with open(outp, "wb") as f:
            f.write(result)
        try:
            os.chmod(outp, 0o644)
        except OSError:
            pass
    else:
        data = sys.stdin.buffer.read()
        sys.stdout.buffer.write(solve_batch(data))


if __name__ == "__main__":
    main()
