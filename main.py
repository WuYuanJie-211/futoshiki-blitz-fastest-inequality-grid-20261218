import os
import sys

sys.setrecursionlimit(10000)

_cache = {}

POP = [bin(i).count("1") for i in range(256)]
LOW = [(i & -i).bit_length() - 1 if i else -1 for i in range(256)]
HIGH = [i.bit_length() - 1 if i else -1 for i in range(256)]
STR = ["0", "1", "2", "3", "4", "5", "6", "7", "8"]


class _Abort(Exception):
    pass


def _tables(n):
    t = _cache.get(n)
    if t is not None:
        return t
    m = n * n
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
        peers.append(ps)
    units = []
    for r in range(n):
        units.append([r * n + c for c in range(n)])
    for c in range(n):
        units.append([r * n + c for r in range(n)])
    bits = [1 << v for v in range(n)]
    full = (1 << n) - 1
    # below[v] = mask of values < v (v is 0-based bit index); above[v] = values > v
    below = [(1 << v) - 1 for v in range(n)]
    above = [full ^ ((1 << (v + 1)) - 1) for v in range(n)]
    below_eq = [(1 << (v + 1)) - 1 for v in range(n)]
    above_eq = [full ^ ((1 << v) - 1) for v in range(n)]
    t = (peers, units, bits, full, below, above, below_eq, above_eq)
    _cache[n] = t
    return t


def solve_one(n, givens, pairs):
    peers, units, bits, full, below, above, below_eq, above_eq = _tables(n)
    m = n * n
    ineq = [[] for _ in range(m)]
    for a, b in pairs:
        ineq[a].append((b, True))
        ineq[b].append((a, False))

    dom0 = [full] * m
    for i, g in enumerate(givens):
        if g:
            dom0[i] = 1 << (g - 1)

    # Queue-driven propagation to a fixed point.
    # dom is mutated in place; queue holds cells whose domain just shrank.
    def propagate(dom, queue):
        inq = bytearray(m)
        for i in queue:
            inq[i] = 1
        pop = POP
        low = LOW
        high = HIGH
        while True:
            while queue:
                i = queue.pop()
                inq[i] = 0
                mi = dom[i]
                if mi == 0:
                    return False
                if mi & (mi - 1) == 0:
                    for p in peers[i]:
                        mp = dom[p]
                        if mp & mi:
                            mp &= ~mi
                            if mp == 0:
                                return False
                            dom[p] = mp
                            if not inq[p]:
                                inq[p] = 1
                                queue.append(p)
                for j, i_smaller in ineq[i]:
                    if i_smaller:
                        a, b = i, j
                    else:
                        a, b = j, i
                    ma = dom[a]
                    mb = dom[b]
                    # a < max(b)
                    na = ma & below[high[mb]]
                    if na != ma:
                        if na == 0:
                            return False
                        dom[a] = na
                        ma = na
                        if not inq[a]:
                            inq[a] = 1
                            queue.append(a)
                    # b > min(a)
                    nb = mb & above[low[ma]]
                    if nb != mb:
                        if nb == 0:
                            return False
                        dom[b] = nb
                        if not inq[b]:
                            inq[b] = 1
                            queue.append(b)
            # One scan per row/column: coverage, hidden singles and
            # naked pairs (two cells sharing a 2-value mask remove
            # those values from the rest of the unit).
            changed = False
            for unit in units:
                once = 0
                twice = 0
                all_single = True
                seen = []
                pair_masks = []
                for c in unit:
                    mc = dom[c]
                    twice |= once & mc
                    once |= mc
                    if mc & (mc - 1):
                        all_single = False
                        if pop[mc] == 2:
                            if mc in seen:
                                pair_masks.append(mc)
                            else:
                                seen.append(mc)
                if all_single:
                    continue
                if once != full:
                    return False
                hidden = once & ~twice
                while hidden:
                    bit = hidden & -hidden
                    hidden ^= bit
                    for c in unit:
                        if dom[c] & bit:
                            if dom[c] != bit:
                                dom[c] = bit
                                if not inq[c]:
                                    inq[c] = 1
                                    queue.append(c)
                                changed = True
                            break
                for pm in pair_masks:
                    for c in unit:
                        mc = dom[c]
                        if mc != pm and mc & pm:
                            mc &= ~pm
                            if mc == 0:
                                return False
                            dom[c] = mc
                            if not inq[c]:
                                inq[c] = 1
                                queue.append(c)
                            changed = True
            if not changed:
                return True

    def dyn_deg(i, pcs):
        d = 0
        for p in peers[i]:
            if pcs[p] > 1:
                d += 1
        for j, _sm in ineq[i]:
            if pcs[j] > 1:
                d += 2
        return d

    def search(dom, queue, var_mode, rng, budget):
        budget[0] -= 1
        if budget[0] < 0:
            raise _Abort()
        if not propagate(dom, queue):
            return None
        pcs = [POP[x] for x in dom]
        best = -1
        if var_mode == 1:
            # dom/deg: smallest domain-to-degree ratio.
            best_key = None
            for i in range(m):
                pc = pcs[i]
                if pc <= 1:
                    continue
                key = (pc / (dyn_deg(i, pcs) + 1), pc)
                if best_key is None or key < best_key:
                    best_key = key
                    best = i
            if best < 0:
                return dom
        else:
            # MRV, tie-break on dynamic degree (unresolved peers,
            # inequality neighbours weighted double).
            min_pc = 100
            for pc in pcs:
                if 1 < pc < min_pc:
                    min_pc = pc
            if min_pc == 100:
                return dom
            best_d = -1
            for i in range(m):
                if pcs[i] != min_pc:
                    continue
                d = dyn_deg(i, pcs)
                if d > best_d:
                    best_d = d
                    best = i
        # Value order: least constraining first. The score counts
        # peers holding the value plus, for each inequality
        # neighbour, how many of its values the choice would remove.
        cand = []
        mm = dom[best]
        while mm:
            bit = mm & -mm
            mm ^= bit
            score = 0
            for p in peers[best]:
                if dom[p] & bit:
                    score += 1
            v = LOW[bit]
            for j, i_smaller in ineq[best]:
                if i_smaller:
                    score += POP[dom[j] & below_eq[v]]
                else:
                    score += POP[dom[j] & above_eq[v]]
            cand.append((score, bit))
        cand.sort()
        bits = [b for _s, b in cand]
        if rng is not None:
            rng.shuffle(bits)
        for bit in bits:
            nd = dom[:]
            nd[best] = bit
            r = search(nd, [best], var_mode, rng, budget)
            if r is not None:
                return r
        return None

    # Primary strategy first; the node budget only trips on a
    # pathological puzzle, where a different variable order and
    # then seeded randomised restarts take over.
    sol = None
    seed = n * 1000003 + sum(givens) * 9176 + len(pairs) * 131
    for a, b in pairs:
        seed += a * 31 + b
    attempts = [(0, None, 4000), (1, None, 4000)]
    limit = 2000
    for k in range(8):
        attempts.append((0, seed + k * 7919, limit))
        limit *= 2
    attempts.append((0, None, 10 ** 9))
    for var_mode, rng_seed, node_limit in attempts:
        rng = None
        if rng_seed is not None:
            import random

            rng = random.Random(rng_seed)
        try:
            sol = search(dom0[:], list(range(m)), var_mode, rng, [node_limit])
        except _Abort:
            continue
        if sol is not None:
            break
    # Puzzles are guaranteed solvable with a unique solution.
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
    for _ in range(t):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        m = n * n
        givens = nums[pos:pos + m]
        pos += m
        pairs = []
        for _ in range(k):
            r1 = nums[pos]
            c1 = nums[pos + 1]
            r2 = nums[pos + 2]
            c2 = nums[pos + 3]
            pos += 4
            pairs.append((r1 * n + c1, r2 * n + c2))
        grid = solve_one(n, givens, pairs)
        for r in range(n):
            append(" ".join(map(STR.__getitem__, grid[r * n:(r + 1) * n])))
    return ("\n".join(out_lines) + "\n").encode()


def main():
    inp = None
    outp = None
    if os.path.isdir("/input"):
        for name in sorted(os.listdir("/input")):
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
    else:
        data = sys.stdin.buffer.read()
        sys.stdout.buffer.write(solve_batch(data))


if __name__ == "__main__":
    main()
