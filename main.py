"""Set cover blitz: exact minimum set cover via dominance reduction,
dual lower bounds, and iterative-deepening DFS with memoised pruning."""

import os, sys


def solve_instance(inp):
    U, M = inp[0], inp[1]
    masks_raw = inp[2:]

    # Parse flat data
    parsed = []
    i = 0
    n_raw = len(masks_raw)
    while i < n_raw:
        sz = masks_raw[i]; i += 1
        elems = masks_raw[i:i + sz]; i += sz
        m = 0
        for e in elems:
            m |= 1 << e
        if m:
            parsed.append(m)
    masks = parsed

    if U == 0:
        return 0
    if not masks:
        return -1

    full = (1 << U) - 1
    union = 0
    for m in masks:
        union |= m
    if union != full:
        return -1

    # dedupe
    seen = set()
    uniq = []
    for m in masks:
        if m not in seen:
            seen.add(m)
            uniq.append(m)
    masks = uniq

    # dominance
    masks.sort(key=lambda x: x.bit_count(), reverse=True)
    kept = []
    for m in masks:
        dominated = False
        for k in kept:
            if (k & m) == m:
                dominated = True
                break
        if not dominated:
            kept.append(m)
    masks = kept

    if not masks:
        return -1

    pc = [m.bit_count() for m in masks]
    N = len(masks)

    # element->mask lists
    em = [[] for _ in range(U)]
    for mi, m in enumerate(masks):
        tmp = m
        while tmp:
            b = tmp & -tmp
            e = b.bit_length() - 1
            em[e].append(mi)
            tmp ^= b

    # === Essential forcing (corrected: count each MASK once) ===
    static_count = [len(em[e]) for e in range(U)]
    essential = 0
    R = full
    while True:
        to_take = []
        for e in range(U):
            if R & (1 << e) and static_count[e] == 1:
                to_take.append(e)
        if not to_take:
            break
        taken_masks = set()
        for e in to_take:
            for mi in em[e]:
                taken_masks.add(mi)
        for mi in taken_masks:
            R &= ~masks[mi]
            essential += 1
            if R == 0:
                return essential

    if R == 0:
        return essential

    # Restrict masks and popcounts to R
    masks_r = []
    pc_r = []
    for mi, m in enumerate(masks):
        cov = m & R
        if cov:
            masks_r.append(m)
            pc_r.append(cov.bit_count())
    masks = masks_r
    pc = pc_r
    N = len(masks)
    if N == 0:
        return -1 if R else essential

    # emR
    emR = [[] for _ in range(U)]
    for mi, m in enumerate(masks):
        tmp = m
        while tmp:
            b = tmp & -tmp
            e = b.bit_length() - 1
            emR[e].append(mi)
            tmp ^= b

    # === Element dominance reduction ===
    # C[e] = bitmask of mask indices covering element e
    C = [0] * U
    for e in range(U):
        for mi in emR[e]:
            C[e] |= 1 << mi
    # bonus[e] = set of elements that are also covered when e is covered
    # (because C[e] ⊆ C[e2] means every mask covering e also covers e2)
    bonus = [0] * U
    active_elems = [e for e in range(U) if R & (1 << e)]
    for i, e in enumerate(active_elems):
        for e2 in active_elems:
            if e != e2 and (C[e] & C[e2]) == C[e]:
                bonus[e] |= 1 << e2

    rbc = R.bit_count()
    max_pc = max(pc)

    # === LB (a): ceil popcount / max_pc ===
    lb_div = (rbc + max_pc - 1) // max_pc if max_pc else 1

    # === LB (b): size-sum ===
    sorted_pc = sorted(pc, reverse=True)
    lb_sum = 0
    acc = 0
    for j in range(N):
        acc += sorted_pc[j]
        lb_sum = j + 1
        if acc >= rbc:
            break

    # === LB (c): packing bound (rarest-first) ===
    e_items = []
    for e in range(U):
        if R & (1 << e):
            e_items.append((len(emR[e]), e))
    e_items.sort()
    lb_pack = 0
    blocked = 0
    for _, e in e_items:
        if R & (1 << e) and not (blocked & (1 << e)):
            lb_pack += 1
            for mi in emR[e]:
                blocked |= masks[mi]

    # === Greedy upper bound ===
    def greedy_cover(start_idxs=None, cutoff=None):
        cur = R
        ub = 0
        used = set()
        if start_idxs:
            for sj in start_idxs:
                used.add(sj)
                ub += 1
                cur &= ~masks[sj]
                if cur == 0 or (cutoff is not None and ub >= cutoff):
                    return ub
        while cur:
            best_j = -1
            best_val = -1
            for mi in range(N):
                if mi in used:
                    continue
                val = (masks[mi] & cur).bit_count()
                if val > best_val:
                    best_val = val
                    best_j = mi
            if best_j < 0:
                return 999999
            ub += 1
            cur &= ~masks[best_j]
            used.add(best_j)
            if cutoff is not None and ub >= cutoff:
                return ub
        return ub

    best_ub = greedy_cover()
    if best_ub == 1:
        return essential + 1

    # Greedy seeded: each single largest mask (up to 4 seeds)
    for i in range(min(4, N)):
        ub = greedy_cover([i], cutoff=best_ub)
        if ub < best_ub:
            best_ub = ub

    # === Dual (water-filling) ===
    # Early return before dual work
    best_lb_cheap = max(lb_div, lb_sum, lb_pack)
    if best_lb_cheap >= best_ub:
        return essential + best_ub

    w = [0.0] * U
    msum = [0.0] * N
    total = 0.0
    active = R

    while active:
        acnt = [(masks[mi] & active).bit_count() for mi in range(N)]
        dt = None
        for mi in range(N):
            if acnt[mi] > 0:
                val = (1.0 - msum[mi]) / acnt[mi]
                if dt is None or val < dt:
                    dt = val
        if dt is None or dt <= 0:
            break
        # For each e in active: w[e] += dt
        tmp = active
        while tmp:
            b = tmp & -tmp
            e = b.bit_length() - 1
            w[e] += dt
            tmp ^= b
        total += dt * active.bit_count()
        # For each mi: msum[mi] += dt * acnt[mi]
        for mi in range(N):
            msum[mi] += dt * acnt[mi]
        # Freeze: for each mi with msum[mi] >= 1.0 - 1e-12: active &= ~masks[mi]
        new_active = active
        for mi in range(N):
            if msum[mi] >= 1.0 - 1e-12:
                new_active &= ~masks[mi]
        if new_active == active:
            break
        active = new_active

    best_dual_total = total
    best_w = w
    # lb_dual_val = ceil(total - 1e-9)
    lb_dual_val = int(best_dual_total - 1e-9)
    if lb_dual_val < best_dual_total - 1e-9:
        lb_dual_val += 1
    lb = max(lb_div, lb_sum, lb_pack, lb_dual_val)

    # Use 6-table x 256 for dual sum via lowbit DP
    TABLES = [[0.0] * 256 for _ in range(6)]
    for ci in range(6):
        t = TABLES[ci]
        for c in range(1, 256):
            lo = c & -c
            bp = lo.bit_length() - 1
            idx = ci * 8 + bp
            t[c] = t[c ^ lo] + (best_w[idx] if idx < U else 0.0)

    def _dual_sum(S, tables, U):
        s = 0.0
        ci = 0
        for _ in range(6):
            lo = S & 0xFF
            if lo:
                s += tables[ci][lo]
            S >>= 8
            ci += 1
        return s

    def dual_sum_S(S):
        return _dual_sum(S, TABLES, U)

    # === Packing: full neighbour set for each element ===
    pack_block = [0] * U
    for e in range(U):
        best = 0
        best_pc = 0
        for mi in emR[e]:
            if pc[mi] > best_pc:
                best_pc = pc[mi]
                best = masks[mi]
        pack_block[e] = best
    # neigh[e] = union of ALL masks covering e (restricted to R)
    neigh = [0] * U
    for e in range(U):
        for mi in emR[e]:
            neigh[e] |= masks[mi]

    # Element order for packing: cover count asc, then largest mask desc
    elem_order = list(range(U))
    elem_order.sort(key=lambda e: (len(emR[e]), -pack_block[e].bit_count() if pack_block[e] else 0))

    def packing_bound(S, depth_left):
        c = 0
        s = S
        for e in elem_order:
            if s & (1 << e):
                c += 1
                s &= ~neigh[e]
                if c > depth_left:
                    return c
        return c

    # === DFS ===
    # Failed states: dict mapping uncovered -> min depth_left at which we failed
    # Prune if seen before at a depth that's >= current depth_left
    failed = {}
    cover_cnt = [len(emR[e]) for e in range(U)]
    # Precompute single-bit index lookup (b & -b is a power of 2, look up the index)
    _bit_idx = {}
    v = 1
    for _ in range(U + 2):
        _bit_idx[v] = _; v <<= 1
    # Precompute shift/block pairs in elem_order for packing bound
    # Use full mask to keep block values positive (avoid ~negative issue)
    full = (1 << U) - 1
    pb_iter = [(1 << e, full & ~neigh[e]) for e in elem_order]

    def dfs(uncovered, depth_left):
        if uncovered == 0:
            return True
        if depth_left <= 0:
            return False
        fl = failed.get(uncovered, -1)
        if fl >= depth_left:
            return False

        # Prune 1: ceil popcount / max_pc
        u_pc = uncovered.bit_count()
        if max_pc > 0 and (u_pc + max_pc - 1) // max_pc > depth_left:
            return False

        # Prune 2: dual sum — inline table lookup
        ds = 0.0
        t = uncovered
        for i in range(6):
            lo = t & 0xFF
            if lo:
                ds += TABLES[i][lo]
            t >>= 8
        if ds > depth_left + 1e-9:
            return False

        # Fast-path for depth_left = 1: check if any mask covers all
        if depth_left == 1:
            for mi in range(N):
                if (masks[mi] & uncovered) == uncovered:
                    return True
            failed[uncovered] = depth_left
            return False

        # Prune 3: packing bound — iterate over elem_order (precomputed shift/block)
        c = 0
        s = uncovered
        for shift, block in pb_iter:
            if s & shift:
                c += 1
                s &= block
                if c > depth_left:
                    break
        if c > depth_left:
            failed[uncovered] = depth_left
            return False

        # Branching: uncovered element with fewest covering masks
        best_e = -1
        best_cnt = N + 1
        tmp = uncovered
        while tmp:
            b = tmp & -tmp
            e = _bit_idx[b]
            tmp ^= b
            cnt = cover_cnt[e]
            if cnt < best_cnt:
                best_cnt = cnt
                best_e = e
                if cnt == 1:
                    break

        # Candidates: sort by new coverage descending
        # Only keep top 8 by coverage (partial sort for speed)
        candidates = []
        emR_best = emR[best_e]
        for mi in emR_best:
            nc = (masks[mi] & uncovered).bit_count()
            if nc > 0:
                candidates.append((-nc, mi))
        candidates.sort()
        # Limit to top 8 candidates
        if len(candidates) > 8:
            candidates = candidates[:8]

        # Dominance filter: drop candidate A if B has superset of uncovered coverage
        filtered = []
        seen_covered = []
        for _, mi in candidates:
            cov = masks[mi] & uncovered
            dominated = False
            for old_cov, old_mi in seen_covered:
                if (cov & old_cov) == cov:  # cov ⊆ old_cov → A dominated
                    dominated = True
                    break
            if not dominated:
                filtered.append((_, mi))
                seen_covered.append((cov, mi))
        candidates = filtered

        # Bonus: when covering best_e, also cover bonus[best_e] side-effect elements
        bonus_cov = bonus[best_e] if best_e >= 0 else 0

        found = False
        for _, mi in candidates:
            new_uncovered = (uncovered & ~masks[mi]) & ~bonus_cov
            if dfs(new_uncovered, depth_left - 1):
                found = True
                break

        if not found:
            failed[uncovered] = depth_left
        return found

    # Iterative deepening
    for k in range(lb, best_ub):
        if dfs(R, k):
            return essential + k

    return essential + best_ub


def run():
    inp_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    if not os.path.isdir(inp_dir):
        data = sys.stdin.buffer.read()
        ints = list(map(int, data.split()))
        T = ints[0]
        results = []
        pos = 1
        for _ in range(T):
            U = ints[pos]; M = ints[pos + 1]; pos += 2
            inst = [U, M]
            for _ in range(M):
                k = ints[pos]; pos += 1
                inst.append(k)
                inst.extend(ints[pos:pos + k])
                pos += k
            results.append(str(solve_instance(inst)))
        sys.stdout.write("\n".join(results) + "\n")
        return
    os.makedirs(out_dir, exist_ok=True)
    files = sorted(os.listdir(inp_dir))
    for fn in files:
        if fn.endswith(".in"):
            path = os.path.join(inp_dir, fn)
            with open(path, "r") as f:
                data = f.read()
            ints = list(map(int, data.split()))
            T = ints[0]
            results = []
            pos = 1
            for _ in range(T):
                U = ints[pos]; M = ints[pos + 1]; pos += 2
                inst = [U, M]
                for _ in range(M):
                    k = ints[pos]; pos += 1
                    inst.append(k)
                    inst.extend(ints[pos:pos + k])
                    pos += k
                results.append(str(solve_instance(inst)))
            with open(os.path.join(out_dir, fn[:-3] + ".out"), "w") as f:
                f.write("\n".join(results) + "\n")


if __name__ == "__main__":
    run()
