import sys


def _reduce(raw_masks, U):
    bc = int.bit_count
    bl = int.bit_length
    full = (1 << U) - 1
    forced = 0

    uniq = set()
    union = 0
    for m in raw_masks:
        nm = m & full
        if nm:
            uniq.add(nm)
            union |= nm
    if union != full:
        return None, 0, 0, None

    masks = sorted(uniq, key=bc, reverse=True)
    if masks[0] == full:
        return [], 0, 1, None

    # Initial dominated-subset elimination (keep maximal masks only)
    kept = []
    ka = kept.append
    for m in masks:
        for km in kept:
            if (m & km) == m:
                break
        else:
            ka(m)
    masks = kept

    while full:
        # Build per-element covering-subset bitmask by scanning set bits only
        elem_cov = [0] * U
        for si, m in enumerate(masks):
            sb = 1 << si
            r = m
            while r:
                lsb = r & -r
                elem_cov[bl(lsb) - 1] |= sb
                r ^= lsb

        # Batched forced-subset elimination (elements covered by 1 subset)
        fmask = 0
        r = full
        while r:
            lsb = r & -r
            r ^= lsb
            if fmask & lsb:
                continue
            ec = elem_cov[bl(lsb) - 1]
            cnt = bc(ec)
            if cnt == 0:
                return None, 0, 0, None
            if cnt == 1:
                fm = masks[bl(ec) - 1]
                forced += 1
                fmask |= fm
                full &= ~fm

        if fmask:
            if not full:
                return [], 0, forced, None
            uniq = set()
            union = 0
            for m in masks:
                nm = m & full
                if nm:
                    uniq.add(nm)
                    union |= nm
            if union != full:
                return None, 0, 0, None
            masks = sorted(uniq, key=bc, reverse=True)
            kept = []
            ka = kept.append
            for m in masks:
                for km in kept:
                    if (m & km) == m:
                        break
                else:
                    ka(m)
            masks = kept
            continue

        # Dominated-element elimination: if cover(e1) <= cover(e2), drop e2
        act = []
        aa = act.append
        r = full
        while r:
            lsb = r & -r
            ec = elem_cov[bl(lsb) - 1]
            aa((bc(ec), lsb, ec))
            r ^= lsb
        act.sort()
        na = len(act)
        drop = 0
        for i in range(na):
            _, li, ci = act[i]
            if drop & li:
                continue
            for j in range(i + 1, na):
                _, lj, cj = act[j]
                if not (drop & lj) and (ci & cj) == ci:
                    drop |= lj

        if drop:
            full &= ~drop
            uniq = set()
            for m in masks:
                nm = m & full
                if nm:
                    uniq.add(nm)
            masks = sorted(uniq, key=bc, reverse=True)
            kept = []
            ka = kept.append
            for m in masks:
                for km in kept:
                    if (m & km) == m:
                        break
                else:
                    ka(m)
            masks = kept
            continue

        # Fixed point reached; reuse elem_cov when no elements were removed
        k = bc(full)
        if k == U:
            return masks, k, forced, elem_cov
        break

    if not full:
        return [], 0, forced, None

    # Compact remaining active element bits to 0..k-1
    bits = []
    ba = bits.append
    r = full
    while r:
        lsb = r & -r
        ba(lsb)
        r ^= lsb
    k = len(bits)
    new_masks = []
    nma = new_masks.append
    for m in masks:
        nm = 0
        for idx, b in enumerate(bits):
            if m & b:
                nm |= 1 << idx
        if nm:
            nma(nm)
    new_masks.sort(key=bc, reverse=True)
    return new_masks, k, forced, None


def _greedy_ub(masks, full_mask, n_sets):
    bc = int.bit_count
    rem = full_mask
    chosen = []
    ca = chosen.append
    while rem:
        best_m = 0
        best_g = 0
        for m in masks:
            g = bc(m & rem)
            if g > best_g:
                best_g = g
                best_m = m
        if best_g == 0:
            return n_sets + 1
        ca(best_m)
        rem &= ~best_m

    # Bitmask redundancy pruning (reverse order: latest/smallest gains first)
    once = 0
    twice = 0
    for m in chosen:
        twice |= once & m
        once |= m
    pos = len(chosen) - 1
    while pos >= 0:
        if (chosen[pos] & ~twice) == 0:
            chosen.pop(pos)
            once = 0
            twice = 0
            for m in chosen:
                twice |= once & m
                once |= m
        pos -= 1
    return len(chosen)


def solve_case(U, raw_masks):
    bc = int.bit_count
    bl = int.bit_length
    full = (1 << U) - 1

    union = 0
    for m in raw_masks:
        union |= m
    if union != full:
        return -1

    masks, k, forced, elem_cov = _reduce(raw_masks, U)
    if masks is None:
        return -1
    if k == 0:
        return forced

    full_mask = (1 << k) - 1
    if masks[0] == full_mask:
        return forced + 1

    n_sets = len(masks)
    max_sz = bc(masks[0])
    lb = (k + max_sz - 1) // max_sz

    if elem_cov is None:
        elem_cov = [0] * k
        for si, m in enumerate(masks):
            sb = 1 << si
            r = m
            while r:
                lsb = r & -r
                elem_cov[bl(lsb) - 1] |= sb
                r ^= lsb

    # Zero-matrix greedy packing lower bound (O(k) bit ops)
    plb = 0
    ae = full_mask
    used = 0
    while ae:
        lsb = ae & -ae
        ec = elem_cov[bl(lsb) - 1]
        if not (ec & used):
            plb += 1
            used |= ec
        ae ^= lsb
    if plb > lb:
        lb = plb

    ub = _greedy_ub(masks, full_mask, n_sets)
    if lb >= ub:
        return forced + ub

    inv_masks = [~m for m in masks]
    all_sets = [(masks[i], inv_masks[i], 1 << i) for i in range(n_sets)]
    gbits_buf = [0] * (max_sz + 1)
    zero_g = [0] * (max_sz + 1)
    inf_cnt = n_sets + 1

    def search(rem, avail_mask, budget, active):
        rem_cnt = bc(rem)
        if rem_cnt == 0:
            return True
        if budget == 0:
            return False

        # Fixpoint loop: top-b gain bound, tight min-gain elimination, batched forcing
        while True:
            if budget == 1:
                for m, _, _ in active:
                    if (m & rem) == rem:
                        return True
                return False

            gbits_buf[:] = zero_g
            max_g = 0
            cov_union = 0
            for m, _, sbit in active:
                ov = m & rem
                if ov:
                    g = bc(ov)
                    if g == rem_cnt:
                        return True
                    gbits_buf[g] |= sbit
                    cov_union |= ov
                    if g > max_g:
                        max_g = g

            if cov_union != rem:
                return False

            # Sum the top `budget` gains from bitmask buckets; find the budget-th largest gain g_b
            left = budget
            top_sum = 0
            g = max_g
            g_b = 0
            while left > 0 and g > 0:
                gb = gbits_buf[g]
                if gb:
                    c = bc(gb)
                    if c < left:
                        top_sum += c * g
                        left -= c
                    else:
                        top_sum += left * g
                        g_b = g
                        left = 0
                        break
                g -= 1

            # Fewer than `budget` subsets with gain > 0 cover all of `rem`
            if left > 0:
                return True
            if top_sum < rem_cnt:
                return False

            # Tight minimum-gain subset elimination:
            # Any subset s with gain(s) < rem_cnt - (top_sum - g_b) cannot appear
            # in any cover of size <= budget using `active`.
            min_g = rem_cnt - (top_sum - g_b)
            if min_g < 1:
                min_g = 1
            new_mask = 0
            for gg in range(min_g, max_g + 1):
                new_mask |= gbits_buf[gg]
            if new_mask != avail_mask:
                avail_mask = new_mask
                active = [it for it in active if it[2] & new_mask]

            # Dynamic MRV (rarest uncovered element) + batched degree-1 forced moves
            min_e = -1
            min_cnt = inf_cnt
            forced_bits = 0
            r = rem
            while r:
                lsb = r & -r
                r ^= lsb
                if not (rem & lsb):
                    continue
                e = bl(lsb) - 1
                cm = elem_cov[e] & avail_mask
                cnt = bc(cm)
                if cnt == 0:
                    return False
                if cnt == 1:
                    if not (forced_bits & cm):
                        forced_bits |= cm
                        rem &= inv_masks[bl(cm) - 1]
                        budget -= 1
                        if budget < 0:
                            return False
                        if not rem:
                            return True
                    min_cnt = 1
                elif cnt < min_cnt:
                    min_cnt = cnt
                    min_e = e

            if forced_bits:
                if budget == 0:
                    return False
                rem_cnt = bc(rem)
                avail_mask &= ~forced_bits
                active = [it for it in active if it[2] & avail_mask]
            else:
                break

        # Exact 2-subset leaf check without recursion
        if budget == 2:
            cm = elem_cov[min_e] & avail_mask
            while cm:
                lsb = cm & -cm
                si = bl(lsb) - 1
                cm ^= lsb
                nr = rem & inv_masks[si]
                av2 = avail_mask & ~lsb
                c2 = elem_cov[bl(nr & -nr) - 1] & av2
                while c2:
                    lsb2 = c2 & -c2
                    if (masks[bl(lsb2) - 1] & nr) == nr:
                        return True
                    c2 ^= lsb2
                avail_mask &= ~lsb
            return False

        # Branch on rarest element; emit covering subsets in decreasing gain order from gbits_buf
        cm = elem_cov[min_e] & avail_mask
        cands = []
        ca = cands.append
        for gg in range(max_g, min_g - 1, -1):
            c = cm & gbits_buf[gg]
            while c:
                lsb = c & -c
                ca(lsb)
                c ^= lsb

        b1 = budget - 1
        cur_active = active
        cur_mask = avail_mask
        for sbit in cands:
            cur_mask ^= sbit
            next_active = [it for it in cur_active if it[2] != sbit]
            if search(rem & inv_masks[bl(sbit) - 1], cur_mask, b1, next_active):
                return True
            cur_active = next_active
        return False

    full_avail = (1 << n_sets) - 1
    for limit in range(lb, ub):
        if search(full_mask, full_avail, limit, all_sets):
            return forced + limit
    return forced + ub


def main():
    data = sys.stdin.buffer.read().split()
    if not data:
        return
    nums = list(map(int, data))
    T = nums[0]
    pos = 1
    out = []
    oa = out.append
    for _ in range(T):
        U = nums[pos]
        M = nums[pos + 1]
        pos += 2
        masks = []
        ma = masks.append
        for _ in range(M):
            k = nums[pos]
            pos += 1
            m = 0
            end = pos + k
            while pos < end:
                m |= 1 << nums[pos]
                pos += 1
            if m:
                ma(m)
        oa(str(solve_case(U, masks)))
    sys.stdout.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
