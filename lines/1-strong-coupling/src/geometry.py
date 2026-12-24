"""Exact combinatorics: find two disjoint systems of parallel lines F (gauge fixed) and D (decimated)
in Z^4, both 2-periodic, such that every plaquette contains exactly one F link and one D link,
and check every incidence used in the proof on an 8^4 torus (interaction range 2, so no wrap artefacts)."""
import itertools, json, os
d = 4
PAIRS = [(i, j) for i in range(d) for j in range(i + 1, d)]


def solve():
    """f[i][x mod 2 without x_i] in {0,1}: is the i-line through x in the system?  Backtracking."""
    var = {}
    for i in range(d):
        for c in itertools.product((0, 1), repeat=3):
            var[(i, c)] = len(var)
    drop = lambda x, i: tuple(x[k] for k in range(d) if k != i)
    cons = set()
    for x in itertools.product((0, 1), repeat=d):
        for i, j in PAIRS:
            xi = list(x); xi[i] ^= 1
            xj = list(x); xj[j] ^= 1
            cons.add(tuple(sorted((var[(i, drop(x, i))], var[(i, drop(xj, i))],
                                   var[(j, drop(x, j))], var[(j, drop(xi, j))]))))
    n, sols, val = len(var), [], [None] * len(var)

    def ok():
        for c in cons:
            v = [val[k] for k in c]
            s = sum(k for k in v if k)
            if s > 1 or (None not in v and s != 1):
                return False
        return True

    def rec(k):
        if k == n:
            sols.append(tuple(val)); return
        for b in (0, 1):
            val[k] = b
            if ok(): rec(k + 1)
        val[k] = None
    rec(0)
    inv = {v: k for k, v in var.items()}
    return [frozenset(inv[k] for k in range(n) if s[k]) for s in sols]


def check(F, D, L=8):
    drop = lambda x, i: tuple(x[k] % 2 for k in range(d) if k != i)
    inn = lambda S, x, i: (i, drop(x, i)) in S
    sh = lambda x, i, s=1: tuple((x[k] + s * (k == i)) % L for k in range(d))
    # representatives of one period cell suffice (everything is 2-periodic)
    cell = list(itertools.product((0, 1), repeat=d))

    def plaqs(l):
        x, i = l
        for j in range(d):
            if j != i:
                for b in (x, sh(x, j, -1)):
                    yield ((b, i), (sh(b, i), j), (sh(b, j), i), (b, j))
    typ = lambda l: 'F' if inn(F, *l) else 'D' if inn(D, *l) else 'K'
    rep = {}
    for x in cell:
        # F-lines: every site on exactly one line, so F is a disjoint union of straight lines
        rep.setdefault('F_lines_per_site', set()).add(sum(inn(F, x, i) for i in range(d)))
        for i in range(d):
            l = (x, i)
            ps = list(plaqs(l))
            for p in ps:
                assert sorted(map(typ, p)) == ['D', 'F', 'K', 'K'], p
            if typ(l) == 'D':
                ks = [q for p in ps for q in p if typ(q) == 'K']
                rep.setdefault('kept_links_seen_by_D', set()).add((len(ks), len(set(ks))))
            if typ(l) == 'K':
                ds = [q for p in ps for q in p if typ(q) == 'D']
                rep.setdefault('D_links_seen_by_K', set()).add((len(ds), len(set(ds))))
                pairs, same, rng = 0, 0, 0
                mid = lambda m: [2 * m[0][k] + (k == m[1]) for k in range(d)]
                for q in ds:
                    for p in plaqs(q):
                        for m in p:
                            if typ(m) == 'K' and m != l:
                                pairs += 1; same += l in p
                                a, b = mid(l), mid(m)
                                dd = [min((a[k] - b[k]) % (2 * L), (b[k] - a[k]) % (2 * L)) for k in range(d)]
                                rng = max(rng, max(dd) / 2)
                rep.setdefault('K_pairs(total,same plaquette)', set()).add((pairs, same))
                rep.setdefault('max_coordinate_displacement', set()).add(rng)
    return {k: sorted(v) for k, v in rep.items()}


def main():
    sols = solve()
    F = sols[0]
    Ds = [S for S in sols if not S & F]
    D = Ds[0]
    out = dict(number_of_line_systems=len(sols), disjoint_partners_of_F=len(Ds),
               F=sorted(map(str, F)), D=sorted(map(str, D)), incidences=check(F, D))
    json.dump(out, open(os.path.join(os.path.dirname(__file__), '../results/geometry.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))
    return out


if __name__ == '__main__':
    main()
