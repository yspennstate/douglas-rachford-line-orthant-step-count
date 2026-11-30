"""Exact check of the Douglas-Rachford step counts for a line L = R l and the nonnegative orthant.

The iteration is F(w) = max(x, u) with x = P_L w and u = w - x.
For rational l the projection is rational, so every iterate is computed exactly with Fractions.
The count is the number of updates until the first fixed iterate (0 if w0 is fixed).

Checks:
 (1) positive l, strictly positive starts: every count is at most K = ceil(pi/(2 theta)) - 1,
     theta = arcsin(min l_i / |l|), and a start close to e_j (l_j minimal) needs exactly K steps;
     the same counts for the hyperplane l^perp;
 (2) the cases pi/(2 theta) = 2 and 3 (l = (1,1) and l = (1,1,1,1)), exactly;
 (3) positive l, starts with l.w0 > 0 and some negative entries: every count is at most K + 1,
     and a constructed start needs exactly K + 1;
 (4) mixed-sign l, strictly positive starts: every count is at most ceil(pi/arcsin(mu_*)) - 1,
     mu_* = min(|l_+|, |l_-|) / |l|; the largest count seen is printed beside the bound;
 (5) mixed-sign l: a start in the plane spanned by l_+ and l_- (Proposition 4.4) needs exactly
     ceil(pi/(2 theta_*)) - 1 steps, theta_* = arcsin(mu_*);
 (6) Examples 3.4 and 4.3 of the paper, step by step.
"""
import math
import random
from fractions import Fraction as Fr

random.seed(20261130)


def step(w, l, perp=False):
    ll = sum(c * c for c in l)
    t = sum(a * b for a, b in zip(l, w)) / ll
    x = [t * c for c in l]
    u = [a - b for a, b in zip(w, x)]
    if perp:
        x, u = u, x
    return [max(a, b) for a, b in zip(x, u)]


def count(w, l, perp=False, cap=100000):
    k = 0
    while True:
        w2 = step(w, l, perp)
        if w2 == w:
            return k
        w, k = w2, k + 1
        if k > cap:
            raise RuntimeError("no termination")


def rand_pos(n, scale=50):
    return [Fr(random.randint(1, scale), random.randint(1, scale)) for _ in range(n)]


def K_pos(l):
    norm = math.sqrt(sum(float(c) ** 2 for c in l))
    z = math.pi / (2 * math.asin(float(min(l)) / norm))
    return z, math.ceil(z - 1e-12) - 1


def near_ej(l, eps):
    n = len(l)
    j = min(range(n), key=lambda i: l[i])
    w0 = [eps] * n
    w0[j] = Fr(1)
    return w0


# (1) positive lines and their hyperplanes, strictly positive starts
bad = cases = att = att_n = 0
for trial in range(300):
    n = random.randint(2, 6)
    l = [Fr(random.randint(1, 40)) for _ in range(n)]
    z, K = K_pos(l)
    if abs(z - round(z)) < 1e-6:
        continue
    for perp in (False, True):
        for _ in range(15):
            c = count(rand_pos(n), l, perp)
            cases += 1
            bad += c > K
        c = count(near_ej(l, Fr(1, 10 ** 9)), l, perp)
        cases += 1
        bad += c > K
        att_n += 1
        att += c == K
print("(1) positive lines and hyperplanes: cases", cases, "over K", bad,
      "near-e_j starts attaining K", att, "of", att_n)

# (2) integer cases, exact
for l in ([Fr(1), Fr(1)], [Fr(1)] * 4):
    z, K = K_pos(l)
    worst = 0
    for _ in range(200):
        worst = max(worst, count(rand_pos(len(l)), l))
    c = count(near_ej(l, Fr(1, 10 ** 9)), l)
    print("(2) l =", [int(c_) for c_ in l], "pi/(2 theta) =", round(z, 9), "K =", K,
          "largest random count", worst, "near-e_j count", c)

# (3) positive lines, starts with l.w0 > 0 allowed to have negative entries
bad = cases = att = att_n = 0
for trial in range(200):
    n = random.randint(2, 6)
    l = [Fr(random.randint(1, 40)) for _ in range(n)]
    z, K = K_pos(l)
    if abs(z - round(z)) < 1e-6:
        continue
    for _ in range(15):
        w0 = [Fr(random.randint(-50, 50), random.randint(1, 50)) for _ in range(n)]
        if sum(a * b for a, b in zip(l, w0)) <= 0:
            continue
        c = count(w0, l)
        cases += 1
        bad += c > K + 1
    # constructed start: large entry at j, the rest chosen so that l.w0 is a tiny positive number
    j = min(range(n), key=lambda i: l[i])
    R = Fr(10 ** 6)
    rest = [i for i in range(n) if i != j]
    s = sum(l[i] for i in rest)
    v = -(l[j] * R - Fr(1, 10 ** 6)) / s
    w0 = [v] * n
    w0[j] = R
    c = count(w0, l)
    cases += 1
    bad += c > K + 1
    att_n += 1
    att += c == K + 1
print("(3) positive lines, l.w0 > 0: cases", cases, "over K+1", bad,
      "constructed starts attaining K+1", att, "of", att_n)

# (4) mixed-sign lines, strictly positive starts
bad = cases = 0
ratio_max = 0.0
worst_line = None
for trial in range(300):
    n = random.randint(2, 6)
    l = [Fr(random.choice([-1, 1]) * random.randint(1, 40)) for _ in range(n)]
    if all(c > 0 for c in l) or all(c < 0 for c in l):
        l[0] = -l[0]
    norm = math.sqrt(sum(float(c) ** 2 for c in l))
    lp = math.sqrt(sum(float(c) ** 2 for c in l if c > 0))
    lm = math.sqrt(sum(float(c) ** 2 for c in l if c < 0))
    mus = min(lp, lm) / norm
    z = math.pi / math.asin(mus)
    if abs(z - round(z)) < 1e-6:
        continue
    B = math.ceil(z) - 1
    for _ in range(15):
        c = count(rand_pos(n), l)
        cases += 1
        bad += c > B
        if B > 0 and c / B > ratio_max:
            ratio_max, worst_line = c / B, (c, B, n)
print("(4) mixed-sign lines: cases", cases, "over the bound", bad,
      "largest count/bound", round(ratio_max, 4), "at (count, bound, n) =", worst_line)

# (5) mixed-sign lines: a start in the plane spanned by l_+ and l_- (Proposition 4.4)
cases = att = 0
for trial in range(300):
    n = random.randint(2, 6)
    l = [Fr(random.choice([-1, 0, 1, 1]) * random.randint(1, 40)) for _ in range(n)]
    if not any(c > 0 for c in l) or not any(c < 0 for c in l):
        continue
    a2 = sum(c * c for c in l if c > 0)
    b2 = sum(c * c for c in l if c < 0)
    norm = math.sqrt(float(a2 + b2))
    mus = math.sqrt(float(min(a2, b2))) / norm
    z = math.pi / (2 * math.asin(mus))
    if abs(z - round(z)) < 1e-6:
        continue
    K2 = math.ceil(z) - 1
    eps = Fr(1, 10 ** 9)
    cp, cm = (Fr(1), eps) if b2 <= a2 else (eps, Fr(1))
    w0 = [cp * c if c > 0 else (-cm * c if c < 0 else Fr(1)) for c in l]
    c = count(w0, l)
    cases += 1
    att += c == K2
print("(5) mixed-sign lines, start in span(l_+, l_-): cases", cases, "count equal to ceil(pi/(2 theta_*)) - 1", att)

# (6) the examples of the paper
l = [Fr(2), Fr(1)]
w = [Fr(1, 1000), Fr(1)]
its = [w]
while True:
    w2 = step(w, l)
    if w2 == w:
        break
    w = w2
    its.append(w)
print("(6) Example 3.4: iterates", [[str(a) for a in v] for v in its], "count", len(its) - 1)
l = [Fr(-9), Fr(2), Fr(11)]
w = [Fr(1, 2), Fr(9, 2), Fr(1, 23)]
ts = []
for k in range(6):
    ts.append(sum(a * b for a, b in zip(l, w)))
    w = step(w, l)
print("(6) Example 4.3: l.w_k for k = 0..5 (unnormalised l)", [str(t) for t in ts],
      "count", count([Fr(1, 2), Fr(9, 2), Fr(1, 23)], l))
