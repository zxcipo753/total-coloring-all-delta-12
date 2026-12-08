#!/usr/bin/env python3
"""Scalar certificate for Total colouring by palette bins. No external packages."""
from decimal import Decimal, localcontext
from fractions import Fraction as F
from functools import lru_cache
from math import factorial

@lru_cache(maxsize=None)
def interval(name, x):
    """Enclose a monotone elementary function at a rational input, at 64 digits."""
    with localcontext() as ctx:
        ctx.prec = 64
        near = Decimal(x.numerator) / Decimal(x.denominator)
        lower = getattr(near.next_minus(), name)().next_minus()
        upper = getattr(near.next_plus(), name)().next_plus()
    return F(lower), F(upper)

def poisson_tail_hi(x, j):
    if j == 0:
        return F(1)
    return 1 - interval("exp", -x)[0]*sum(x**i/factorial(i) for i in range(j))

def erased_hi(k):
    # For Pois(1), (j+1-k)/(j+1) * P(j) = (j+1-k)*P(j+1).
    # Sum j>=k, or equivalently E[(N-k)_+] with N~Pois(1).
    e_lo, e_hi = interval("exp", F(-1))
    tail_k = poisson_tail_hi(F(1), k)
    tail_next_lo = 1-e_hi*sum(F(1,factorial(i)) for i in range(k+1))
    assert e_lo > 0 and tail_next_lo > 0
    return tail_k-k*tail_next_lo


def check_xor_clique(m):
    """Check the actual vertex/edge colours, including retained edges, in dimension m."""
    n = 1 << m
    odd = m % 2
    digits = (m - 3*odd)//2
    low_bits = 2*digits
    low_mask = (1 << low_bits) - 1

    def linear_map(x):
        low = x & low_mask
        value = low >> 2  # the off-diagonal of the nilpotent block
        for j in range(digits):
            digit = (low >> (2*j)) & 3
            value ^= (0, 2, 3, 1)[digit] << (2*j)
        high = x >> low_bits
        if odd:
            doubled = (high << 1) ^ (11 if high & 4 else 0)
            value |= doubled << low_bits
        return value

    image = [linear_map(x) for x in range(n)]
    vertex = [x ^ image[x] for x in range(n)]
    assert len(set(image)) == len(set(vertex)) == n
    core = [x for x in range(n) if ((x & low_mask) >> 2) == 0]
    core_set = set(core)
    changed = {}

    def key(x, y):
        return (x, y) if x < y else (y, x)

    seen = set(core)
    for x in range(n):
        if x in seen:
            continue
        cycle = []
        y = x
        while y not in seen:
            cycle.append(y)
            seen.add(y)
            y = image[y]
        assert y == x and len(cycle) % 2 == 0
        for j, y in enumerate(cycle):
            changed[key(y, image[y])] = 0 if j % 2 == 0 else n

    if not odd:
        assert core == [0, 1, 2, 3]
        changed.update({(0, 2): n, (1, 2): 2, (2, 3): 0, (1, 3): n})
    else:
        size = len(core)
        assert size in (8, 32) and set(vertex[x] for x in core) == core_set
        names = {2*i % (size+1): vertex[x] for i, x in enumerate(core)}
        missing, = set(range(size+1)) - names.keys()
        names[missing] = n
        for i, x in enumerate(core):
            for j in range(i):
                changed[key(x, core[j])] = names[(i+j) % (size+1)]

    incident = [{vertex[x]} for x in range(n)]
    retained_changes = set()
    for x in range(n):
        for y in range(x+1, n):
            old = x ^ y
            new = changed.get((x, y), old)
            assert 0 <= new <= n and new not in incident[x] and new not in incident[y]
            incident[x].add(new)
            incident[y].add(new)
            if new != old and old not in (vertex[x], vertex[y]):
                retained_changes.add((x, y))
    assert all(len(colours) == n for colours in incident)
    assert all(x in core_set and y in core_set for x,y in retained_changes)
    if not odd:
        assert retained_changes == {(0, 2)}


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled.")
    eps, a, tau, b, B = map(F, ("0.000006", ".78", ".40", ".009", ".10"))
    p, z = F(".48"), F("1e-13")
    step = z*z
    assert (1/step).denominator == (z/step).denominator == 1
    K = eps/(1-a)
    outsider = a+eps/a
    t_ext = 1-a+K
    ext = t_ext+K/t_ext
    assert eps+a*K == K
    assert 2*a-1 > tau and 1-3*eps/(2*tau) > a and a-K > F(1,2)
    assert eps/a < 1 and t_ext < ext < 2*t_ext and outsider < 1
    theta = K/b**2
    x = F(".025")
    missing = (1-theta)/2-(1+theta/2)*x
    pilot = eps*missing*p*p*interval("exp",-3*p)[0]
    deficit = (1-theta)*eps*x
    alpha, eta = F("9.8e-8"), F("1.17e-8")
    assert theta < F(".337") and missing > 0
    assert min(pilot,deficit) > F("9.90e-8")
    assert (1-poisson_tail_hi(F(1),10))*min(pilot,deficit) > alpha
    e = interval("exp",F(1))[1]
    assert 1-p > F(1,2)
    A = 1+2*(1+interval("ln",1/z)[1])
    mu = F("1.01")*K*A
    u = e*mu/(B-b)
    power = (B-b)/b
    assert mu < F(".00174") and u < F(".052")
    assert 0 < u < 1 and power*interval("ln",1/u)[0] > 1
    powered_hi = interval("exp",power*interval("ln",u)[1])[1]
    guard = F("1.01")*A*powered_hi/b
    assert guard < F("7e-10")
    loss = erased_hi(10)
    assert loss < F("1.095e-8")
    assert z+4*step/z+guard+loss < eta
    assert 1-5*F(1,20)>0
    # Repair charges for equal colours, common heads, and weighted light columns.
    C, J, C_head = 1024, 2, 8
    beta = 2*e/C
    assert beta < F(1,2) and 2*e/C_head < 1
    repair_charge = 4*eta/alpha + 2*beta**J/b
    assert repair_charge < F(".484") < F(1,2)
    rho = F("1.02")*eta*K/alpha
    light = 2*C*rho + b*(2*J+2)
    fcol, fhead = F(".941"), F(".000083")
    assert outsider+B+light < fcol
    assert F("1.01")*K+2*C_head*rho < fhead
    # Dense permutation factors, including the 16 strata of sparse degrees.
    R,Q = F("1.6"),F(25)
    row_allow, col_allow = F(".007"),F(".002")
    g = R**2*Q*K
    base = 1/(1-g-col_allow)
    excess = base*Q*R*K
    sigma = R*(base**2+(Q+base)*excess)
    mean_row = R*(row_allow+sigma*K+Q*K)
    assert sigma >= base >= 1
    assert row_allow+sigma*ext+excess < 1-1/R
    assert g+col_allow+fcol+mean_row < 1-1/Q
    k, dense_cap, mesh = 10,8,16
    strata = [(0,dense_cap)]+[(j,k-1-j) for j in range(k-dense_cap,k)]
    assert strata == [(0,8)]+[(j,9-j) for j in range(2,10)]
    profile = F(0)
    for i in range(mesh):
        ylo,yhi = F(i,mesh),F(i+1,mesh)
        v = R*base*(1-ylo+Q*R*fhead)
        weights = [v**s/factorial(s) for _,s in strata]
        assert max(weights) < 2
        bound = sum(poisson_tail_hi(yhi,j)*w for (j,_),w in zip(strata,weights))
        profile = max(profile,bound)
    assert profile < F(".001139")
    assert 2*(1-F(9,10**6))**(-9) < F("2.002")
    row_hit = F("2.002")*(base*profile+2*excess)
    col_hit = F("1.001")*R*(1+eps/a)*profile
    assert row_hit < F(".00668") < row_allow
    assert col_hit < F(".00183") < col_allow
    for initial in range(k+3):
        sparse_max = min(k,initial+1)
        dense_max = min(dense_cap,max(0,k-1-initial))
        assert sparse_max+dense_max <= k
    assert k+2 == 12 and 11 == k+1 and 93-(k+2) == 81
    assert min(8,max(0,9-5)) == 4 and min(8,max(0,9-9)) == 0
    # The same repair inequality cannot be certified with a provisional cap of nine.
    e_lo,e_hi = interval("exp",F(-1))
    tail9_lo = 1 - e_hi*sum(F(1,factorial(i)) for i in range(9))
    loss9_lo = tail9_lo - 9*poisson_tail_hi(F(1),10)
    assert loss9_lo > F("1.1e-7") and 4*loss9_lo/alpha > F(1,2)
    for dimension in range(2,10):
        check_xor_clique(dimension)
    print("XOR repairs: all vertex and incident-edge checks passed in dimensions 2 through 9.")
    print("Provisional list floor > 9.90e-8; repaired list floor > 9.8e-8.")
    print("Light-column guard loss < 7e-10; priority erasure probability < 1.095e-8 (limiting bounds).")
    print("Residual coefficient < 1.17e-8; limiting normalized repair charge < 0.484.")
    print("Dense forbidden-column fraction < 0.941; head-selected mean < 0.000083.")
    print("Sixteen-stratum maximum < 0.001139; dense hit charges < 0.00668 and 0.00183.")
    print("PASS: scalar certificate inequalities (incoming cap 10, offset 12) and finite XOR checks (d=2..9) verified.")

if __name__ == "__main__":
    main()
