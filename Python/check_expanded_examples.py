#!/usr/bin/env python3
"""Check the expanded note's cancellations and numerical example exactly."""
# Purpose: check the worked examples following Lemma 5.1 against the actual
# coefficient rows used by verify_split.py, and check the numerical merging example.
# Run: python3 check_expanded_examples.py (Python 3.10+, without -O).
# Input: split_certificate.json next to this program; output: exact-check PASS lines.
# The imported verifier supplies the row layout and the six coordinate orders.
# Here w denotes the manuscript's second merged column v, because v is the module alias.
from fractions import Fraction as F
from pathlib import Path
from itertools import permutations
import json
import verify_split as v


# Negate an entire affine coefficient row, including its constant and z entries.
def negative(x): return v.mul(-1,x)
# Form the coefficient row of the affine expression x - y.
def difference(x,y): return v.add(x,negative(y))

# Express (min(x_a,x_b)-x_c)_+ using the object's fixed coordinate order.
# Return a full-length zero row when c is not below both a and b.
def leakage(obj,a,b,c):
    order=obj['order'];low=min((a,b),key=order.index)
    return difference(obj['x'][low],obj['x'][c]) if order.index(low)>order.index(c) else (0,)*v.L


# Verify the two-row and four-row cancellations symbolically for each order of s.
def check_cancellations():
    records=json.loads(Path(__file__).with_name('split_certificate.json').read_text())['cases']
    for order,record in zip(v.PERMS,records):
        rows,hyp=v.build(order)
        # Keep the certified projected normals for membership checks after cancellation.
        saved={tuple(e['normal']) for e in record['certificates']}
        u=v.coordinate((0,1,2),0);w=v.coordinate((0,1,2),3)
        s=v.coordinate(order,6);z=v.zcoordinate()
        # Use the same six groups of aggregated band totals as the general proof.
        rest=[v.coordinate(o,9+4*j,True) for j,o in enumerate(v.PERMS)]
        # Two-row example: add a reduced lower Frechet bound to the local lower
        # Frechet bound. Their z_p coefficients cancel, leaving an original hypothesis.
        for p in range(3):
            reduced=v.add(v.Q[p],negative(v.ONE),
                          difference(v.ONE,z['x'][p]),difference(v.ONE,s['x'][p]),
                          *(difference(o['mass'],o['x'][p]) for o in rest))
            local=v.add(z['x'][p],v.ONE,negative(u['x'][p]),negative(w['x'][p]))
            # First check that these are actual rows of the selected simultaneous system;
            # then check that their sum has no z coefficients and is certified.
            assert reduced in rows and local in rows
            projected=v.add(reduced,local)
            assert projected[v.D:]==(0,0,0)
            assert projected[:v.D] in hyp and projected[:v.D] in saved
        # Four-row example: one reduced upper three-point row, two local upper bounds,
        # and one local lower bound. The following rows cancel all three z variables.
        leak=v.add(*(leakage(o,1,2,0) for o in [s]+rest))
        r0=v.add(v.Q[0],negative(v.Q[1]),negative(v.Q[2]),z['x'][2],z['x'][1],negative(z['x'][0]),leak)
        r1=difference(u['x'][1],z['x'][1])
        r2=difference(w['x'][2],z['x'][2])
        r3=v.add(z['x'][0],v.ONE,negative(u['x'][0]),negative(w['x'][0]))
        assert all(r in rows for r in [r0,r1,r2,r3])
        # Check the precise coefficient pattern, not only that its total vanishes.
        assert [r[v.D:] for r in [r0,r1,r2,r3]]==[(-1,1,1),(0,-1,0),(0,0,-1),(1,0,0)]
        projected=v.add(r0,r1,r2,r3)
        # Express the projected row as an original upper three-point slack h plus
        # the two nonnegative band widths g1 and g2 of the second merged column.
        h=v.add(v.Q[0],negative(v.Q[1]),negative(v.Q[2]),w['x'][2],
                difference(u['x'][1],u['x'][0]),difference(w['x'][1],w['x'][0]),leak)
        g1=difference(w['x'][2],w['x'][1]);g2=difference(v.ONE,w['x'][2])
        # Each summand must be among the retained hypotheses/grid rows. The identity
        # then proves the projected inequality from those hypotheses exactly.
        assert all(r[:v.D] in hyp for r in (h,g1,g2))
        assert projected==v.add(h,g1,g2)
        assert projected[v.D:]==(0,0,0) and projected[:v.D] in saved
        print('PASS: two-row and four-row cancellations, s order', ''.join(str(p+1) for p in order))


# Check the product-copula example using rational arithmetic, without rounding.
def check_numeric():
    # Complete standard three-point inequalities, all coordinates retained.
    # Check the complete criterion for the supplied coordinate columns and values:
    # one-point bounds, directed pairwise bounds, and all three-point constituents.
    def all_bounds(coords,q):
        n=len(coords)
        # Check q_p >= 0, the lower Frechet bound, and every coordinate upper bound.
        for p in range(3):
            assert 0<=q[p]
            assert q[p]>=sum(c[p] for c in coords)-n+1
            assert all(q[p]<=c[p] for c in coords)
        # Check both directions for every pair of prescribed points.
        for a,b in permutations(range(3),2):
            assert q[a]-q[b]<=sum(max(F(0),c[a]-c[b]) for c in coords)
        # Split each upper three-point bound over every coordinate; retain all of them.
        for c in range(3):
            a,b=[p for p in range(3) if p!=c]
            leak=sum(max(F(0),min(t[a],t[b])-t[c]) for t in coords)
            assert all(q[a]+q[b]-q[c]<=max(t[a],t[b])+leak for t in coords)
        # Check the lower bound for the sum of all three prescribed values.
        assert sum(q)>=sum(min(t)+max(t) for t in coords)-2*(n-1)
    # Decimal strings become exact fractions (for example, ".2" becomes 1/5).
    # Passing binary floating-point values instead would change these exact inputs.
    u=list(map(F,['.2','.5','.8']));w=list(map(F,['.3','.6','.9']))
    s=list(map(F,['.4','.7','.85']));y=list(map(F,['.9','.6','.4']))
    # The bivariate product copula gives the merged thresholds z_p = u_p*w_p.
    # The four-dimensional product copula gives q_p = z_p*s_p*y_p.
    z=[u[p]*w[p] for p in range(3)]
    q=[z[p]*s[p]*y[p] for p in range(3)]
    assert q==list(map(F,['.0216','.126','.2448']))
    assert z==list(map(F,['.06','.30','.72']))
    # Check all three problems: original four-dimensional, reduced three-dimensional,
    # and local bivariate. The same ordered triple z must work in the last two.
    all_bounds([u,w,s,y],q);all_bounds([z,s,y],q);all_bounds([u,w],z)
    print('PASS: all original, reduced, and local inequalities in the numerical example.')


# Run both symbolic and numerical checks, with assertions enabled.
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O.')
    check_cancellations();check_numeric()
