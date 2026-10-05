#!/usr/bin/env python3
"""Exact verification of the three-point copula interpolation criterion.

Python 3.10+; standard library only. Run without -O:
    python3 verify_three_point.py
The program reconstructs all 216 coordinate-order patterns, reduces them
under point and coordinate permutations, and enumerates every facet for
all ten representatives using exact double description. It checks the
analytic criterion, the compact configuration table, and the certificate.
Use --write-certificate PATH to write the reconstructed certificate.
"""
# This is the Section 4 computation, independent of the stored facet normals:
# enumerate order configurations -> build vertices -> enumerate facets -> compare.
# facet_certificate.json is read next to this file when present; it is not used
# to generate rays. --write-certificate writes only to the explicitly supplied path.
#
# Index conventions: point labels and coordinates start at 0 in Python.
# Band numbers and ranks start at 1, matching the mathematical grid.
# A normal has 13 entries: nine widths, q_1,q_2,q_3, and the constant entry.
# Its scalar product with (data,1) is the nonnegative slack of the inequality.
from fractions import Fraction as F
from itertools import permutations, product
from math import gcd, lcm
from pathlib import Path
import argparse
import json

# The six orders of three labels and the 64 cells of the four-band trivariate grid.
PERMS = tuple(permutations(range(3)))
CELLS = tuple(product(range(1, 5), repeat=3))

# Identify configurations up to permuting coordinates and relabeling all points together.
# Use the lexicographically smallest sorted image as the canonical representative.
def canonical(rows):
    return min(tuple(sorted(tuple(p[v] for v in row) for row in rows))
               for p in PERMS)

# Partition all 6**3 = 216 labeled order triples into their ten symmetry orbits.
ORBIT = {}
for rows in product(PERMS, repeat=3):
    ORBIT.setdefault(canonical(rows), []).append(rows)
REPS = sorted(ORBIT)


# Return the position matrix R: R[i][p] is the rank of point p in coordinate i.
def ranks_from_orders(orders):
    return [[row.index(p) + 1 for p in range(3)] for row in orders]

# Build the 12-dimensional data-polytope vertices of Lemma 2.3.
# Each cell contributes nine band indicators and three lower-orthant indicators.
# The affine constant is appended later, when forming the cone of valid inequalities.
def vertices(orders):
    R = ranks_from_orders(orders)
    return [[int(cell[i] == j) for i in range(3) for j in range(1, 4)]
            + [int(all(cell[i] <= R[i][p] for i in range(3)))
               for p in range(3)] for cell in CELLS]

# Evaluate a linear form or take the scalar product of two coefficient vectors.
def dot(a,b):return sum(x*y for x,y in zip(a,b))

# Normalize a nonzero integer vector by its positive greatest common divisor.
# Do not reverse its sign: a >= 0 and -a >= 0 define opposite half-spaces.
def primitive(v):
    g=gcd(*v)
    assert g
    return tuple(x//g for x in v)

# Find a row basis by exact rational elimination; its length is the rank of H.
# Store normalized pivot rows so each later elimination subtracts a scalar multiple.
def basis_indices(H):
    pivots=[]; basis=[]; indices=[]
    for k,row in enumerate(H):
        v=list(map(F,row))
        for p,b in zip(pivots,basis):
            c=v[p]
            if c:v=[x-c*y for x,y in zip(v,b)]
        p=next((i for i,x in enumerate(v) if x),None)
        if p is not None:
            c=v[p];v=[x/c for x in v]
            pivots.append(p);basis.append(v);indices.append(k)
    return indices

# Invert a square nonsingular matrix by exact rational Gauss--Jordan elimination.
# Starting with [A | I], reduce the left block to I and return the right block.
def inverse(A):
    n=len(A)
    M=[[F(x) for x in row]+[F(i==j) for j in range(n)] for i,row in enumerate(A)]
    for j in range(n):
        pivot=next(i for i in range(j,n) if M[i][j])
        M[j],M[pivot]=M[pivot],M[j]
        c=M[j][j];M[j]=[x/c for x in M[j]]
        for i in range(n):
            if i!=j and M[i][j]:
                c=M[i][j];M[i]=[x-c*y for x,y in zip(M[i],M[j])]
    return [r[n:] for r in M]

# Enumerate all extreme rays of the cone {a : h dot a >= 0 for every h in H}.
# Here H consists of homogenized data-polytope vertices (vertex, 1), so a ray
# is the coefficient vector of a facet inequality, including its constant.
# Return the sorted primitive normals and the largest intermediate ray count.
def enumerate_rays(H,verbose=False):
    # Start with D independent constraints in ambient dimension D. Their cone is
    # a linear image of the nonnegative orthant; its rays can be found directly.
    D=len(H[0]); initial=basis_indices(H)
    assert len(initial)==D
    remaining=[i for i in range(len(H)) if i not in initial]
    H0=[H[i] for i in initial]
    inv=inverse(H0)
    rays=[]
    # The columns of H0^{-1} satisfy H0 * ray = a unit vector. Clear positive
    # denominators to obtain integer rays without changing their orientation.
    for j in range(D):
        col=[row[j] for row in inv];den=lcm(*(x.denominator for x in col))
        rays.append(primitive([int(x*den) for x in col]))
    # Encode the active constraints of each ray in an integer bit mask.
    # Bit i is set precisely when constraint i holds with equality on that ray.
    masks=[sum(1<<i for i,h in enumerate(H0) if dot(h,r)==0) for r in rays]
    processed=H0[:]
    max_rays=len(rays)
    # Insert the remaining constraints one at a time (the double-description method).
    for step,idx in enumerate(remaining):
        h=H[idx];values=[dot(h,r) for r in rays]
        # Partition the current rays by their value on the new constraint: positive
        # rays survive, negative rays are removed, and zero rays lie on its boundary.
        P=[i for i,x in enumerate(values) if x>0]
        N=[i for i,x in enumerate(values) if x<0]
        Z=[i for i,x in enumerate(values) if x==0]
        # Reserve one new bit for this constraint. Zero rays acquire that active bit;
        # positive rays retain their previous active constraints.
        bit=1<<len(processed)
        new=[(rays[i],masks[i]|bit) for i in Z]+[(rays[i],masks[i]) for i in P]
        for p in P:
            for n in N:
                # A new boundary ray can arise only from adjacent positive/negative rays.
                # At least D-2 shared active constraints are necessary for adjacency.
                common=masks[p]&masks[n]
                if common.bit_count()<D-2:continue
                # The shared active face must contain no third extreme ray. Otherwise this
                # pair is not adjacent and its intersection would not be a new extreme ray.
                if any(j!=p and j!=n and (mask&common)==common for j,mask in enumerate(masks)):
                    continue
                # Take a positive combination of the two rays that cancels the new linear
                # form exactly. The common constraints and the new constraint are active.
                r=primitive([values[p]*x-values[n]*y for x,y in zip(rays[n],rays[p])])
                assert dot(h,r)==0
                new.append((r,common|bit))
        # Primitive normalization makes equal rays identical, so deduplicate them.
        uniq={r:mask for r,mask in new}
        rays=list(uniq);masks=list(uniq.values())
        processed.append(h)
        max_rays=max(max_rays,len(rays))
        if verbose:print(' constraint',D+step+1,'rays',len(rays),'pairs',len(P)*len(N),flush=True)
    # Check every final normal on every vertex. Active rows must have rank D-1:
    # this certifies an extreme ray, hence a facet of the original polytope.
    # Completeness comes from processing all constraints above, not from counts.
    for r,mask in zip(rays,masks):
        assert all(dot(h,r)>=0 for h in H)
        active=[h for h in H if dot(h,r)==0]
        assert len(basis_indices(active))==D-1
    return sorted(rays),max_rays

# Affine expressions use 13 coefficients in the order described above.
# These small helpers operate on coefficients, not on sampled numerical data.
D=13
# Add nonempty lists of coefficient vectors componentwise.
def add(*vs):return tuple(sum(x) for x in zip(*vs))
# Scale an affine coefficient vector.
def mul(c,v):return tuple(c*x for x in v)
# Select entry k of the homogenized data vector.
def unit(k):return tuple(int(i==k) for i in range(D))
# The final data entry is 1, so this vector represents the affine constant 1.
ONE=unit(12)
# t_ij is the sum of the first j band widths in coordinate i; t_i0 = 0.
def threshold(i,j):return add(*[unit(3*i+k) for k in range(j)]) if j else (0,)*D
# The three prescribed values occupy entries 9, 10, and 11.
def q(p):return unit(9+p)

# Linearize all theorem bounds for a fixed order configuration.
# Return primitive baseline normals and primitive additional three-point normals.
def inequalities(orders):
    R=ranks_from_orders(orders)
    x=[[threshold(i,int(R[i][p])) for i in range(3)] for p in range(3)]
    # Start with all four nonnegative band widths in each coordinate.
    basic=[]
    for i in range(3):
        basic += [unit(3*i+j) for j in range(3)]
        basic += [add(ONE,mul(-1,threshold(i,3)))]
    # Add q_p >= 0, the lower Frechet bound, and all coordinate upper bounds.
    for p in range(3):
        basic += [q(p),add(q(p),mul(2,ONE),*[mul(-1,v) for v in x[p]])]
        basic += [add(v,mul(-1,q(p))) for v in x[p]]
    # Each directed pair contributes q_b - q_a + sum_i(x_i^(a)-x_i^(b))_+ >= 0.
    # Comparing ranks resolves every positive part without numerical thresholds.
    for a in range(3):
        for b in range(3):
            if a!=b:
                dist=add(*[add(x[a][i],mul(-1,x[b][i])) if R[i][a]>R[i][b] else (0,)*D for i in range(3)])
                basic += [add(dist,q(b),mul(-1,q(a)))]
    # For each c, split the upper three-point bound into one inequality per outer
    # coordinate. Its leakage term sums contributions where c lies below both a and b.
    triple=[]
    for c in range(3):
        a,b=[p for p in range(3) if p!=c]
        leak=add(*[add(threshold(i,int(min(R[i][a],R[i][b]))),mul(-1,x[c][i])) if min(R[i][a],R[i][b])>R[i][c] else (0,)*D for i in range(3)])
        for i in range(3):
            triple.append(add(threshold(i,int(max(R[i][a],R[i][b]))),leak,q(c),mul(-1,q(a)),mul(-1,q(b))))
    # The final row is the lower sum inequality, with 2*d-2 = 4 in dimension three.
    triple.append(add(q(0),q(1),q(2),mul(4,ONE),*[mul(-1,threshold(i,j)) for i in range(3) for j in [1,3]]))
    # Canonical primitive normals permit exact set comparison, independent of scale.
    return sorted(set(primitive(v) for v in basic)),sorted(set(primitive(v) for v in triple))


# Encode the additional-facet table separately from the general theorem formulas.
# This provides a second check that the compact displayed table is complete.
def table_extras(ix):
    """The nonbaseline facets in Table 2 of the manuscript.

    Indices in this helper are one-based to match the printed table.
    """
    # Use one-based indices in this helper to transcribe the printed table directly.
    def t(i,j): return threshold(i-1,j)
    # d(i) is the middle gap Delta_i = t_i2 - t_i1.
    def d(i): return add(t(i,2),mul(-1,t(i,1)))
    # Encode q_a + q_b - q_c <= rhs as a nonnegative slack.
    def upper(a,b,c,rhs):
        return primitive(add(rhs,q(c-1),mul(-1,q(a-1)),mul(-1,q(b-1))))
    # A displayed min(t_i3,t_j3)+extra stands for two separate linear inequalities.
    def pair(a,b,c,i,j,extra):
        return [upper(a,b,c,add(t(k,3),extra)) for k in (i,j)]
    zero=(0,)*13
    lower=add(q(0),q(1),q(2),mul(4,ONE),
              *[mul(-1,t(i,j)) for i in range(1,4) for j in (1,3)])
    # The dictionary keys match the ten sorted representatives and printed case numbers.
    cases={
        1: [],
        2: pair(2,3,1,1,2,add(d(1),d(2),d(3))),
        3: [],
        4: pair(1,3,2,1,2,d(3)),
        5: pair(2,3,1,1,2,add(d(1),d(2))),
        6: pair(1,3,2,1,2,zero),
        7: pair(2,3,1,1,3,add(d(1),d(2))),
        8: [upper(1,3,2,add(t(2,2),d(3))),
            upper(2,3,1,add(t(3,2),d(1),d(2))),
            upper(1,2,3,t(1,2)), primitive(lower)],
        9: pair(2,3,1,1,2,d(1)),
        10:[upper(1,3,2,add(t(3,2),d(2))),
            upper(2,3,1,add(t(2,2),d(1))),
            upper(1,2,3,add(t(1,2),d(3))), primitive(lower)]
    }
    return set(cases[ix])

# Reconstruct facets for every symmetry type and compare formulas, tables, and counts.
def verify():
    # Each tuple records (orbit size, total facets, baseline facets, additional facets).
    expected_counts=[(6,24,24,0),(18,28,26,2),(18,26,26,0),
                     (18,29,27,2),(18,28,26,2),(18,28,26,2),
                     (36,28,26,2),(36,32,28,4),(36,29,27,2),
                     (12,31,27,4)]
    assert len(REPS)==10 and sum(map(len,ORBIT.values()))==216
    result={'format_version':1,
            'normal_convention':'a dot (delta11,delta12,delta13,delta21,delta22,delta23,delta31,delta32,delta33,q1,q2,q3,1) >= 0',
            'cases':[]}
    for ix,orders in enumerate(REPS,1):
        # Homogenization changes affine inequalities in 12 variables into linear forms
        # on 13 entries. Full row rank verifies that the data polytope is full dimensional.
        H=[v+[1] for v in vertices(orders)]
        assert len(H)==64 and len(set(map(tuple,H)))==64
        assert len(basis_indices(H))==13
        rays,peak=enumerate_rays(H)
        basic,triple=inequalities(orders)
        # Check validity of every theorem row at every vertex (necessity).
        assert all(dot(h,a)>=0 for h in H for a in basic+triple)
        facets=set(rays)
        # Check completeness of the theorem rows against the enumerated facets (sufficiency).
        assert facets <= set(basic)|set(triple)
        additional=facets-set(basic)
        # The displayed additional-facet table must match the entire nonbaseline set.
        assert additional==table_extras(ix)
        counts=(len(ORBIT[orders]),len(facets),
                len(facets & set(basic)),len(additional))
        assert counts==expected_counts[ix-1]
        # Translate Python labels 0,1,2 to printed labels 1,2,3 for the certificate.
        order_strings=[''.join(str(p+1) for p in row) for row in orders]
        result['cases'].append({'case':ix,'coordinate_orders':order_strings,
              'ranks':ranks_from_orders(orders),'orbit_size':counts[0],
              'facet_count':counts[1],'baseline_facet_count':counts[2],
              'additional_facet_count':counts[3],
              'peak_intermediate_rays':peak,'normals':rays})
        print(f"Case {ix:2}: {'/'.join(order_strings)}; orbit {counts[0]:2}; "
              f"facets {counts[1]:2} = {counts[2]:2} baseline + {counts[3]} triple")
    return result

# Run exact verification, compare the stored certificate if present, and optionally
# export a newly reconstructed one. Assertions must stay enabled.
def main():
    if not __debug__:
        raise SystemExit('Run without -O: verification uses assertions.')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate',type=Path)
    args=parser.parse_args()
    result=verify()
    # JSON normalization changes tuples to lists; compare normalized objects.
    normalized=json.loads(json.dumps(result))
    certificate=Path(__file__).with_name('facet_certificate.json')
    if certificate.exists():
        assert json.loads(certificate.read_text())==normalized, 'certificate mismatch'
        print('Stored certificate agrees with complete exact enumeration.')
    # Certificate writing is opt-in; a normal verification run does not alter files.
    if args.write_certificate:
        args.write_certificate.write_text(json.dumps(result,indent=2)+'\n')
    print('PASS: all 216 configurations satisfy the stated complete criterion.')

if __name__=='__main__':
    main()
