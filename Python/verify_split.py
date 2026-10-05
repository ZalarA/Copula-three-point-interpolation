#!/usr/bin/env python3
"""Reconstruct all projection inequalities and check exact Farkas identities.
No optimization solver or third-party packages are used by this verifier.
"""
# Purpose: verify the exact projection argument in Lemma 5.1, Steps 4--6.
# Run: python3 verify_split.py (Python 3.10+, standard library, without -O).
# Input: split_certificate.json next to this file; output: six case reports and PASS.
# The verifier reconstructs the system and all projected inequalities, then checks
# saved nonnegative rational identities. It does not search for their multipliers.
#
# Row convention: each tuple r represents the affine expression r dot data >= 0.
# The 40 entries have this fixed layout (Python indices, with slice ends excluded):
#    0:3   first three band widths of u
#    3:6   first three band widths of v
#    6:9   first three band widths of the selected remaining column s
#    9:33  four band totals for each of the six orders, in PERMS order
#   33:36  prescribed values q_1, q_2, q_3
#      36  constant entry, evaluated at 1
#   37:40  merged-coordinate unknowns z_1, z_2, z_3
# Thus r[:D] encodes h_k and r[D:] is b_k in the proof's row h_k + b_k dot z >= 0.
# All point labels use 0,1,2 in code and 1,2,3 in the paper.
#
# Aggregated columns store sums of four band widths, not individual coordinates.
# Their total mass is the number of represented coordinates, so the encoding
# covers every dimension in the induction without a dimension-dependent array.
from itertools import permutations, combinations, product
from math import gcd
from fractions import Fraction
from pathlib import Path
import json

# Compute determinants of the small square matrices used in cofactor null vectors.
# Only sizes 1, 2, and 3 occur, and all operations remain exact integers.
def det(A):
 if len(A)==1:return A[0][0]
 if len(A)==2:return A[0][0]*A[1][1]-A[0][1]*A[1][0]
 return sum((-1)**j*A[0][j]*det([r[:j]+r[j+1:] for r in A[1:]]) for j in range(len(A)))

# Enumerate all minimal positive dependencies among distinct nonzero z-coefficient
# vectors. In R^3 their supports have size 2, 3, or 4 (Step 3 of the proof).
# Each output is (indices of the chosen types, primitive positive multipliers).
def circuits(types):
 out=[]
 for k in (2,3,4):
  for inds in combinations(range(len(types)),k):
   # Place the selected coefficient vectors in the columns of a 3-by-k matrix.
   A=[[types[j][i] for j in inds] for i in range(3)]
   # Choose k-1 rows and form the alternating cofactors. A nonzero cofactor
   # proves rank at least k-1; the full-matrix cancellation check below proves
   # rank at most k-1. Together these checks give a one-dimensional nullspace.
   for rowids in combinations(range(3),k-1):
    B=[A[i] for i in rowids]
    v=[(-1)**j*det([r[:j]+r[j+1:] for r in B]) for j in range(k)]
    # Every multiplier must be nonzero and have the same sign. This rules out
    # smaller supports and dependencies that cannot use nonnegative weights.
    if not all(v):continue
    if not(all(x>0 for x in v) or all(x<0 for x in v)):continue
    # Check the proposed null vector against ALL three rows, including any row
    # omitted from the cofactor calculation.
    if any(sum(x*y for x,y in zip(row,v)) for row in A):continue
    # Orient the weights positively and divide by their common factor.
    # Stop after the first successful row choice to record this circuit only once.
    g=gcd(*v)*(1 if v[0]>0 else -1);v=tuple(x//g for x in v)
    out.append((inds,v));break
 return out

# Eliminate z by enumerating every positive-circuit combination of input rows.
# Return the set of primitive inequalities in the retained data and the circuit count.
def project(rows,D):
 groups={}
 # Different inequalities can share the same z coefficients but have different
 # retained parts. Keep every retained part in its coefficient-type group.
 for r in rows:groups.setdefault(r[D:],[]).append(r[:D])
 # Rows with zero z coefficients already constrain only the original data and
 # must be retained directly; they are not part of the nonzero circuit search.
 base=set(groups.pop((0,0,0),[]));types=sorted(groups)
 cs=circuits(types)
 for inds,coeff in cs:
  # Choose one actual input row from each type in this circuit. All choices are
  # needed: selecting only one representative per type would omit inequalities.
  for rs in product(*(groups[types[i]] for i in inds)):
   # The circuit multipliers cancel z. Add the retained coefficients, remove
   # positive scale factors, and discard tautological zero expressions.
   v=tuple(sum(c*r[j] for c,r in zip(coeff,rs)) for j in range(D));g=gcd(*v)
   if g:base.add(tuple(x//g for x in v))
 return base,len(cs)

# D retained affine entries, Z eliminated entries, and L coefficients per full row.
D=37;Z=3;L=D+Z

# Select one entry of the full 40-entry affine data vector.
def unit(i):return tuple(int(i==j) for j in range(L))
# Add full coefficient rows; an empty sum gives the all-zero row.
def add(*vs):return tuple(sum(v[i] for v in vs) for i in range(L))
# Scale a coefficient row by the integer k.
def mul(k,v):return tuple(k*x for x in v)
# Constants and prescribed copula values are represented by unit coefficient rows.
ONE=unit(D-1)
Q=[unit(33+p) for p in range(3)]
PERMS=list(permutations(range(3)))

# Create an ordered coordinate or an aggregate of equally ordered coordinates.
# Return coefficient rows for its four widths, total mass, and three thresholds.
# The flag anchor means this is an actual individual coordinate: it can supply
# a one-coordinate upper bound. An aggregate supplies sums, not such bounds.
def coordinate(order,offset,aggregate=False):
 widths=[unit(offset+j) for j in range(4 if aggregate else 3)]
 # An individual coordinate has total mass 1 and only three free widths.
 # An aggregate keeps all four totals free, including the sum of final bands.
 if not aggregate:widths.append(add(ONE,mul(-1,add(*widths))))
 mass=add(*widths)
 # The threshold for point p is the cumulative width up to p's position in
 # the order. For an aggregate it is the sum of those thresholds over the group.
 thresholds=[add(*widths[:order.index(p)+1]) for p in range(3)]
 return {'order':order,'widths':widths,'mass':mass,'x':thresholds,'anchor':not aggregate}

# Encode the unknown merged coordinate, whose order is imposed as z_1 <= z_2 <= z_3.
# Nonnegative widths give 0 <= z_1 <= z_2 <= z_3 <= 1 as four linear inequalities.
def zcoordinate():
 x=[unit(D+p) for p in range(3)]
 return {'order':(0,1,2),'widths':[x[0],add(x[1],mul(-1,x[0])),add(x[2],mul(-1,x[1])),add(ONE,mul(-1,x[2]))],'mass':ONE,'x':x,'anchor':True}

# Construct grid and interpolation slacks for a list of coordinate objects.
# With three_point=True these are the six theorem families (R1--R6 or H1--H6).
# The selected upper bounds use only individual coordinates (anchor=True).
# With three_point=False keep the local one-point and pairwise bounds C1--C2.
def family(coords,three_point=True):
 rows=[]
 # Include nonnegativity of every individual band and every aggregated band total.
 for obj in coords:rows.extend(obj['widths'])
 # R1/H1: q_p >= 0. R2/H2: q_p - 1 + sum(mass - threshold_p) >= 0.
 # Aggregate masses account for the number of represented coordinates, so this
 # is exactly the usual lower Frechet bound with its dimension constant.
 for p in range(3):
  rows.append(Q[p])
  rows.append(add(Q[p],mul(-1,ONE),*(add(obj['mass'],mul(-1,obj['x'][p])) for obj in coords)))
  # R3/H3: retain q_p <= threshold_p only for individual coordinate columns.
  # Bounds for aggregated groups are not mistaken for individual-coordinate bounds.
  for obj in coords:
   if obj['anchor']:rows.append(add(obj['x'][p],mul(-1,Q[p])))
 # R4/H4: directed pairwise bounds. Only columns placing a above b contribute
 # to the positive-part sum, which the fixed orders resolve exactly.
 for a in range(3):
  for b in range(3):
   if a==b:continue
   rows.append(add(Q[b],mul(-1,Q[a]),*(add(obj['x'][a],mul(-1,obj['x'][b])) for obj in coords if obj['order'].index(a)>obj['order'].index(b))))
 # The local bivariate problem needs only C1--C2. Deduplicate the rows and
 # stop here instead of adding redundant bivariate three-point inequalities.
 if not three_point:return set(rows)
 # R5/H5: for each omitted point k, compute the leakage once and combine it
 # with each retained individual-coordinate upper bound.
 for k in range(3):
  a,b=[p for p in range(3) if p!=k]
  # The leakage in one ordered column is (min(x_a,x_b)-x_k)_+.
  # Choose the smaller of a,b by its rank; include its difference only if positive.
  leaks=[]
  for obj in coords:
   ab=min((a,b),key=obj['order'].index)
   if obj['order'].index(ab)>obj['order'].index(k):leaks.append(add(obj['x'][ab],mul(-1,obj['x'][k])))
  # Splitting the outer minimum yields a separate row for each retained anchor.
  # Aggregates contribute to leakage but never to this outer minimum.
  for obj in coords:
   if obj['anchor']:
    ab=max((a,b),key=obj['order'].index)
    rows.append(add(obj['x'][ab],*leaks,Q[k],mul(-1,Q[a]),mul(-1,Q[b])))
 # R6/H6: sum(q) - 2 + sum(2*mass - lowest threshold - highest threshold) >= 0.
 # For n individual coordinates this is sum(q) + 2*n-2 - sum(lowest+highest) >= 0.
 rows.append(add(*Q,mul(-2,ONE),*(add(mul(2,obj['mass']),mul(-1,obj['x'][obj['order'][0]]),mul(-1,obj['x'][obj['order'][2]])) for obj in coords)))
 return set(rows)

# Build one selected simultaneous system and the original hypothesis rows.
# u and v have order 123; s has the supplied order. The remaining coordinates
# are represented by six aggregate groups as in Step 5 of the proof.
# Return full 40-entry conclusion rows and 37-entry hypothesis rows.
def build(order):
 u=coordinate((0,1,2),0);v=coordinate((0,1,2),3);s=coordinate(order,6)
 aggregates=[coordinate(o,9+4*j,True) for j,o in enumerate(PERMS)]
 # The reduced system retains z and s as upper-bound anchors. Step 1 of the
 # proof justifies using the most restrictive remaining column; the full set
 # of coordinate bounds is recovered by that argument, outside this verifier.
 base=family([zcoordinate(),s]+aggregates)
 # Only (C1)--(C2): local one-point and directed pairwise bounds.
 local=family([u,v],three_point=False)
 # family() uses Q for prescribed values. In the local bivariate system these
 # values are z, so move their coefficients from the Q slots to the z slots.
 converted=[]
 for row in local:
  row=list(row)
  for p in range(3):row[D+p]=row[33+p];row[33+p]=0
  converted.append(tuple(row))
 # The hypotheses retain u,v,s as anchors and all aggregated sum contributions.
 # Their z entries vanish, so drop them before storing the hypothesis normals.
 return base|set(converted),{r[:D] for r in family([u,v,s]+aggregates)}


# Reconstruct each of the six systems and check all 536 identities per system.
# This verifies 3,216 exact implications from the original hypotheses.
def verify():
    certificate=json.loads(Path(__file__).with_name('split_certificate.json').read_text())
    assert len(certificate['cases'])==6
    for ix,(order,record) in enumerate(zip(PERMS,certificate['cases']),1):
        assert list(order)==record['order']
        rows,candidates=build(order)
        projected,nc=project(rows,D)
        # Certificate indices refer to this sorted list; its order is part of the format.
        cand=sorted(candidates)
        assert [list(r) for r in cand]==record['candidates']
        # These are reproducibility checks against the counts in Lemma 5.1:
        # 67 hypotheses, 80 input rows, 14 nonzero types, 47 circuits, 536 projections.
        assert len(cand)==67 and len(rows)==80
        assert len({r[D:] for r in rows}-{(0,0,0)})==14
        assert nc==47 and len(projected)==536
        assert len(projected)==len(record['certificates'])
        assert nc==record['circuits']
        # Compare the entire reconstructed projected set with the stored normal list.
        # Matching only the number of certificates would not ensure coverage.
        assert [list(r) for r in sorted(projected)]==[c['normal'] for c in record['certificates']]
        # Each combination entry is [hypothesis index, numerator, denominator].
        # Require nonnegative rational weights and verify the sum in all 37 entries,
        # including the constant. This is the coefficient identity in Farkas' lemma.
        for entry in record['certificates']:
            v=[Fraction(0)]*D
            for k,num,den in entry['combination']:
                assert isinstance(k,int) and 0<=k<len(cand)
                assert num>=0 and den>0
                factor=Fraction(num,den)
                v=[a+factor*b for a,b in zip(v,cand[k])]
            assert v==entry['normal']
        print(f'Split type {ix}/6: all {len(projected)} projection inequalities certified.',flush=True)
    print('PASS: universal same-order coordinate-splitting certificate.')

# Do not disable assertions: they are the exact mathematical checks.
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O.')
    verify()
