"""Exact symbolic and numerical examples accompanying the revised manuscript."""

from fractions import Fraction as F
import json

from . import projection as v
from .exact import check
from .io import DATA
from .criterion import satisfies_criterion
from .orders import canonical, PERMS, order_strings
from .polytope import DataPolytope

def negative(x):
    """Negate a full projection row."""
    return v.mul(-1,x)
# Form the coefficient row of the affine expression x - y.
def difference(x,y):
    """Subtract two full projection rows."""
    return v.add(x,negative(y))

# Express (min(x_a,x_b)-x_c)_+ using the object's fixed coordinate order.
# Return a full-length zero row when c is not below both a and b.
def leakage(obj,a,b,c):
    """Encode (min(x_a,x_b)-x_c)_+ after fixing the coordinate order."""
    order=obj['order'];low=min((a,b),key=order.index)
    return difference(obj['x'][low],obj['x'][c]) if order.index(low)>order.index(c) else (0,)*v.L


# Verify the two-row and four-row cancellations symbolically for each order of s.
def check_cancellations():
    """Verify the two-row and four-row symbolic cancellation examples."""
    records=json.loads((DATA / 'projection_certificates.json').read_text())['cases']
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
            check(reduced in rows and local in rows, "Symbolic projection example failed.")
            projected=v.add(reduced,local)
            check(projected[v.D:]==(0,0,0), "Symbolic projection example failed.")
            check(projected[:v.D] in hyp and projected[:v.D] in saved, "Symbolic projection example failed.")
        # Four-row example: one reduced upper three-point row, two local upper bounds,
        # and one local lower bound. The following rows cancel all three z variables.
        leak=v.add(*(leakage(o,1,2,0) for o in [s]+rest))
        r0=v.add(v.Q[0],negative(v.Q[1]),negative(v.Q[2]),z['x'][2],z['x'][1],negative(z['x'][0]),leak)
        r1=difference(u['x'][1],z['x'][1])
        r2=difference(w['x'][2],z['x'][2])
        r3=v.add(z['x'][0],v.ONE,negative(u['x'][0]),negative(w['x'][0]))
        check(all(r in rows for r in [r0,r1,r2,r3]), "Symbolic projection example failed.")
        # Check the precise coefficient pattern, not only that its total vanishes.
        check([r[v.D:] for r in [r0,r1,r2,r3]]==[(-1,1,1),(0,-1,0),(0,0,-1),(1,0,0)], "Symbolic projection example failed.")
        projected=v.add(r0,r1,r2,r3)
        # Express the projected row as an original upper three-point slack h plus
        # the two nonnegative band widths g1 and g2 of the second merged column.
        h=v.add(v.Q[0],negative(v.Q[1]),negative(v.Q[2]),w['x'][2],
                difference(u['x'][1],u['x'][0]),difference(w['x'][1],w['x'][0]),leak)
        g1=difference(w['x'][2],w['x'][1]);g2=difference(v.ONE,w['x'][2])
        # Each summand must be among the retained hypotheses/grid rows. The identity
        # then proves the projected inequality from those hypotheses exactly.
        check(all(r[:v.D] in hyp for r in (h,g1,g2)), "Symbolic projection example failed.")
        check(projected==v.add(h,g1,g2), "Symbolic projection example failed.")
        check(projected[v.D:]==(0,0,0) and projected[:v.D] in saved, "Symbolic projection example failed.")
        print('PASS: two-row and four-row cancellations, s order', ''.join(str(p+1) for p in order))


def check_numeric():
    """Verify original, reduced, and local data in the product-copula example."""
    u = list(map(F, ['.2', '.5', '.8']))
    w = list(map(F, ['.3', '.6', '.9']))
    s = list(map(F, ['.4', '.7', '.85']))
    y = list(map(F, ['.9', '.6', '.4']))
    z = [u[p] * w[p] for p in range(3)]
    q = [z[p] * s[p] * y[p] for p in range(3)]
    check(z == list(map(F, ['.06', '.30', '.72'])), 'Wrong merged thresholds.')
    check(q == list(map(F, ['.0216', '.126', '.2448'])), 'Wrong product values.')
    for coordinates, values in (([u, w, s, y], q), ([z, s, y], q), ([u, w], z)):
        check(satisfies_criterion(coordinates, values), 'The numerical example violates the criterion.')
    print('PASS: original, reduced, and local numerical interpolation criteria.')
    return {'z': list(map(str, z)), 'q': list(map(str, q))}


def canonical_worked_example():
    """Return every stage of the worked relabeling example, in paper notation."""
    rows = ((0, 1, 2), (0, 2, 1))
    p = (1, 2, 0)  # 1 -> 2, 2 -> 3, 3 -> 1 in manuscript notation.
    relabeled = tuple(tuple(p[v] for v in row) for row in rows)
    check(relabeled == ((1, 2, 0), (1, 0, 2)), 'Wrong relabeling.')
    choices = [tuple(sorted(tuple(p[v] for v in row) for row in rows)) for p in PERMS]
    check(canonical(rows) == rows, 'Wrong canonical representative.')
    return {
        'input_rows': order_strings(rows),
        'after_relabeling': order_strings(relabeled),
        'after_sorting_whole_rows': order_strings(sorted(relabeled)),
        'all_six_sorted_choices': [order_strings(choice) for choice in choices],
        'canonical_representative': order_strings(canonical(rows)),
    }


def check_trivariate_implication():
    """Verify the baseline implication discussed in Section 5, retained Case 1."""
    model = DataPolytope(((0, 1, 2), (0, 2, 1), (1, 0, 2)))
    baseline, upper, _ = model.candidate_normals()
    # Add q_2-q_1 <= Delta_1+t_23-t_21 and q_3 <= t_22.
    gap = model.add(model.threshold(0, 2), model.mul(-1, model.threshold(0, 1)))
    pair = model.add(model.q(0), model.mul(-1, model.q(1)), gap, model.threshold(1, 3), model.mul(-1, model.threshold(1, 1)))
    onepoint = model.add(model.threshold(1, 2), model.mul(-1, model.q(2)))
    check(pair in baseline and onepoint in baseline, 'The example uses a non-baseline row.')
    check(model.add(pair, onepoint) in upper, 'The example does not yield an upper constituent.')
    print('PASS: the Section 5 baseline implication.')


def verify_examples():
    """Run the symmetry, symbolic cancellation, and numerical worked examples."""
    canonical_worked_example()
    check_cancellations()
    check_numeric()
    check_trivariate_implication()
    print('PASS: all worked examples.')
