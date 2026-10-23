"""Section 2 data vertices and Section 3 inequality normals.

The affine data vector has 3*d band widths followed by q_1,q_2,q_3.
Appending 1 gives 3*d+4 entries. Each normal represents a nonnegative slack.
Each model stores its own dimension; there are no mutable dimension globals.
"""

from itertools import product

from .exact import primitive
from .orders import ranks_from_orders, validate_orders


class DataPolytope:
    """One fixed coordinate-order configuration, in any dimension d >= 2."""

    def __init__(self, orders):
        """Validate the order rows and initialize the fixed coefficient layout."""
        self.orders = validate_orders(orders)
        self.d = len(self.orders)
        if self.d < 2:
            raise ValueError("The facet model is defined here for d >= 2.")
        self.D = 3 * self.d + 4
        self.ranks = ranks_from_orders(self.orders)
        self.one = self.unit(self.D - 1)

    def unit(self, index):
        """Select one entry of the homogeneous data vector."""
        return tuple(int(i == index) for i in range(self.D))

    def add(self, *vectors):
        """Add coefficient rows; an empty sum is the zero row."""
        return tuple(sum(vector[i] for vector in vectors) for i in range(self.D))

    @staticmethod
    def mul(scale, vector):
        """Scale an affine expression, including its constant coefficient."""
        return tuple(scale * value for value in vector)

    def threshold(self, coordinate, rank):
        """Express t_(coordinate+1,rank) as a cumulative sum of band widths."""
        return self.add(*(self.unit(3 * coordinate + j) for j in range(rank)))

    def q(self, point):
        """Select q_(point+1), using zero-based point labels."""
        return self.unit(3 * self.d + point)

    def coefficient_names(self):
        """List the entries in a facet normal, in their exact storage order."""
        return [f"delta_{i}{j}" for i in range(1, self.d + 1) for j in range(1, 4)] + ["q_1", "q_2", "q_3", "constant"]

    def vertices(self, homogeneous=False):
        """Construct all 4**d cell data vectors from Lemma 2.3.

        Each cell puts unit mass into one band in each coordinate. Its last
        three indicators record membership in the prescribed lower orthants.
        The fourth band width is omitted because the four widths sum to one.
        """
        rows = []
        for cell in product(range(1, 5), repeat=self.d):
            row = [int(cell[i] == j) for i in range(self.d) for j in range(1, 4)]
            row += [int(all(cell[i] <= self.ranks[i][p] for i in range(self.d))) for p in range(3)]
            if homogeneous:
                row.append(1)
            rows.append(tuple(row))
        return rows

    def upper_normal(self, omitted, outer):
        """Expand one constituent of the upper three-point minimum."""
        a, b = [p for p in range(3) if p != omitted]
        leak = self.add(*(
            self.add(self.threshold(i, min(row[a], row[b])), self.mul(-1, self.threshold(i, row[omitted])))
            for i, row in enumerate(self.ranks) if row[omitted] == 1
        ))
        return primitive(self.add(
            self.threshold(outer, max(self.ranks[outer][a], self.ranks[outer][b])),
            leak, self.q(omitted), self.mul(-1, self.q(a)), self.mul(-1, self.q(b)),
        ))

    def candidate_normals(self):
        """Return sets (baseline, upper triples, lower triple) from Theorem 3.1.

        Baseline includes nonnegative bands, one-point Frechet bounds, and
        both directions of every pairwise bound. The fixed ranks resolve
        every positive part. All minima are split into individual rows.
        """
        x = [[self.threshold(i, self.ranks[i][p]) for i in range(self.d)] for p in range(3)]
        baseline = []
        for i in range(self.d):
            baseline.extend(self.unit(3 * i + j) for j in range(3))
            baseline.append(self.add(self.one, self.mul(-1, self.threshold(i, 3))))
        for p in range(3):
            baseline.append(self.q(p))
            baseline.append(self.add(self.q(p), self.mul(self.d - 1, self.one), *(self.mul(-1, v) for v in x[p])))
            baseline.extend(self.add(v, self.mul(-1, self.q(p))) for v in x[p])
        for a in range(3):
            for b in range(3):
                if a == b:
                    continue
                distance = self.add(*(
                    self.add(x[a][i], self.mul(-1, x[b][i]))
                    for i in range(self.d) if self.ranks[i][a] > self.ranks[i][b]
                ))
                baseline.append(self.add(distance, self.q(b), self.mul(-1, self.q(a))))
        upper = [self.upper_normal(c, i) for c in range(3) for i in range(self.d)]
        lower = [self.add(
            *(self.q(p) for p in range(3)), self.mul(2 * self.d - 2, self.one),
            *(self.mul(-1, self.threshold(i, j)) for i in range(self.d) for j in (1, 3)),
        )]
        return tuple({primitive(row) for row in family} for family in (baseline, upper, lower))


def vertices(orders):
    """Convenience interface returning unhomogenized Section 2 data vertices."""
    return DataPolytope(orders).vertices()
