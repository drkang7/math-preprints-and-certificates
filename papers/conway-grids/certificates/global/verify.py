"""Rebuild and verify the 107-grid certificate with the Python standard library."""

import json
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path


def choose_two(n):
    return n * (n - 1) // 2


def crossing_weight(degrees):
    edges = sum(degrees) // 2
    disjoint = choose_two(edges) - sum(choose_two(d) for d in degrees)
    low = sum(max(0, 2-d) * (12-2*d) for d in degrees)
    return 4 * (disjoint - 5*edges + 35) + low


def local_records():
    """List degree sequences and multiplicities of endpoint degree pairs."""
    records = set()
    for ascending in combinations_with_replacement((0, 1, 2, 3, 4, 6), 7):
        if sum(ascending) % 2:
            continue
        degrees = tuple(reversed(ascending))
        if any(sum(degrees[:k]) > k*(k-1) + sum(min(k, x) for x in degrees[k:])
               for k in range(1, 8)):
            continue

        def complete(i, remaining, pairs):
            if i == 7:
                records.add((ascending, tuple(sorted(pairs.items()))))
                return
            available = [j for j in range(i+1, 7) if remaining[j]]
            for neighbours in combinations(available, remaining[i]):
                residual = list(remaining)
                residual[i] = 0
                updated = pairs.copy()
                for j in neighbours:
                    residual[j] -= 1
                    updated[degrees[j], degrees[i]] += 1
                if all(residual[j] <= 5-i for j in range(i+1, 7)):
                    complete(i+1, residual, updated)

        complete(0, degrees, Counter())
    return sorted(records)


class System:
    def __init__(self):
        self.rows = []
        self.columns = 0

    def variable(self):
        index = self.columns
        self.columns += 1
        return index

    def row(self, sense, rhs, terms=()):
        index = len(self.rows)
        self.rows.append((sense, rhs, {}))
        for col, value in terms:
            self.add(index, col, value)
        return index

    def add(self, row, col, value):
        if value:
            terms = self.rows[row][2]
            terms[col] = terms.get(col, 0) + value
            if not terms[col]:
                del terms[col]


def build(keep_histograms=False):
    sys = System()
    points = local_records()
    # Initially set g=108 and R=0; replace these by 108+t and R below.
    npoints = sys.row('=', 99)
    deficit = sys.row('=', 117)
    red_points = sys.row('=', 0)
    ngrids = sys.row('=', 108)
    red_grids = sys.row('=', 0)
    double_red = sys.row('=', 0)
    directional_budget = sys.row('<=', 3276)
    crossing_budget = sys.row('<=', 3276)
    red_partner_budget = sys.row('<=', 0)
    positive_degrees=(1,2,3,4,6)
    partner_budgets={d:sys.row('<=',0) for d in positive_degrees}
    side_budgets={d:sys.row('<=',0) for d in positive_degrees}
    sum_squares=sys.row('<=',99*108)
    point_columns=[]
    grid_columns=[]

    kinds = sorted({pair for degrees, profile in points for pair, count in profile})
    number = {pair: sys.row('=', 0) for pair in kinds}
    total_degree = {pair: sys.row('=', 0) for pair in kinds}
    bounds = {}
    for pair in kinds:
        possible = [sum(degrees)//2 for degrees, profile in points if dict(profile).get(pair)]
        bounds[pair] = min(possible), max(possible)

    for degrees, profile in points:
        x = sys.variable()
        point_columns.append((degrees,profile,x))
        edges = sum(degrees)//2
        red = degrees.count(6)
        weight = crossing_weight(degrees)
        for row, value in ((npoints, 1), (deficit, 11-edges), (red_points, red),
                           (directional_budget, weight), (crossing_budget, weight),
                           (double_red, -choose_two(red))):
            sys.add(row, x, value)
        sys.add(sum_squares,x,edges*edges)
        for d in positive_degrees:
            freq=degrees.count(d)
            sys.add(partner_budgets[d],x,-(48-d)*freq)
            sys.add(side_budgets[d],x,-min(2,d)*(12-2*d)*freq)
        for pair, multiplicity in profile:
            sys.add(number[pair], x, -multiplicity)
            sys.add(total_degree[pair], x, -edges*multiplicity)

    triples = list(combinations_with_replacement((1, 2, 3, 4, 6), 3))
    grid_types = 0
    for index, row_degrees in enumerate(triples):
        row_count = Counter(row_degrees)
        for column_degrees in triples[:index+1]:
            column_count = Counter(column_degrees)
            if any(tuple(sorted((r, s))) not in number
                   for r, s in product(row_count, column_count)):
                continue
            grid_types += 1
            y = sys.variable()
            a, b = row_count[6], column_count[6]
            sys.add(ngrids, y, 1)
            sys.add(red_grids, y, a+b)
            sys.add(double_red, y, a*b)
            load = a*(sum(row_degrees)-6) + b*(sum(column_degrees)-6)
            sys.add(red_partner_budget, y, load)
            grid_sum=sys.row('<=',0,[(y,-99)])
            for d in positive_degrees:
                load=row_count[d]*(sum(row_degrees)-d)+column_count[d]*(sum(column_degrees)-d)
                sys.add(partner_budgets[d],y,3*load)

            cells = {}
            for r, s in product(row_count, column_count):
                h, v, e = (sys.variable() for _ in range(3))
                cells[r,s] = h, v, e
                pair = tuple(sorted((r,s)))
                size = row_count[r]*column_count[s]
                sys.add(number[pair], y, size)
                sys.add(total_degree[pair], e, size)
                sys.add(grid_sum,e,size)
                lo, hi = bounds[pair]
                sys.row('<=', 0, ((e, -1), (y, lo)))
                sys.row('<=', 0, ((e, 1), (y, -hi)))
                a0 = r+s-1
                sys.row('<=', 0, ((h, 1), (e, -1), (y, a0)))
                sys.row('<=', 0, ((v, 1), (e, -1), (y, a0)))
                sys.row('<=', 0, ((h, -1), (v, -1), (e, 1), (y, -a0)))
                for col, value in ((h, 2*size), (v, 2*size),
                                   (e, -2*size), (y, 2*size*a0)):
                    sys.add(directional_budget, col, value)

            for r, s in product(row_count, column_count):
                size = row_count[r]*column_count[s]
                vertical = [(cells[r,k][1], count-int(k==s))
                            for k, count in column_count.items()]
                horizontal = [(cells[k,s][0], count-int(k==r))
                              for k, count in row_count.items()]
                for degree, terms in ((s, vertical), (r, horizontal)):
                    sys.row('<=', 0, terms+[(y, -(12-2*degree))])
                    for col, value in terms:
                        sys.add(side_budgets[degree], col, size*value)
                    if degree <= 2:
                        sys.add(directional_budget, y, size*(12-2*degree))
                        for col, value in terms:
                            sys.add(directional_budget, col, -size*value)
            grid_columns.append((row_degrees,column_degrees,y,cells))

    shares=[] if keep_histograms else None
    distribute_degrees(sys,point_columns,grid_columns,shares)
    red = sys.variable()
    t = sys.variable()
    for row, value in ((deficit, 9), (ngrids, -1),
                       (directional_budget, 252), (crossing_budget, 252),(sum_squares,-99)):
        sys.add(row, t, value)
    for row, value in ((red_points, -3), (red_grids, -6), (red_partner_budget, -42)):
        sys.add(row, red, value)
    if keep_histograms:
        return sys, point_columns, grid_columns, shares
    return sys, len(points), grid_types


def distribute_degrees(sys,point_columns,grid_columns,shares=None):
    """Put each occurrence of a root edge in its actual point-degree class."""
    by_point={}
    allowed=defaultdict(set)
    for degrees,profile,x in point_columns:
        edge_count=sum(degrees)//2
        red_count=degrees.count(6)
        for pair,multiplicity in profile:
            record=pair,edge_count,red_count
            if record not in by_point:
                by_point[record]=sys.row('=',0)
            sys.add(by_point[record],x,-multiplicity)
            allowed[pair].add((edge_count,red_count))

    for rows,columns,y,cells in grid_columns:
        for (r,s),(h,v,point_total) in cells.items():
            pair=tuple(sorted((r,s)))
            size=rows.count(r)*columns.count(s)
            leftover_rows=list(rows)
            leftover_rows.remove(r)
            leftover_columns=list(columns)
            leftover_columns.remove(s)
            h_limit=12-2*max(leftover_rows)
            v_limit=12-2*max(leftover_columns)
            mass=sys.row('=',0,[(y,-1)])
            point_sum=sys.row('=',0,[(point_total,-1)])
            h_upper=sys.row('<=',0,[(h,1)])
            v_upper=sys.row('<=',0,[(v,1)])
            h_lower=sys.row('<=',0,[(h,-1)])
            v_lower=sys.row('<=',0,[(v,-1)])
            for edge_count,red_count in sorted(allowed[pair]):
                others=edge_count-r-s+1
                if not 0<=others<=h_limit+v_limit or red_count < int(r==6)+int(s==6):
                    continue
                # The share is the number of occurrences divided by the
                # number of indistinguishable cells per grid of this type.
                share=sys.variable()
                if shares is not None:
                    shares.append((share,y,r,s,edge_count,red_count,size))
                sys.add(by_point[pair,edge_count,red_count],share,size)
                sys.add(mass,share,1)
                sys.add(point_sum,share,edge_count)
                sys.add(h_upper,share,-min(others,h_limit))
                sys.add(v_upper,share,-min(others,v_limit))
                sys.add(h_lower,share,max(0,others-v_limit))
                sys.add(v_lower,share,max(0,others-h_limit))


def verify():
    data = json.loads(Path(__file__).with_name('certificate.json').read_text(encoding='ascii'))
    sys, point_types, grid_types = build()
    assert len(sys.rows) == data['rows'] and sys.columns == data['columns']
    columns = [0]*sys.columns
    combined_rhs = 0
    used = set()
    for i, multiplier in data['terms']:
        assert type(i) is int and 0 <= i < len(sys.rows) and i not in used
        assert type(multiplier) is int
        used.add(i)
        sense, rhs, terms = sys.rows[i]
        assert sense == '=' or multiplier >= 0
        combined_rhs += multiplier*rhs
        for j, value in terms.items():
            columns[j] += multiplier*value

    # Add -c times x_j <= 3000 for each negative column coefficient c.
    # The paper proves this bound for every count and incidence variable.
    correction = sum(-c for c in columns if c < 0)
    assert data['upper_bound'] == 3000 and correction == data['correction']
    corrected_rhs = combined_rhs + 3000*correction
    assert corrected_rhs == data['score'] < 0
    return {'point_types': point_types, 'grid_types': grid_types, 'rows': len(sys.rows),
            'columns': sys.columns, 'nonzero_row_multipliers': len(used),
            'correction_sum': correction, 'corrected_rhs': corrected_rhs,
            'grid_upper_bound': 107, 'percolating_nonedges_lower_bound': 4158-18*107}


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O so that the assertions are enabled.')
    print(json.dumps(verify(), sort_keys=True))
