"""Independent interval verification on the full parity parameter spans."""
from decimal import Decimal
import gzip
import json
from itertools import zip_longest
from pathlib import Path
from runpy import run_path

from flint import arb, arb_poly


HERE = Path(__file__).resolve().parent
point = run_path(str(HERE/'verify.py'))
Moments = point['Moments']
PI = point['PI']
ZERO = point['ZERO']
trial = point['trial']
linear = point['linear']
laplacian = point['laplacian']
comparison_count = point['comparison_count']
second_anchor = point['second_anchor']
enclosure = point['enclosure']
validate_trial = point['validate_trial']
outward = point['outward']
interval = point['interval']

PHASES = {
    (4, 'buckling'): (('4', '4.86810', 'even'), ('4.86810', '4.86815', 'down'),
                      ('4.86815', '6.5', 'odd')),
    (6, 'buckling'): (('3', '3.55160', 'even'), ('3.55160', '3.55170', 'down'),
                      ('3.55170', '5.98750', 'odd'), ('5.98750', '5.98800', 'up'),
                      ('5.98800', '6.5', 'even')),
    (6, 'compressed'): (('3.5', '4.50870', 'even'), ('4.50870', '4.50880', 'down'),
                        ('4.50880', '6.93450', 'odd'), ('6.93450', '6.93500', 'up'),
                        ('6.93500', '8', 'even')),
}


def box(left, right):
    low, high = arb(left), arb(right)
    return low.union(high)


def derivative_xx(value):
    return [p.derivative().derivative() for p in value]


def laplace_series(modes, beta):
    zero = [ZERO]*len(modes[0])
    return [linear(laplacian(p, beta), derivative_xx(q), 1)
            for p, q in zip(modes+[zero], [zero]+modes)]


def form_series(left, right, inner):
    output = [arb(0) for _ in range(len(left)+len(right)-1)]
    if left is right:
        for i, p in enumerate(left):
            for j in range(i, len(right)):
                output[i+j] += (1 if i == j else 2)*inner(p, right[j])
    else:
        for i, p in enumerate(left):
            for j, q in enumerate(right):
                output[i+j] += inner(p, q)
    return arb_poly(output)


def residual_coefficients(weights, modes, length):
    """Multiply a scalar polynomial and a vector polynomial in beta offset."""
    output = [[ZERO]*length for _ in range(len(weights)+len(modes)-1)]
    for i, weight in enumerate(weights):
        for j, mode in enumerate(modes):
            output[i+j] = linear(output[i+j], mode, weight)
    return output


def add_series(left, right, sign, length):
    return [linear(p, q, sign) for p, q in zip_longest(left, right, fillvalue=[ZERO]*length)]


class LocalTrial:
    def __init__(self, moments, record):
        self.beta = 1/arb(record['a'])**2
        self.record = record
        self.moments = moments
        def expand(vector):
            return trial(vector, record['nx'], record['ny'], record['parity'], moments.f)

        function = expand(record['vector'])
        self.u = [function]
        if 'support' in record:
            support = record['support']
            assert len(support['vector']) == len(record['vector'])
            offset = 1/arb(support['a'])**2-self.beta
            assert not offset.contains(0)
            slope = [(1/offset)*(p-q) for p, q in zip(expand(support['vector']), function)]
            self.u.append(slope)
        self.dx = [derivative_xx(p) for p in self.u]
        self.du = laplace_series(self.u, self.beta)
        inner = moments.inner
        self.bending = form_series(self.du, self.du, inner)
        self.gradient = -form_series(self.du, self.u, inner)
        self.buckling = record['problem'] == 'buckling'
        self.numerator = self.bending if self.buckling else self.bending - 9*self.gradient
        self.mass = self.gradient if self.buckling else form_series(self.u, self.u, inner)
        self.residual_norms = None

    def norm_coefficients(self):
        if self.residual_norms is not None:
            return self.residual_norms
        modes = laplace_series(self.du, self.beta)
        length = len(self.u[0])
        if self.buckling:
            first = residual_coefficients(self.gradient.coeffs(), modes, length)
            second = residual_coefficients(self.bending.coeffs(), self.du, length)
            total = add_series(first, second, 1, length)
        else:
            compressed = [linear(p, q, 9) for p, q in zip(modes, self.du+[[ZERO]*length])]
            first = residual_coefficients(self.mass.coeffs(), compressed, length)
            second = residual_coefficients(self.numerator.coeffs(), self.u, length)
            total = add_series(first, second, -1, length)
        self.residual_norms = arb_poly([self.moments.inner(p, p).abs_upper().sqrt().upper() for p in total])
        return self.residual_norms

    def verify(self, left, right, check_slope, row, sector):
        beta = 1/box(left, right)**2
        t = beta-self.beta
        value = self.numerator(t)
        mass = self.mass(t)
        if not mass > 0:
            return None
        mu = value/mass
        t_right = 1/arb(right)**2-self.beta
        right_face = self.numerator(t_right)/self.mass(t_right)
        if not (mu > 0 and right_face.is_finite() and right_face > 0):
            return None
        a = arb(right)
        parity, problem = self.record['parity'], self.record['problem']
        if not self.buckling and comparison_count(a, parity, 'buckling', arb(9)) != 0:
            return None
        rho = second_anchor(a, parity, problem, right_face)
        if rho is None or not rho > mu:
            return None
        residual_norm = self.norm_coefficients()(t.abs_upper()) / mass
        eta = 4/(PI*PI) if self.buckling else arb(1)
        s2 = eta*residual_norm**2/mass
        temp = s2/(rho-mu)
        interval(row, sector+'_rho', rho)
        interval(row, sector+'_mu', mu)
        row[sector+'_separation_lo'] = outward(rho-mu)
        row[sector+'_E_hi'] = outward(temp, True)
        if not check_slope:
            return temp, None
        # The trial has denominator norm 1 after division by sqrt(mass).
        high = s2/(rho-mu)**2
        norm_diff_squared = high + high**2
        form_diff = rho*high + mu*high**2
        if self.buckling:
            bend_diff, grad_diff, factor = form_diff, norm_diff_squared, mu.upper()
        else:
            bend_diff = 2*form_diff + 81*norm_diff_squared
            grad_diff = (bend_diff*norm_diff_squared).sqrt()
            factor = arb(9)
        bend_norm = (self.bending(t)/mass).sqrt()
        grad_norm = (self.gradient(t)/mass).sqrt()
        bend_err = 4*bend_diff.sqrt()*(2*bend_norm + bend_diff.sqrt())
        grad_err = 2*factor*grad_diff.sqrt()*(2*grad_norm + grad_diff.sqrt())
        rayleigh_err = 2*temp if self.buckling else arb(0)
        radius = (bend_err+grad_err+rayleigh_err).upper()
        inner = self.moments.inner
        bend_slope = -4*beta*form_series(self.du, self.dx, inner)(t)/mass
        grad_slope = 2*beta*form_series(self.dx, self.u, inner)(t)/mass
        slope = bend_slope - (mu if self.buckling else 9)*grad_slope
        return temp, slope + arb(0, radius)


def check_cell(left, right, mode, even, odd, row):
    check_slope = mode in ('up', 'down')
    ee = even.verify(left, right, check_slope, row, 'EE')
    oe = odd.verify(left, right, check_slope, row, 'OE')
    if ee is None or oe is None:
        return None
    assert Decimal(even.record['a']) == Decimal(odd.record['a'])
    t = 1/box(left, right)**2-even.beta
    numerator = odd.numerator*even.mass-even.numerator*odd.mass
    rayleigh_gap = numerator(t)/(odd.mass(t)*even.mass(t))
    lower, upper = rayleigh_gap-oe[0], rayleigh_gap+ee[0]
    interval(row, 'mu_diff', rayleigh_gap)
    row['gap_lo'] = outward(lower)
    row['gap_hi'] = outward(upper, True)
    row['slope_lo'] = row['slope_hi'] = ''
    if check_slope:
        slope_gap = oe[1]-ee[1]
        interval(row, 'slope', slope_gap)
        if (slope_gap < 0 if mode == 'down' else slope_gap > 0):
            return slope_gap
        return None
    gap = lower if mode == 'even' else upper
    signed_gap = gap if mode == 'even' else -gap
    if signed_gap > 0:
        return gap
    return None


def run():
    output = []
    data = json.loads(gzip.decompress((HERE/'range-trials.json.gz').read_bytes()))
    trials = json.loads((HERE/'trials.json').read_text(encoding='ascii'))
    for record in trials:
        validate_trial(record)
    point_data = {(record['degree'], record['problem'], Decimal(record['a']), record['parity']): record for record in trials}
    assert len(point_data) == len(trials)
    assert len(data) == len(PHASES)
    for family, stored in zip(PHASES, data):
        degree, problem = family
        moments = Moments(degree)
        phases = PHASES[family]
        assert len(phases) == len(stored)
        assert all(Decimal(first[1]) == Decimal(second[0]) for first, second in zip(phases, phases[1:]))
        assert tuple((left, right) for left, right, mode in phases if mode in ('up', 'down')) == point['CROSSINGS'][family]
        for (left, right, mode), records in zip(phases, stored):
            cursor = Decimal(left)
            bounds = []
            for cell_left, cell_right, ee, oe in records:
                end = Decimal(cell_right)
                assert Decimal(cell_left) == cursor and cursor < end <= Decimal(right)
                for parity, trial_record in enumerate((ee, oe)):
                    validate_trial(trial_record, allow_support=True)
                    assert trial_record['degree'] == degree and trial_record['problem'] == problem
                    assert trial_record['parity'] == parity
                assert Decimal(ee['a']) == Decimal(oe['a'])
                row = dict(degree=degree, problem=problem, left=cell_left, right=cell_right, test=mode)
                margin = check_cell(cell_left, cell_right, mode, LocalTrial(moments, ee),
                                    LocalTrial(moments, oe), row)
                assert margin is not None, (family, cell_left, cell_right, mode)
                bounds.append((margin if mode in ('even', 'up') else -margin).lower())
                row['margin_lo'] = outward(bounds[-1])
                assert Decimal(row['margin_lo']) > 0
                output.append(row)
                cursor = end
            assert cursor == Decimal(right) and bounds
            if mode in ('up', 'down'):
                for endpoint, sign in ((left, -1 if mode == 'up' else 1), (right, 1 if mode == 'up' else -1)):
                    ee, oe = [enclosure(moments, point_data[(*family, Decimal(endpoint), p)])[:2] for p in (0, 1)]
                    assert (oe[0] > ee[1] if sign == 1 else oe[1] < ee[0])
            print(f'{degree} {problem:10s} [{left}, {right}] {mode:4s} {len(records):3d} cells, '
                  f'margin ~ {min(bounds).str(6, radius=False)}', flush=True)
    assert len(output) == 783
    point['save'](output)
    print('Continuum parity and five unique crossings verified.')


if __name__ == '__main__':
    run()
