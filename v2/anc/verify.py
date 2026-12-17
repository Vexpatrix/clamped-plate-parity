"""Interval audit of parity for polynomial clamped domains. Needs python-flint."""
import argparse
import csv
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
from functools import lru_cache
import json
from pathlib import Path

from flint import arb, arb_poly, ctx


if not __debug__:
    raise RuntimeError('Verification requires assertions. Remove -O or PYTHONOPTIMIZE.')

ctx.dps = 155
ZERO = arb_poly()
ONE = arb_poly([1])
X = arb_poly([0, 1])
PI = arb.pi()

EXPECTED = {
    (4, 'buckling'): (
        ('4.0', 'EE', '0.06854'), ('4.86810', 'EE', '1.009e-6'),
        ('4.86815', 'OE', '1.008e-6'), ('5.5', 'OE', '0.01485'),
        ('6.0', 'OE', '0.01669'), ('6.5', 'OE', '0.01458'),
    ),
    (6, 'buckling'): (
        ('3.0', 'EE', '0.114'), ('3.55160', 'EE', '1.02e-6'),
        ('3.55170', 'OE', '9.25e-6'), ('4.0', 'OE', '0.0250'),
        ('4.5', 'OE', '0.02465'), ('5.98750', 'OE', '1.429e-6'),
        ('5.98800', 'EE', '2.787e-6'), ('6.5', 'EE', '0.00271'),
    ),
    (6, 'compressed'): (
        ('3.5', 'EE', '0.450'), ('4.0', 'EE', '0.137'),
        ('4.50870', 'EE', '9.92e-6'), ('4.50880', 'OE', '6.319e-6'),
        ('5.0', 'OE', '0.0460'), ('5.5', 'OE', '0.0470'),
        ('6.93450', 'OE', '1.21e-6'), ('6.93500', 'EE', '8.757e-6'),
        ('7.5', 'EE', '0.007229'), ('8.0', 'EE', '0.00844'),
    ),
}
CROSSINGS = {
    (4, 'buckling'): (('4.86810', '4.86815'),),
    (6, 'buckling'): (('3.55160', '3.55170'), ('5.98750', '5.98800')),
    (6, 'compressed'): (('4.50870', '4.50880'), ('6.93450', '6.93500')),
}


def validate_trial(record, allow_support=False):
    """Validate the dimensions and exact-decimal data of the staged trials."""
    assert (record['degree'], record['problem']) in EXPECTED
    assert type(record['parity']) is int and record['parity'] in (0, 1)
    assert (record['nx'], record['ny']) == (19, 8)
    a = Decimal(record['a'])
    assert a.is_finite() and a > 0

    def validate_vector(vector):
        assert len(vector) == 19*8
        assert all(isinstance(value, str) and Decimal(value).is_finite() for value in vector)

    validate_vector(record['vector'])
    if 'support' in record:
        assert allow_support
        support = record['support']
        support_a = Decimal(support['a'])
        assert support_a.is_finite() and support_a > 0 and support_a != a
        validate_vector(support['vector'])


class Moments:
    """Moments of x^(2p) y^(2q) after horizontal pullback to length 2."""

    def __init__(self, degree):
        self.m = degree//2
        self.c = arb(19)/20
        self.b = arb(1)/20
        self.f = ONE - self.b*X**2 - self.c*X**degree
        # Use t=x². The polynomial H in f=(1-t)(1+19/20*(t+...+t^(m-1)))
        # varies in [1,29/10]. Expand sqrt(H) at the midpoint of its range.
        scale = 1 + self.c*(self.m - 1)/2
        z = arb_poly([1/scale - 1]+[self.c/scale]*(self.m - 1))
        bound = (scale - 1)/scale
        count = 365
        wallis = [PI/4]
        for j in range(count*(self.m - 1) + self.m):
            wallis.append(wallis[-1]*(2*j+1)/(2*j+4))
        self.initial = [arb(0) for _ in range(self.m)]
        term = ONE
        for n in range(count):
            coefficients = term.coeffs()
            for p in range(self.m):
                self.initial[p] += sum(v*w for v, w in zip(coefficients, wallis[p:]))
            term = term*z*((arb(1)/2 - n)/(n + 1))
        for p in range(self.m):
            # |binom(1/2,n)| <= 1, so the geometric remainder suffices.
            tail = bound**count/(1-bound)*wallis[p]
            self.initial[p] = 4*scale.sqrt()*(self.initial[p] + arb(0, tail.upper()))

    @lru_cache(maxsize=None)
    def moment(self, p, q):
        if q:
            numerator = self.moment(p, q-1) - self.b*self.moment(p+1, q-1) - self.c*self.moment(p+self.m, q-1)
            return numerator*(2*q-1)/(2*q+1)
        if p < self.m:
            return self.initial[p]
        j = p-self.m
        numerator = (2*j+1)*self.moment(j, 0) - (2*j+4)*self.b*self.moment(j+1, 0)
        return numerator/((2*j+1+3*self.m)*self.c)

    def inner(self, u, v):
        answer = arb(0)
        for i, first in enumerate(u):
            for j, second in enumerate(v):
                product = (first*second).coeffs()
                answer += sum(value*self.moment(k//2, i+j) for k, value in enumerate(product) if k%2 == 0)
        return answer


@lru_cache(maxsize=None)
def legendre(d):
    if d == 0:
        return ONE
    if d == 1:
        return X
    return (arb(1)/d)*((2*d-1)*X*legendre(d-1) - (d-1)*legendre(d-2))


def trial(coefficients, nx, ny, parity, f):
    """Expand (f(x)-y²)^2 times a tensor Legendre polynomial."""
    result = [ZERO for _ in range(ny+2)]
    for j in range(ny):
        x_part = sum((arb(coefficients[i*ny+j])*legendre(2*i+parity) for i in range(nx)), ZERO)
        y_part = legendre(2*j).coeffs()[::2]
        for k, coefficient in enumerate(y_part):
            result[k] += coefficient*f*f*x_part
            result[k+1] -= 2*coefficient*f*x_part
            result[k+2] += coefficient*x_part
    return result


def linear(left, right, coefficient):
    return [u + coefficient*v for u, v in zip(left, right)]


def laplacian(u, beta):
    return [beta*p.derivative().derivative() + (2*j+2)*(2*j+1)*q
            for j, (p, q) in enumerate(zip(u, u[1:]+[ZERO]))]


def comparison_count(a, parity, problem, rho, compression=9):
    """Upper bound on the number of hinged, Y-even eigenvalues <= rho."""
    if not (a.is_finite() and a > 0 and rho.is_finite() and rho > 0):
        raise ValueError('The rectangle and threshold must be finite and positive.')
    total = rho if problem == 'buckling' else (compression + (compression**2 + 4*rho).sqrt())/2
    if not total.is_finite():
        raise ArithmeticError('Nonfinite transverse spectral parameter.')
    index, count = 0, 0
    while True:
        k = (index + (arb(1) if parity else arb(1)/2))*PI/a
        index += 1
        beta2 = total - k*k
        if beta2 < PI*PI/4:
            return count
        if not beta2 > 0:
            raise ArithmeticError('ambiguous comparison count')
        beta = beta2.sqrt()
        alpha = k if problem == 'buckling' else (total + k*k - compression).sqrt()
        branch = 1
        while not beta < (branch - arb(1)/2)*PI:
            if not (branch - arb(1)/2)*PI < beta < branch*PI:
                count += 1
                branch += 1
                continue
            # cos(beta) has constant sign inside the root interval. Multiplication
            # by its absolute value avoids evaluating tan near a pole.
            test = beta*beta.sin() + alpha*alpha.tanh()*beta.cos()
            if branch % 2:
                test = -test
            if not test < 0:
                count += 1
            break


def trace_correction(a, parity, problem, rho, modes=128, compression=9):
    """Certify <L,Q^{-1}L*> < 0, with L(u)=int u_X(a,Y) dY."""
    shift = arb(1) if parity else arb(1)/2
    total = rho if problem == 'buckling' else (compression + (compression**2 + 4*rho).sqrt())/2
    result = arb(0)
    for index in range(modes):
        k = (index + shift)*PI/a
        k2 = k*k
        beta2 = total-k2
        alpha = k if problem == 'buckling' else (total+k2-compression).sqrt()
        constant = k2*(k2-rho) if problem == 'buckling' else k2*(k2-compression)-rho
        v0, v1 = alpha.tanh()/alpha, alpha*alpha.tanh()
        if beta2 > 0:
            beta = beta2.sqrt()
            w0, w1 = beta.tan()/beta, -beta*beta.tan()
        elif beta2 < 0:
            beta = (-beta2).sqrt()
            w0, w1 = beta.tanh()/beta, beta*beta.tanh()
        else:
            return False
        if (v1-w1).contains(0) or constant.contains(0):
            return False
        result += 2*k2*(1+(w1*v0-v1*w0)/(v1-w1))/constant
    next_k = (modes+shift)*PI/a
    next_k2 = next_k*next_k
    corr = 1-rho/next_k2 if problem == 'buckling' else 1-max(compression, 0)/next_k2-rho/next_k2**2
    if not corr > 0:
        return False
    tail = 2*(a/PI)**2/(corr*(modes-1+shift))
    return result+tail < 0


def second_anchor(a, parity, problem, rayleigh):
    """Find a rigorous lower bound for the second eigenvalue at one parameter."""
    centre = arb(str(float(rayleigh.mid())))
    for increment in ('0.4', '0.3', '0.2', '0.15', '0.1', '0.05', '0.02', '0.01', '0.005', '0.001', '0.0001'):
        rho = centre + arb(increment)
        count = comparison_count(a, parity, problem, rho)
        if count < 2 or (count == 2 and trace_correction(a, parity, problem, rho)):
            return rho
    return None


def enclosure(moments, record):
    a = arb(record['a'])
    parity, problem = record['parity'], record['problem']
    beta = 1/(a*a)
    assert len(record['vector']) == record['nx']*record['ny']
    u = trial(record['vector'], record['nx'], record['ny'], parity, moments.f)
    du = laplacian(u, beta)
    ddu = laplacian(du, beta)
    bending = moments.inner(du, du)
    gradient = -moments.inner(du, u)
    if problem == 'buckling':
        mass, form = gradient, bending
        rayleigh = form/mass
        residual = linear(ddu, du, rayleigh)
        error = 4*moments.inner(residual, residual)/(PI*PI)
    else:
        mass, form = moments.inner(u, u), bending-9*gradient
        rayleigh = form/mass
        residual = linear(linear(ddu, du, arb(9)), u, -rayleigh)
        error = moments.inner(residual, residual)
    assert mass > 0
    assert rayleigh.is_finite() and error.is_finite()
    second = second_anchor(a, parity, problem, rayleigh)
    assert second is not None and second > rayleigh, (record['a'], parity, problem)
    error_bound = error/(mass*(second-rayleigh))
    return (rayleigh-error_bound).lower(), rayleigh.upper(), second, error_bound


def outward(x, upper=False):
    """Export an Arb endpoint in decimal and check the printed inequality exactly."""
    assert x.is_finite()
    m, e = (x.upper() if upper else x.lower()).man_exp()
    q = int(m) * Fraction(2)**int(e)
    with localcontext() as ctx:
        ctx.prec = 18
        ctx.rounding = ROUND_CEILING if upper else ROUND_FLOOR
        text = str(Decimal(q.numerator)/Decimal(q.denominator))
    assert (Fraction(text) >= q if upper else Fraction(text) <= q)
    return text


def interval(row, name, value):
    row[name+'_lo'] = outward(value)
    row[name+'_hi'] = outward(value, True)


def save(rows):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--csv', type=Path, help='write the verified rows to a new file')
    args = parser.parse_args()
    if args.csv:
        with args.csv.open('x', newline='', encoding='ascii') as output:
            writer = csv.DictWriter(output, fieldnames=list(rows[0]), lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)


def run():
    output = []
    data = json.loads(Path(__file__).with_name('trials.json').read_text(encoding='ascii'))
    moments = {4: Moments(4), 6: Moments(6)}
    enclosures = {}
    assert len(data) == 2*sum(len(rows) for rows in EXPECTED.values())
    for record in data:
        validate_trial(record)
        key = tuple(record[field] for field in ('degree', 'problem', 'a', 'parity'))
        assert key not in enclosures
        if key[1] != 'buckling':
            assert comparison_count(arb(key[2]), key[3], 'buckling', arb(9)) == 0
        enclosures[key] = enclosure(moments[key[0]], record)
        lower, upper, second, error = enclosures[key]
        assert 0 < lower <= upper and upper-lower < arb('4e-12')

    for family, rows in EXPECTED.items():
        winners = {}
        for a, winner, floor in rows:
            snapshots = [enclosures[(*family, a, parity)] for parity in (0, 1)]
            (lo, hi, second, _), (other_lo, other_hi, _, _) = snapshots[::1 if winner == 'EE' else -1]
            odd_y_bound = PI**2 if family[1] == 'buckling' else PI**2*(PI**2-9)
            assert hi < odd_y_bound and hi < second
            assert other_lo-hi > arb(floor), (family, a)
            row = dict(degree=family[0], problem=family[1], a=a, parity=winner)
            for sector, (low, high, threshold, error) in zip(('EE','OE'), snapshots):
                row[sector+'_lo'] = outward(low)
                row[sector+'_hi'] = outward(high, True)
                interval(row, sector+'_rho', threshold)
                row[sector+'_E_hi'] = outward(error, True)
            row['gap_lo'] = outward(snapshots[1][0]-snapshots[0][1])
            row['gap_hi'] = outward(snapshots[1][1]-snapshots[0][0], True)
            output.append(row)
            winners[a] = winner
            print(f'{family[0]:d} {family[1]:10s} {a:>7s} {winner}  gap > {floor:>9s}',
                  f'  gap estimate {(other_hi-lo).str(12, radius=False)}')
        for left, right in CROSSINGS[family]:
            assert arb(left) < arb(right) and winners[left] != winners[right]
            left_upper = enclosures[(*family, left, 0 if winners[left] == 'EE' else 1)][1]
            assert all(enclosures[(*family, right, parity)][2] > left_upper for parity in (0, 1))
            print(f'  opposite endpoint parities in ({left}, {right})')

    assert all(enclosures[6, 'compressed', '8.0', parity][0] > arb('1.75') for parity in (0, 1))
    assert len(output) == 24
    save(output)
    print('All 24 parity comparisons, five crossing brackets and compression lower bound passed.')


if __name__ == '__main__':
    run()
