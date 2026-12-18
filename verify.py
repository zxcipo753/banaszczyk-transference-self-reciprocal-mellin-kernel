"""Deterministic rational certificates for lattice transference and smoothing."""

import argparse
import re
from dataclasses import dataclass
from fractions import Fraction as Rat
from functools import lru_cache
from math import comb, factorial
from pathlib import Path


def require(condition, description):
    if not condition:
        raise ArithmeticError(description)


@dataclass(frozen=True)
class Bounds:
    low: Rat
    high: Rat

    def __post_init__(self):
        require(self.low <= self.high, 'inverted interval')

    def __add__(self, other):
        if not isinstance(other, Bounds):
            other = Bounds(other, other)
        return Bounds(self.low + other.low, self.high + other.high)

    __radd__ = __add__

    def __neg__(self):
        return Bounds(-self.high, -self.low)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, scalar):
        ends = self.low * scalar, self.high * scalar
        return Bounds(min(ends), max(ends))

    __rmul__ = __mul__


HALF = Rat(1, 2)
GRID = 1 << 120

THRESHOLDS = """
15 1.396835 0.109760
18 1.323406 0.102136
21 1.316279 0.101403
24 1.315569 0.101330
27 1.315498 0.101322
45 1.315489247 0.101321183644
"""

ENDPOINTS = """
128   7    0.3373016 1.47551 8   -10   4 4.30566 0.798292223 0.14317450
256   15   0.3829434 1.41637 14  -33   3 4.43994 0.837149676 0.12528737
512   30   0.4045425 1.38007 26  -78   3 4.51074 0.866962808 0.11558381
1024  62   0.4254317 1.35763 49  -174  3 4.54785 0.883287606 0.11013729
2048  125  0.4364385 1.34369 93  -379  3 4.56738 0.891094304 0.10700186
4096  250  0.4425744 1.33499 182 -809  3 4.57764 0.897031253 0.10516331
8192  501  0.4469283 1.32955 356 -1702 3 4.58301 0.899439288 0.10407082
16384 1004 0.4498628 1.32614 704 -3540 3 4.58594 0.901143140 0.10341463
"""

WIDTHS = """
128   0.593228 0.593228 0.545419 0.545419
256   0.474638 0.579309 0.416415 0.532653
512   0.399991 0.570500 0.332231 0.525218
1024  0.359655 0.564988 0.279783 0.520888
2048  0.340257 0.561563 0.252358 0.518358
4096  0.330484 0.559438 0.239331 0.516869
8192  0.325418 0.558123 0.232867 0.515988
16384 0.322737 0.557308 0.229575 0.515462
"""


def atan_interval(base):
    partial = sum(Rat((-1)**index, (2*index + 1)*base**(2*index + 1))
                  for index in range(32))
    return Bounds(partial, partial + Rat(1, 65*base**65))


def reduced_log(argument):
    require(1 <= argument <= 2, 'log reduction')
    ratio = (argument - 1)/(argument + 1)
    partial = 2*sum(ratio**power / power for power in range(1, 81, 2))
    remainder = 2*ratio**81/(81*(1 - ratio**2))
    return Bounds(Rat(int(partial*GRID), GRID), Rat(1 + int((partial + remainder)*GRID), GRID))


LOG_TWO = reduced_log(Rat(2))


@lru_cache(maxsize=None)
def log_bounds(argument):
    if isinstance(argument, Bounds):
        return Bounds(log_bounds(argument.low).low, log_bounds(argument.high).high)
    value = Rat(argument)
    require(value > 0, 'nonpositive log input')
    exponent = value.numerator.bit_length() - value.denominator.bit_length()
    reduced = value / (Rat(2)**exponent)
    if reduced < 1:
        reduced *= 2
        exponent -= 1
    cell = int(reduced*GRID)
    return LOG_TWO*exponent + Bounds(reduced_log(Rat(cell, GRID)).low,
                                     reduced_log(Rat(cell + 1, GRID)).high)


PI = Bounds(Rat('3.141592653589793238462643383279'), Rat('3.141592653589793238462643383280'))
LOG_PI = log_bounds(PI)
KAPPA = HALF*(1 + LOG_TWO - LOG_PI)


def bracket(label, logged, low, high):
    require(log_bounds(low).high < logged.low <= logged.high < log_bounds(high).low, label)
    print(f'{label} in ({low}, {high})')


def check_constants():
    machin = 16*atan_interval(5) - 4*atan_interval(239)
    require(PI.low < machin.low < machin.high < PI.high, 'Machin')
    endpoint = -2*LOG_PI
    bracket('growth', KAPPA, '1.315489246958', '1.315489246959')
    require(Rat('0.3955994557')*LOG_TWO.high < KAPPA.low
            and KAPPA.high < Rat('0.3955994558')*LOG_TWO.low, 'binary exponent')
    bracket('Gaussian at binary exponent 0.401', Rat('0.401')*LOG_TWO - LOG_TWO - LOG_PI - HALF,
            '0.12746352', '0.12746353')
    bracket('common endpoint', endpoint, '0.101321183642', '0.101321183643')
    bracket('matched Gaussian', -LOG_PI - HALF*(LOG_TWO + LOG_PI),
            '0.126987271868', '0.126987271869')
    bracket('smoothing, subexponential', -LOG_PI, '0.318309886183', '0.318309886184')
    bracket('smoothing, dyadic', HALF*(log_bounds(KAPPA + LOG_TWO) - LOG_PI),
            '0.554904427341', '0.554904427342')
    bracket('sample width, subexponential', -LOG_PI - HALF*LOG_TWO, '0.225079', '0.225080')
    bracket('sample width, dyadic', HALF*(log_bounds(KAPPA + 2*LOG_TWO) - LOG_TWO - LOG_PI),
            '0.514079042383', '0.514079042384')
    require(1 + LOG_TWO.high < PI.low*Rat('0.735')**2, 'all-rank smoothing')
    require(Rat(128, 63) < 4*LOG_TWO.low, 'total variation budget')
    require(4*HALF/(1 - Rat(1, 8)**2) == Rat(128, 63), 'second moment')
    floor = 2*KAPPA - LOG_TWO - LOG_PI - 1
    require(floor.low <= endpoint.low <= endpoint.high <= floor.high, 'overlap floor')


def check_inversion_slack():
    rank = 10**15
    offset = 10**10
    delta = Rat(1, 100)
    gap = delta/16
    pole_shift = Rat(2*offset, rank)
    require(rank*delta**3 == 10**9 and offset >= 10**10, 'scales')
    require(pole_shift < Rat(1, 6) and 4*pole_shift + 6*gap < delta, 'vertical loss')
    require(2*(1 + 3*(HALF + pole_shift)) < 6, 'left variance lower')
    require(2*delta + 2 + Rat(4, offset) < 4, 'right variance upper')
    require(4*6**3 < offset*Rat('0.0003')**2, 'left cubic ratio')
    require(25 < rank*delta**3*Rat('0.0003')**2, 'right cubic ratio')
    require(Rat(2*6, 6*8) <= Rat(1, 4) and Rat(5, 6*4) < Rat(1, 4), 'Taylor windows')
    require(offset > 6*(8*100)**2 and rank*delta**3 > (4*100)**2, 'central windows')
    require(log_bounds(Rat(200000, 64)).low > 8, 'vertical tail factor')
    require(log_bounds(2*10**6).high < Rat(offset, 1600000), 'middle tail')
    require(log_bounds(2*rank*10**6).high < Rat(rank, 200000), 'outer tail')
    require(Rat('0.0003')*16/6 == Rat('0.0008'), 'integrated transform error')
    require(Rat('0.0008') + Rat(8, 10**6) < 2*PI.low*Rat('0.001'), 'local inversion')
    require(1 < rank*delta*gap**2 and offset > 100, 'tilted interval room')
    require(Rat('0.999') < 1/(1 + Rat('0.00015'))
            and 1/(1 - Rat('0.00015')) < Rat('1.001'), 'tilted variance')
    require(2*PI.low*Rat('0.4')**2 > 1, 'normal maximum')
    require(log_bounds(Rat(2, 1)/(Rat('1.001')*Rat('0.401'))).low
            > HALF*Rat('1.001')**2, 'density tails')
    require(log_bounds(600).high < 10, 'integrated density error')
    require((-HALF*(LOG_TWO + LOG_PI) - Rat(3, 2)).low > log_bounds('0.08').high,
            'one-sided convolution')
    require(KAPPA.low > 2*gap and 2*delta*gap + pole_shift/2 < delta/2, 'turning point')
    require((1 + gap)*(KAPPA.high + 3*delta) <= KAPPA.high + 4*delta, 'tail radius')
    require(1 + log_bounds((1 + 2*gap)*16/Rat('0.4')).high < log_bounds(200).low,
            'residue factor')
    require(rank*delta**2 > 200 and rank*gap*delta > 100, 'exponential slack')
    require(log_bounds(Rat(10, 1)/(Rat(39, 222) - Rat(1, 10))).high < 100,
            'two-scale exterior sign')
    require(1 < log_bounds(3).low and 240**2 < rank*delta**2, 'directional error')
    require(Rat(1, 1)/(1 - delta) < 2, 'radius remainder')
    require(Rat(4, rank**2) < delta/2 and 1 + gap < 2, 'smoothing displacement')
    require(6*delta < 2*LOG_PI.low and PI.high/rank**7 < Rat('0.001'), 'Gaussian exponent')
    require(1 + PI.high/rank**7 + log_bounds((1 + 2*gap)*16/Rat('0.39')).high
            < log_bounds(200).low, 'regularized center')
    exceptional = rank*(LOG_TWO.high/2 + delta + 2) - PI.low*rank**4/2
    require(exceptional < -log_bounds(1000).high, 'exceptional Gaussian integral')
    require(log_bounds(Rat(40, 39)*Rat(999, 1000)).low > Rat(8, rank)
            and log_bounds(Rat(1109, 1100)).low > Rat(8, rank), 'tail margins')
    print('Inversion and Gaussian regularization: scalar margins passed')


def certificate_tables(check_tex):
    tables = [[line.split() for line in block.strip().splitlines()]
              for block in (THRESHOLDS, ENDPOINTS, WIDTHS)]
    require(list(map(len, tables)) == [6, 8, 8], 'table coverage')
    for table, columns in zip(tables, (3, 10, 5)):
        require(all(len(row) == columns for row in table), 'table column count')
    if check_tex:
        source = Path(__file__).with_name('main.tex').read_text(encoding='utf-8')
        blocks = re.findall(r'\\midrule(.*?)\\bottomrule', source, re.DOTALL)
        require(len(blocks) == 3, 'TeX table count')
        for index, (block, expected) in enumerate(zip(blocks, tables)):
            actual = [[entry.strip() for entry in row.split('&')]
                      for row in block.split(r'\\') if row.strip()]
            if index == 0:
                for row in actual:
                    match = re.fullmatch(r'\$10\^\{(\d+)\}\$', row[0])
                    require(match is not None, 'TeX threshold notation')
                    row[0] = match.group(1)
            require(actual == expected, ('TeX table mismatch', index + 1))
        print('All three TeX tables match the embedded decimal strings')
    return tables


def check_large(table):
    for exponent, row in zip((15, 18, 21, 24, 27, 45), table):
        start, growth, endpoint = row
        require(start == str(exponent), 'threshold rank')
        delta = Rat(1000, 10**(exponent//3))
        require((KAPPA + 6*delta).high < log_bounds(growth).low, (start, 'growth'))
        require((-2*LOG_PI + 8*delta).high < log_bounds(endpoint).low, (start, 'endpoint'))
    print('Large-rank envelopes: 6 thresholds, 12 strict comparisons')


def dimension(ambient, degree):
    removed = comb(ambient + degree - 3, degree - 2) if degree >= 2 else 0
    return comb(ambient + degree - 1, degree) - removed


def one_unit_lower(decimal):
    return Rat(decimal) - Rat(1, 10**len(decimal.split('.')[1]))


def check_count(rank, cutoff, cosine, growth):
    ambient = rank + 1
    require(0 <= cosine <= HALF and cutoff > 0, 'count parameters')
    numerator, denominator = cosine.numerator, cosine.denominator
    previous, current = 0, 1
    for order in range(1, cutoff + 2):
        require(current > 0, (rank, 'zonal', order - 1))
        following = ((2*order + ambient - 4)*numerator*current
                     - (order - 1)*(order + ambient - 4)*denominator**2*previous)
        previous, current = current, following
    require(current < 0, (rank, 'last sign'))
    ratio = Rat(-current, (cutoff + ambient - 2)*denominator*previous)
    code = (dimension(ambient, cutoff)*Rat(cutoff + ambient - 2, 2*cutoff + ambient - 2)
            * (1 + ratio)**2/((1 - cosine)*ratio))
    cap = Rat(rank*comb(rank, rank//2), 2**(rank + 1))
    bound = rank*(2*(1 - cosine))**(rank//2)*code/cap
    require(one_unit_lower(growth)**rank < bound < Rat(growth)**rank, (rank, 'count'))


def angular_parameters(rank, degree):
    total = square = first = second = 0
    for index in range(degree + 1):
        size = dimension(rank, index)
        weight = 1 + 2*(degree - index)
        eigen = index*(index + rank - 2)
        total += size*weight
        square += size*weight**2
        first += size*weight*eigen
        second += size*weight*eigen**2
    mean = Rat(first, total)
    variance = Rat(second, total) - mean**2
    effective = Rat(total**2, square)
    require(variance > 0 and 1 < effective <= comb(rank + degree, degree), 'angular mixture')
    return effective, mean, variance


def check_overlap(rank, degree, radial, power, step, radius, growth, ceiling):
    require(rank >= 3 and degree >= 1 and power >= 3 and 0 < step < 1 and radius > 0,
            'bump parameters')
    shape = rank//2
    first = shape + 2*radial
    require(first > 2, 'Sobolev cutoff exponent')
    second = 2*power + 1
    effective, eigen, variance = angular_parameters(rank, degree)

    def product(base, shift):
        if shift < 0:
            return 1/product(base + shift, -shift)
        result = Rat(1)
        for index in range(shift):
            result *= base + index
        return result

    def moment(left, right):
        return product(first, left)*product(second, right)/product(first + second, left + right)

    gradient = (4*radial**2 + 2*eigen)*moment(-1, 0) - 8*radial*power*moment(0, -1)
    gradient += 4*power**2*moment(1, -2)
    pole = 2*eigen - 2*radial*(2*radial + rank - 2)
    terms = ((pole, -1, 0), (4*power*first, 0, -1), (-4*power*(power - 1), 1, -2))
    energy = sum(coeff*moment(left, right) for coeff, left, right in terms)
    fourth = sum(coeff*other*moment(left + inner, right + outer)
                 for coeff, left, right in terms for other, inner, outer in terms)
    fourth += (4*eigen**2/(rank - 1) + 2*variance)*moment(-2, 0)
    require(0 < gradient == energy and energy**2 <= fourth, (rank, 'diagonals'))
    linear = Rat(shape, (shape + radial)*comb(shape + radial + power, power))
    square = Rat(shape, first*comb(first + 2*power, 2*power))
    require(0 < linear**2 <= square, (rank, 'radial moments'))
    error = 5*linear**2*(growth*radius)**rank/(rank*step*effective*square)
    deriv = 10/step
    laplace = deriv*(deriv + rank - 2)/2
    along = deriv*(deriv + 1)/2
    mixed = (deriv + 2)*(deriv + 3)
    small = (1 - step)*radius
    central = energy/(rank*radius**2)
    require(error < 1 and error*along < central, (rank, 'positive slopes'))
    threshold = (2*PI.low*rank*Rat(ceiling))**2
    require((1 - error)*threshold > energy/small**2 + error*laplace, (rank, 'covering'))
    smaller = (2*PI.high*rank*one_unit_lower(ceiling))**2
    require((1 - error)*smaller > energy/small**2 + error*laplace, (rank, 'active constraint'))
    spanning = fourth/(rank*radius**2*small**2) + error*laplace*mixed
    require((central - error*along)*smaller < spanning < (central - error*along)*threshold,
            (rank, 'spanning'))


def check_widths(rank, growth, values):
    shape = rank//2
    full = growth**rank*factorial(shape)
    tail_log = log_bounds(full / shape**shape)
    for bits, multiplier, width in zip((128, rank, 2*128 + 13, 2*rank + 13), (1, 1, 2, 2), values):
        trial = multiplier*PI.low*rank*Rat(width)**2
        smaller = multiplier*PI.high*rank*one_unit_lower(width)**2
        budget = tail_log + bits*LOG_TWO
        other = shape + 1 + log_bounds(shape) + bits*LOG_TWO
        require(multiplier*PI.high*rank*Rat(width)**2 < other.low,
                (rank, 'count branch controls the minimum', bits))
        if trial <= shape:
            valid = smaller**shape < 2**bits*full < trial**shape
        else:
            valid = shape <= smaller < shape + budget.low <= shape + budget.high < trial
        require(valid, (rank, 'width', bits, width))


def check_finite(endpoint_rows, smoothing_rows):
    controls = 0
    for index, (row, widths) in enumerate(zip(endpoint_rows, smoothing_rows)):
        rank_text, cutoff, cosine, growth, degree, radial, power, offset, radius, ceiling = row
        rank = int(rank_text)
        require(rank == 128*2**index and widths[0] == rank_text and len(widths) == 5,
                'finite table coverage')
        check_count(rank, int(cutoff), Rat(cosine), growth)
        check_overlap(rank, int(degree), int(radial), int(power), Rat(offset)/rank,
                      Rat(radius), Rat(growth), ceiling)
        check_widths(rank, Rat(growth), widths[1:])
        controls += 2 + len(widths[1:])
        print(f'n={rank}: count < {growth}, endpoints < {ceiling}; four width checks passed')
    require(controls == 48, 'negative control coverage')
    print(f'Negative controls: {controls} fixed-input last-place inequalities checked')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, choices=(1,), default=1)
    parser.add_argument('--check-tex', action='store_true',
                        help='also compare the three tables with the adjacent main.tex')
    options = parser.parse_args()
    large, endpoints, widths = certificate_tables(options.check_tex)
    check_constants()
    check_inversion_slack()
    check_large(large)
    check_finite(endpoints, widths)
    print('PASS: arithmetic certificates only; not an analytic proof or an optimality test.')


if __name__ == '__main__':
    main()
