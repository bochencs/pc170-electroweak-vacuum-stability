"""Integer interval proof for the PC-170 bracket. No external packages."""

import json
import re
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parent
UNIT = 10**48


def require(condition, message):
    if not condition:
        raise ValueError(message)


class Box:
    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi):
        require(lo <= hi, 'empty interval')
        self.lo, self.hi = lo, hi

    def __add__(self, other):
        return Box(self.lo + other.lo, self.hi + other.hi)

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        products = (self.lo * other.lo, self.lo * other.hi,
                    self.hi * other.lo, self.hi * other.hi)
        return Box(min(products) // UNIT, -(-max(products) // UNIT))

    def __truediv__(self, other):
        require(other.lo > 0, 'nonpositive divisor')
        return self * Box(UNIT**2 // other.hi, -(-UNIT**2 // other.lo))

    def magnitude(self):
        return max(abs(self.lo), abs(self.hi))


def number(value):
    scaled = Fraction(value) * UNIT
    return Box(scaled.__floor__(), scaled.__ceil__())


ZERO, ONE = number(0), number(1)


def atan_inverse(base):
    partial = sum(Fraction((-1)**index, (2*index+1)*base**(2*index+1))
                  for index in range(40))
    return Box(number(partial).lo, number(partial + Fraction(1, 81*base**81)).hi)


PI = number(16)*atan_inverse(5) - number(4)*atan_inverse(239)
FACTOR = number(16)*PI*PI


def reduced_log(numerator, denominator):
    require(denominator <= numerator <= 2*denominator, 'log reduction')
    ratio = number(Fraction(numerator-denominator, numerator+denominator))
    square = ratio*ratio
    power = ratio
    lower = upper = 0
    for odd in range(1, 121, 2):
        lower += 2*power.lo // odd
        upper -= -2*power.hi // odd
        power = power*square
    return Box(lower, upper+1)


LOG_TWO = reduced_log(2, 1)


def point_log(raw):
    require(raw > 0, 'nonpositive log argument')
    denominator = UNIT
    exponent = 0
    while raw < denominator:
        raw *= 2
        exponent -= 1
    while raw > 2*denominator:
        denominator *= 2
        exponent += 1
    return reduced_log(raw, denominator) + number(exponent)*LOG_TWO


def logarithm(value):
    return Box(point_log(value.lo).lo, point_log(value.hi).hi)


TERMS = (
    '41/5:aa 199/25:aaa 27/5:aab 88/5:aac -17/5:aay',
    '-19/3:bb 9/5:abb 35/3:bbb 24:bbc -3:bby',
    '-14:cc 11/5:acc 9:bcc -52:ccc -4:ccy',
    '9:yy -17/10:ay -9/2:by -16:cy 12:yll -24:yyl -24:yyy 393/40:ayy '
    '225/8:byy 72:cyy 1187/300:aay -23/2:bby -216:ccy -9/10:aby 38/15:acy 18:bcy',
    '27/200:aa 9/20:ab 9/8:bb -6:yy -9/5:al -9:bl 12:yl 24:ll '
    '-3411/2000:aaa -1677/400:aab -171/100:aay 1887/200:aal -289/80:abb '
    '63/10:aby 117/20:abl -8/5:ayy 17/2:ayl 108/5:all 305/16:bbb -9/4:bby '
    '-73/8:bbl 45/2:byl 108:bll -32:cyy 80:cyl 30:yyy -3:yyl -144:yll -312:lll',
    '9/20:a 9/4:b -3:y -6:ll -1293/800:aa -27/80:ab 271/32:bb -17/8:ay '
    '27/4:yy -45/8:by -20:cy',
)
NAMES = 'abcylG'
FLOW = [[(number(coeff), word) for coeff, word in
         (term.split(':') for term in row.split())] for row in TERMS]
JAC = [[(coeff*number(word.count(name)), word.replace(name, '', 1))
        for coeff, word in row if name in word] for row in FLOW for name in NAMES]
POWERS = sorted({word[:size] for row in FLOW for _, word in row
                 for size in range(2, len(word)+1)}, key=len)


def evaluate(rows, state):
    variables = dict(zip(NAMES, state))
    result = []
    for row in rows:
        total = ZERO
        for coeff, word in row:
            product = ONE
            for name in word:
                product = product*variables[name]
            total = total + coeff*product
        result.append(total)
    return result


def jets(state, order):
    series = {name: [value] for name, value in zip(NAMES, state)}
    series.update({word: [] for word in POWERS})
    for degree in range(order):
        for word in POWERS:
            prefix, last = series[word[:-1]], series[word[-1]]
            series[word].append(sum((prefix[index]*last[degree-index]
                                     for index in range(degree+1)), ZERO))
        for name, row in zip(NAMES, FLOW):
            total = sum((coeff*series[word][degree] for coeff, word in row), ZERO)
            series[name].append(total / number(degree+1))
    return [series[name] for name in NAMES]


def advance(state, step):
    bounds = evaluate(FLOW, state)
    for _ in range(5):
        tube = []
        for value, velocity in zip(state, bounds):
            radius = -(-2*step.hi*max(velocity.magnitude(), UNIT//10**8) // UNIT)
            tube.append(Box(value.lo-radius, value.hi+radius))
        bounds = evaluate(FLOW, tube)
        images = [value + Box(0, step.hi)*speed for value, speed in zip(state, bounds)]
        if all(outer.lo < image.lo and image.hi < outer.hi
               for image, outer in zip(images, tube)):
            break
    else:
        raise ValueError('tube inclusion')
    require(bounds[-1].hi < UNIT, 'field monotonicity')
    midpoints = [(value.lo+value.hi)//2 for value in state]
    center = [Box(mid, mid) for mid in midpoints]
    slopes = evaluate(FLOW, center)
    jacobian = evaluate(JAC, state)
    main, remainder = jets(state, 3), jets(tube, 4)
    endpoint = []
    for row, coefficients in enumerate(main):
        linear = center[row] + step*slopes[row]
        for col, value in enumerate(state):
            weight = step*jacobian[6*row+col] + (ONE if row == col else ZERO)
            linear = linear + weight*(value-center[col])
        tail = coefficients[3] + step*remainder[row][4]
        endpoint.append(linear + step*step*(coefficients[2] + step*tail))
    return endpoint, tube, bounds


def masses(state):
    hyper, weak, _, top, quartic, _ = state
    return (top/number(2), weak/number(4), (weak+number('3/5')*hyper)/number(4),
            number(3)*quartic, quartic)


def effective(state, flow=None):
    derivative = flow is not None
    speeds = masses(flow) if derivative else [ONE]*5
    total = flow[4] if derivative else state[4]
    for mass, speed, count, offset in zip(masses(state), speeds, (-12, 6, 3, 1, 3),
                                          ('3/2', '5/6', '5/6', '3/2', '3/2')):
        if mass.lo <= 0 <= mass.hi:
            maximum = Box(mass.magnitude(), mass.magnitude())
            if not maximum.hi:
                continue
            require(offset == '3/2' and (FACTOR*maximum).hi <= UNIT, 'scalar range')
            term = logarithm(FACTOR*maximum)-number(offset)
            if derivative:
                bound = (maximum*(number(2)*term+ONE)).magnitude()
                contribution = Box(-bound, bound)
            else:
                contribution = Box((maximum*maximum*term).lo, 0)
        else:
            term = logarithm(FACTOR*(mass if mass.lo > 0 else -mass))-number(offset)
            contribution = mass*(number(2)*term+ONE) if derivative else mass*mass*term
        total = total + number(count)*speed*contribution
    return total


def initial():
    values = []
    for left, right in [('0.35865', '0.35875'), ('0.64825', '0.64835'),
                        ('1.16655', '1.16665'), ('0.936965', '0.936975')]:
        coupling = Box(number(left).lo, number(right).hi)
        values.append(coupling*coupling/FACTOR)
    values[0] = number('5/3')*values[0]
    return values + [Box(number('0.127095').lo, number('0.127105').hi)/FACTOR, ZERO]


def decimal(token):
    require(re.fullmatch(r'[1-9][0-9]?(?:\.[0-9]{1,15})?', token), 'decimal syntax')
    return Fraction(token)


def verify():
    directory = ROOT/'submission'
    path = directory/'bracket.json'
    require(list(directory.iterdir()) == [path] and not path.is_symlink(), 'file set')
    data = path.read_bytes()
    require(len(data) <= 2048, 'size')
    pairs = json.loads(data.decode(), parse_float=decimal, parse_int=decimal,
                       object_pairs_hook=list)
    require(len(pairs) == 2 and data.lstrip().startswith(b'{'), 'object')
    bracket = dict(pairs)
    require(set(bracket) == {'log10_field', 'rg_time'}, 'keys')
    low, high = bracket['log10_field']
    start, stop = bracket['rg_time']
    require(all(type(value) is Fraction for value in (low, high, start, stop)), 'types')
    require(8 <= low < high <= 13 and 13 <= start < stop <= 24, 'ranges')
    require(high-low < Fraction(1, 2), 'record')
    state = initial()
    for segment, duration in enumerate((start, stop-start)):
        count = -(-8*duration // 1)
        step = number(duration/count)
        for index in range(count):
            state, tube, bounds = advance(state, step)
            if segment or effective(tube).lo <= 0:
                require(effective(tube, bounds).hi < 0, f'decrease at {segment}:{index}')
                if not segment:
                    require(effective(state).lo > 0, 'earlier positivity')
        field = (logarithm(number('173.35'))+number(start if not segment else stop)
                 - state[-1])/logarithm(number(10))
        quartic = effective(state)
        if not segment:
            require(quartic.lo > 0 and field.lo >= number(low).hi, 'left endpoint')
        else:
            require(quartic.hi < 0 and field.hi <= number(high).lo, 'right endpoint')
        print(f'{count} steps: F=[{quartic.lo},{quartic.hi}]/10^48; '
              f's=[{field.lo},{field.hi}]/10^48')
    width = (high-low)*10**15
    print(f'Certified width: 0.{int(width):015d} dex')


if __name__ == '__main__':
    verify()
