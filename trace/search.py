import sys
from fractions import Fraction
from mpmath import mp, iv

sys.path.insert(0, sys.argv[1])
from check import RunningCouplings, MAX_STEP, as_interval

iv.dps = 35
mp.dps = 32
model = RunningCouplings()
scale = 10**15

def solve(initial, origin, guess, upper):
    def evaluate(time):
        duration = Fraction(str(time)) - origin
        count = -(-duration // MAX_STEP)
        step = as_interval(duration / count)
        state = initial
        for index in range(count):
            state = model.advance(state, step)[0]
        effective = model.effective(state)
        value = mp.mpf(effective.b if upper else effective.a)
        print(count, time, value, flush=True)
        return value, state

    previous = mp.mpf(guess)
    last = evaluate(previous)[0]
    current = previous + last / mp.mpf('0.00001')
    while True:
        value, state = evaluate(current)
        if abs(value) < mp.mpf('1e-25'):
            break
        previous, last, current = current, value, current - value * (current - previous) / (value - last)
    rounding = mp.ceil if upper else mp.floor
    time = Fraction(int(rounding(current * scale)), scale)
    value, state = evaluate(mp.mpf(time.numerator) / time.denominator)
    field = model.field_log(time, state)
    print('field', field, 'effective', model.effective(state), flush=True)
    return time, state, int(rounding(mp.mpf(field.b if upper else field.a) * scale))

left, state, low = solve(model.initial_state(), 0, '19.54', False)
right, _, high = solve(state, left, '19.68', True)
def fmt(number):
    return f'{number // scale}.{number % scale:015d}'
print('{"log10_field":[%s,%s],"rg_time":[%s,%s]}' % tuple(map(fmt, [low, high, int(left*scale), int(right*scale)])))
