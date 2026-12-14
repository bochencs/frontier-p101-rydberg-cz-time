"""Check the half-time separator with integer arithmetic only."""

import json
from collections import defaultdict
from functools import lru_cache
from math import isqrt
from pathlib import Path


TICKS = 10**14
SCALE = 10**24
ROOT_DEN = 10**18
ROOT_LO = isqrt(2 * ROOT_DEN**2)


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def check_tree(value):
    if type(value) is list:
        for child in value:
            check_tree(child)
    else:
        require(type(value) is int, 'noninteger datum')


def monomial(row):
    require(len(row) == 8 and min(row) >= 0, 'bad exponents')
    return tuple(row)


def star(key):
    return key[4:] + key[:4]


def product(left, right):
    return tuple(first + second for first, second in zip(left, right))


@lru_cache(None)
def reduce_real(key):
    """Real monomial modulo the two sphere relations and conjugation."""
    for index in (0, 2):
        if key[index] and key[index + 4]:
            powers = list(key)
            powers[index] -= 1
            powers[index + 4] -= 1
            result = defaultdict(int, reduce_real(tuple(powers)))
            powers[index + 1] += 1
            powers[index + 5] += 1
            for term, weight in reduce_real(tuple(powers)).items():
                result[term] -= weight
            return dict(result)
    return {min(key, star(key)): 1}


def kernel(label, left, right):
    terms = defaultdict(int, reduce_real(product(star(left), right)))
    if label in (0, -1):
        sign = 1 if label == 0 else -1
        for term, weight in reduce_real(product(left, right)).items():
            terms[term] += sign * weight
    return tuple(terms.items())


def prepare(block):
    label, rows = block
    keys = list(map(monomial, rows))
    pairs = [(first, second, kernel(label, left, keys[second]))
             for first, left in enumerate(keys) for second in range(first + 1)]
    return len(keys), pairs


def subtract_squares(poly, blocks, factors, multiplier):
    require(len(blocks) == len(factors), 'wrong block count')
    for (size, pairs), matrix in zip(blocks, factors):
        require(len(matrix) == size and all(len(row) == size for row in matrix),
                'wrong factor shape')
        for first, second, terms in pairs:
            entry = sum(row[first] * row[second] for row in matrix)
            entry *= multiplier * (1 if first == second else 2)
            for term, weight in terms:
                poly[term] -= weight * entry


def derivative(key):
    for index, power in enumerate(key):
        if power:
            shifted = list(key)
            shifted[index] -= 1
            shifted[index ^ 1] += 1
            sign = 1 if index % 2 else -1
            for term, weight in reduce_real(tuple(shifted)).items():
                yield term, index % 4 >= 2, sign * power * weight


def residual(width, controls, node, keys, flows, blocks, factors):
    rational = defaultdict(int)
    radical = defaultdict(int)
    for column, key in enumerate(keys):
        value = controls[node][column]
        change = 0
        if node < 3:
            change += (3 - node) * (controls[node + 1][column] - value)
        if node > 0:
            change += node * (value - controls[node - 1][column])
        for term, weight in reduce_real(key).items():
            rational[term] += 2 * TICKS * change * weight
        for term, is_radical, weight in flows[column]:
            target = radical if is_radical else rational
            target[term] += width * value * weight
    subtract_squares(rational, blocks, factors, 2 * width)
    return sum(abs(ROOT_DEN * rational[key] + ROOT_LO * radical[key])
               + abs(radical[key]) for key in rational.keys() | radical.keys())


def main():
    data = json.loads(Path(__file__).with_name('certificate.json').read_bytes())
    check_tree(data)
    grid, raw_keys, raw_blocks, storage, squares = data
    count = len(grid) - 1
    require(grid[0] == 0 and 5 * grid[-1] == 19 * TICKS, 'bad endpoints')
    require(len(storage) == 3 * count + 1 and len(squares) == 4 * count,
            'wrong piece count')
    keys = list(map(monomial, raw_keys))
    require(all(len(row) == len(keys) for row in storage), 'wrong storage width')
    for key, terminal in zip(keys, storage[-1]):
        balance = [key[index] - key[index + 4] for index in range(4)]
        require(balance[0] + balance[1] + 2 * (balance[2] + balance[3]) == 0,
                'phase charge')
        require(balance[1] + balance[3] == 0, 'excitation charge')
        require(not terminal or (balance[2] + balance[3]) % 2 == 1, 'terminal parity')
    initial = sum(value for key, value in zip(keys, storage[0]) if not any(key[1::2]))
    flows = [tuple(derivative(key)) for key in keys]
    blocks = list(map(prepare, raw_blocks))
    error = 0
    for piece in range(count):
        width = grid[piece + 1] - grid[piece]
        require(width > 0, 'nonpositive interval')
        controls = storage[3 * piece:3 * piece + 4]
        for node in range(4):
            error += residual(width, controls, node, keys, flows, blocks,
                              squares[4 * piece + node])
    denominator = 8 * TICKS * ROOT_DEN
    margin = initial * denominator - error
    print('Half-horizon: 19/5')
    print('Pieces:', count, 'Storage monomials:', len(keys))
    print('Gram block sizes:', *(size for size, pairs in blocks))
    print('Initial numerator:', initial * denominator)
    print('Integrated residual upper numerator:', error)
    print('Margin numerator:', margin)
    print('Common denominator:', SCALE * denominator)
    require(margin > 0, 'no strict separation')
    print('PASS: exact CZ excluded through dimensionless time 38/5.')


if __name__ == '__main__':
    main()
