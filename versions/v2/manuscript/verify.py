"""Check the binary monoid and the graph comparisons for small binary rings."""

from itertools import permutations, product


def matrix(*positions):
    return tuple(int((row, col) in positions)
                 for row, col in product(range(1, 4), repeat=2))


def multiply(left, right):
    return tuple(sum(left[3 * row + mid] * right[3 * mid + col]
                     for mid in range(3)) % 2
                 for row, col in product(range(3), repeat=2))


matrices = {
    '0': matrix(),
    'I': matrix((1, 1), (2, 2), (3, 3)),
    'x': matrix((1, 1), (2, 2)),
    'y': matrix((2, 3), (3, 3)),
    't': matrix((1, 1), (1, 3)),
    'a': matrix((2, 3)),
    'b': matrix((1, 3)),
    'c': matrix((1, 1)),
}
labels = tuple(matrices)
reverse = {value: label for label, value in matrices.items()}
assert len(reverse) == 8
table = {(left, right): reverse[multiply(matrices[left], matrices[right])]
         for left, right in product(labels, repeat=2)}
expected = ('00000000', '0Ixytabc', '0xxatabc', '0y0y0000',
            '0tcbt0bc', '0a0a0000', '0b0b0000', '0cc0t0bc')
assert tuple(''.join(table[left, right] for right in labels) for left in labels) == expected


def digraphs(operation):
    vertices = {label for label in labels if label != '0' and any(
        witness != '0' and '0' in (operation[label, witness], operation[witness, label])
        for witness in labels)}

    def has_witness(left, right):
        both = operation[left, right]
        return any((operation[witness, both] == '0' and
                    '0' not in (operation[witness, left], operation[witness, right])) or
                   (operation[both, witness] == '0' and
                    '0' not in (operation[left, witness], operation[right, witness]))
                   for witness in labels)

    ordinary = {pair for pair in permutations(vertices, 2) if operation[pair] == '0'}
    annihilator = {(left, right) for left, right in permutations(vertices, 2)
                   if has_witness(left, right)}
    return vertices, ordinary, annihilator


vertices, ordinary, annihilator = digraphs(table)
op_vertices, op_ordinary, op_annihilator = digraphs({
    (left, right): table[right, left] for left, right in table})
assert op_vertices == vertices == set('xytabc')
assert op_ordinary == {(right, left) for left, right in ordinary}
assert op_annihilator == {(right, left) for left, right in annihilator}
assert ('y', 'x') in ordinary and not any(left == 'x' for left, _ in ordinary)
assert ('x', 'y') in op_ordinary and not any(right == 'x' for _, right in op_ordinary)
assert {('x', 'y'), ('y', 'x')} <= annihilator & op_annihilator
assert (table['x', 'y'], table['t', 'a'], table['t', 'x'], table['t', 'y']) == ('a', '0', 'c', 'b')
assert ordinary < annihilator

print(f"{len(table)} ordered products; vertices: {', '.join(sorted(vertices))}.")
print(f'{len(ordinary)} ordinary arcs and {len(annihilator)} annihilator arcs; both digraphs reverse in the opposite monoid.')
print('x is a sink in the ordinary digraph and a source in its opposite; it has both arc directions in each annihilator digraph.')


def binary_matrix_products(size):
    entries = tuple(product((0, 1), repeat=size * size))
    indices = {entry: index for index, entry in enumerate(entries)}
    return tuple(tuple(indices[tuple(
        sum(left[row * size + mid] * right[mid * size + col]
            for mid in range(size)) % 2
        for row, col in product(range(size), repeat=2))]
        for right in entries) for left in entries)


def compare_graphs(factors):
    elements = tuple(product(*(range(len(factor)) for factor in factors)))
    indices = {element: index for index, element in enumerate(elements)}
    products = tuple(tuple(indices[tuple(
        factor[left_entry][right_entry] for factor, left_entry, right_entry
        in zip(factors, left, right))] for right in elements) for left in elements)
    left_ann = [set() for _ in elements]
    right_ann = [set() for _ in elements]
    for left, row in enumerate(products):
        for right, result in enumerate(row):
            if result == 0:
                right_ann[left].add(right)
                left_ann[right].add(left)
    vertices = tuple(index for index in range(1, len(elements))
                     if len(left_ann[index] | right_ann[index]) > 1)
    powers = {}
    for index in vertices:
        nonzero = set()
        power = index
        while power and power not in nonzero:
            nonzero.add(power)
            power = products[power][index]
        powers[index] = nonzero

    ordinary, extended, annihilator = set(), set(), set()
    for left, right in permutations(vertices, 2):
        result = products[left][right]
        if result == 0:
            ordinary.add((left, right))
        if any(not products[left_power][right_power]
               for left_power, right_power in product(powers[left], powers[right])):
            extended.add((left, right))
        if (left_ann[result] - left_ann[left] - left_ann[right]
                or right_ann[result] - right_ann[left] - right_ann[right]):
            annihilator.add((left, right))
    assert ordinary <= extended and ordinary <= annihilator
    return len(vertices), len(ordinary), len(extended), len(annihilator), ordinary == annihilator, extended <= annihilator


field = binary_matrix_products(1)
two_by_two = binary_matrix_products(2)
three_by_three = binary_matrix_products(3)
for description, factors, expected_equality, expected_inclusion in (
        ('F2', (field,), True, True),
        ('F2^2', (field, field), True, True),
        ('F2^3', (field, field, field), False, True),
        ('M2(F2)', (two_by_two,), True, True),
        ('M2(F2) x F2', (two_by_two, field), False, True),
        ('M2(F2) x M2(F2)', (two_by_two, two_by_two), False, False),
        ('M3(F2)', (three_by_three,), False, False)):
    count, ordinary_count, extended_count, annihilator_count, equality, inclusion = compare_graphs(factors)
    assert (equality, inclusion) == (expected_equality, expected_inclusion)
    print(f'{description}: {count} vertices, {ordinary_count} ordinary arcs, '
          f'{extended_count} extended arcs, {annihilator_count} annihilator arcs. '
          f'Ordinary equality: {equality}. Extended inclusion: {inclusion}.')
