"""Exact DP for unordered partitions of 1..25 into five 5-sets of sum 65.
No known magic-square counts are used.
"""
from functools import lru_cache
from itertools import combinations

F = (1 << 25) - 1
blocks_by_element = [[] for _ in range(25)]
block_count = 0
for values in combinations(range(1, 26), 5):
    if sum(values) != 65:
        continue
    block_count += 1
    mask = sum(1 << (value - 1) for value in values)
    for value in values:
        blocks_by_element[value - 1].append(mask)

@lru_cache(maxsize=None)
def partitions(available):
    if not available:
        return 1
    first = (available & -available).bit_length() - 1
    return sum(
        partitions(available ^ block)
        for block in blocks_by_element[first]
        if (available & block) == block
    )

if __name__ == '__main__':
    result = partitions(F)
    print(f'Sum-65 five-element sets: {block_count:,}')
    print(f'Unordered partitions: {result:,}')
    print(f'Memoized states: {partitions.cache_info().currsize:,}')
