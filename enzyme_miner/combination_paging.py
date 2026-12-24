"""Page the exact bottleneck order without sorting the whole Cartesian product."""

from bisect import bisect_left, bisect_right
from functools import lru_cache
import heapq
from itertools import islice, product
from math import isfinite, prod
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from .review import combination_row


MAX_BAND_ROWS = 1_600_000
MAX_BAND_BYTES = 48 * 1024 * 1024
RUN_ROWS = 200_000


@lru_cache(maxsize=8)
def _band_index(signature):
    scores = tuple(tuple(-score for score, _ in group) for group in signature)
    if any(not isfinite(value) for group in signature for pair in group for value in pair):
        raise ValueError("Combination scores and coverage must be finite")
    if any(any(left > right for left, right in zip(group, group[1:])) for group in scores):
        raise ValueError("Combination pools must be ordered by descending member score")
    bands, ends = [], []
    for score in sorted(set().union(*scores)):
        above = tuple(bisect_left(group, score) for group in scores)
        eligible = tuple(bisect_right(group, score) for group in scores)
        first, last = prod(above), prod(eligible)
        if first != last:
            bands.append((-score, above, eligible))
            ends.append(last)
    return tuple(bands), tuple(ends)


def _positions(above, eligible):
    # Assign the tuple to the first stage that has the band's bottleneck score.
    for stage, (lower, upper) in enumerate(zip(above, eligible, strict=True)):
        if lower < upper:
            yield from product(*(range(above[i]) if i < stage else range(lower, upper) if i == stage
                                 else range(eligible[i]) for i in range(len(eligible))))


def _entries(signature, positions):
    for indices in positions:
        values = [group[index] for group, index in zip(signature, indices, strict=True)]
        # Use the same ordered Python sums as review.ranked_combinations.
        yield (-sum(score for score, _ in values), -sum(coverage for _, coverage in values), *indices)


def _dtype(eligible):
    position_type = np.min_scalar_type(max(eligible) - 1)
    return np.dtype([("score", np.float64), ("coverage", np.float64),
                     *((f"p{i}", position_type) for i in range(len(eligible)))])


def _order(entries):
    return np.lexsort(tuple(entries[name] for name in reversed(entries.dtype.names)))


@lru_cache(maxsize=4)
def _sorted_band(signature, above, eligible):
    rows = np.fromiter(_entries(signature, _positions(above, eligible)), _dtype(eligible),
                       count=prod(eligible) - prod(above))
    order = _order(rows)
    positions = np.column_stack([rows[name][order] for name in rows.dtype.names[2:]])
    positions.setflags(write=False)
    return positions


def _merge_runs(paths, start, stop, *, reverse):
    arrays = [np.load(path, mmap_mode="r", allow_pickle=False) for path in paths]

    def read(array):
        for row in array[::-1] if reverse else array:
            yield row.tolist()

    rows = heapq.merge(*(read(array) for array in arrays), reverse=reverse)
    page = [row[2:] for row in islice(rows, start, stop)]
    return page[::-1] if reverse else page


def _external_band_page(signature, above, eligible, start, stop):
    count = prod(eligible) - prod(above)
    stack = _entries(signature, _positions(above, eligible))
    dtype = _dtype(eligible)
    run_size = min(RUN_ROWS, max(1, MAX_BAND_BYTES // dtype.itemsize))
    with TemporaryDirectory(prefix="combination-ranking-") as temporary:
        paths = []
        for offset in range(0, count, run_size):
            length = min(run_size, count - offset)
            rows = np.fromiter(islice(stack, length), dtype, count=length)
            path = Path(temporary) / f"run-{len(paths)}.npy"
            np.save(path, rows[_order(rows)], allow_pickle=False)
            paths.append(path)
        if count - stop < start:
            return _merge_runs(paths, count - stop, count - start, reverse=True)
        return _merge_runs(paths, start, stop, reverse=False)


def _unpack(ordinal, lengths):
    positions = []
    for length in reversed(lengths):
        ordinal, index = divmod(ordinal, length)
        positions.append(index)
    return tuple(reversed(positions))


def bottleneck_page(pools, start, limit):
    """Return up to ``limit`` ranked combinations from the zero-based ordinal ``start``."""
    if type(start) is not int or type(limit) is not int or start < 0 or limit < 0:
        raise ValueError("Combination start and limit must be nonnegative integers")
    pools = tuple(pools)
    lengths = tuple(map(len, pools))
    if not limit or not lengths or 0 in lengths or start >= prod(lengths):
        return []
    signature = tuple(tuple((member["score"], member["coverage"]) for member in pool) for pool in pools)
    bands, ends = _band_index(signature)
    end = min(start + limit, ends[-1])
    page = []

    def append(positions, score):
        members = [pool[index] for pool, index in zip(pools, positions, strict=True)]
        page.append(combination_row(members, sum(row["score"] for row in members),
                                    sum(row["coverage"] for row in members), weakest=score))

    if all(all(value == group[0] for value in group) for group in signature):
        for index in range(start, end):
            append(_unpack(index, lengths), bands[0][0])
        return page

    band_index = bisect_right(ends, start)
    while start < end:
        score, above, eligible = bands[band_index]
        first = ends[band_index - 1] if band_index else 0
        last = ends[band_index]
        lower, upper = start - first, min(last, end) - first
        count = last - first
        if count <= MAX_BAND_ROWS and count * _dtype(eligible).itemsize <= MAX_BAND_BYTES:
            positions = _sorted_band(signature, above, eligible)[lower:upper]
        else:
            positions = _external_band_page(signature, above, eligible, lower, upper)
        for position in positions:
            append(position, score)
        start = last
        band_index += 1
    return page
