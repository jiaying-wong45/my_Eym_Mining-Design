"""Provide the Python 3.12 batching behavior in older benchmark environments."""

from itertools import islice


def batched(iterable, size):
    if size < 1:
        raise ValueError("batch size must be at least one")
    values = iter(iterable)
    while batch := tuple(islice(values, size)):
        yield batch
