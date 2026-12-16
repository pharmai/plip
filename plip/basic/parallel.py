import itertools
import multiprocessing
from builtins import zip
from collections.abc import Callable, Iterable, Iterator
from functools import partial
from typing import Any, TypeVar

from numpy import asarray

T = TypeVar("T")
R = TypeVar("R")


class SubProcessError(Exception):
    def __init__(self, e: Exception, exitcode: int = 1) -> None:
        self.exitcode = exitcode
        super(SubProcessError, self).__init__(e)

    pass


def universal_worker(input_pair: tuple[Callable[..., R], T, dict[str, Any]]) -> R:
    """This is a wrapper function expecting a tiplet of function, single
       argument, dict of keyword arguments. The provided function is called
       with the appropriate arguments."""
    function, arg, kwargs = input_pair
    return function(arg, **kwargs)


def pool_args(
    function: Callable[..., R],
    sequence: Iterable[T],
    kwargs: dict[str, Any],
) -> Iterator[tuple[Callable[..., R], T, dict[str, Any]]]:
    """Return a single iterator of n elements of lists of length 3, given a sequence of len n."""
    return zip(itertools.repeat(function), sequence, itertools.repeat(kwargs))


def parallel_fn(f: Callable[..., R]) -> Callable[..., object]:
    """Simple wrapper function, returning a parallel version of the given function f.
       The function f must have one argument and may have an arbitray number of
       keyword arguments. """

    def simple_parallel(
        func: Callable[..., R],
        sequence: Iterable[T],
        **args: Any,
    ) -> object:
        """ f takes an element of sequence as input and the keyword args in **args"""
        if 'processes' in args:
            processes = args.get('processes')
            del args['processes']
        else:
            processes = multiprocessing.cpu_count()

        pool = multiprocessing.Pool(processes)  # depends on available cores

        result = pool.map_async(universal_worker, pool_args(func, sequence, args))
        pool.close()
        pool.join()
        cleaned = [x for x in result.get() if x is not None]  # getting results
        cleaned = asarray(cleaned)
        return cleaned

    return partial(simple_parallel, f)

def run_with_config(arg, function, config_values):
    """Run a worker function with the supplied PLIP configuration."""
    from plip.basic import config

    previous = {name: getattr(config, name) for name in config_values}
    try:
        for name, value in config_values.items():
            setattr(config, name, value)
        return function(arg)
    finally:
        for name, value in previous.items():
            setattr(config, name, value)
