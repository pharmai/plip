import multiprocessing
import unittest
from unittest.mock import patch

from plip.basic import config
from plip.basic import parallel


def read_worker_config(_):
    """Module-level function so spawn workers can import it."""
    return f"{config.OUTPATH}|{config.MODEL}|{config.PICS}"


def raise_worker_error(_):
    raise RuntimeError("worker failed")


class VisualizationConfigTests(unittest.TestCase):
    def test_config_is_restored_after_exception(self):
        with patch.object(config, "MODEL", 1):
            with self.assertRaisesRegex(RuntimeError, "worker failed"):
                parallel.run_with_config(
                    None,
                    function=raise_worker_error,
                    config_values={"MODEL": 3},
                )

            self.assertEqual(config.MODEL, 1)

    def test_config_reaches_spawn_workers(self):
        spawn_pool = multiprocessing.get_context("spawn").Pool
        values = {
            "OUTPATH": "/custom/output/",
            "MODEL": 3,
            "PICS": True,
        }

        # Exercise the existing parallel_fn using real spawn workers.
        with patch.object(parallel.multiprocessing, "Pool", spawn_pool):
            result = parallel.parallel_fn(parallel.run_with_config)(
                [None, None],
                processes=2,
                function=read_worker_config,
                config_values=values,
            )

        self.assertEqual(
            list(result),
            ["/custom/output/|3|True", "/custom/output/|3|True"],
        )


if __name__ == "__main__":
    unittest.main()

