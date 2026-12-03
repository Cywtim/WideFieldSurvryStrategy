"""Use Astropy's shipped Earth orientation predictions for offline observing nights."""

from contextlib import contextmanager
from functools import lru_cache
from astropy.utils import iers


@lru_cache(maxsize=1)
def _predictions():
    return iers.IERS_A.open(iers.IERS_A_FILE)


@contextmanager
def terrestrial_time():
    with iers.conf.set_temp("auto_download", False), iers.conf.set_temp("auto_max_age", None):
        with iers.earth_orientation_table.set(_predictions()):
            yield
