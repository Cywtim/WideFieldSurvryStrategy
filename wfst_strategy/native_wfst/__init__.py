"""WFST's period scheduler. All telescope inputs belong to the calling project."""

from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import EarthLocation
from scipy.spatial import KDTree
from .time_reference import terrestrial_time


class RunInputs:
    """Read one prepared layout. Mutable queues and output paths are private to this run."""

    def __init__(self, directory, site, options):
        self.data = Path(directory).resolve(strict=True)
        self.auto = self.data / "auto"
        for folder in ("obs_seq_npy", "dailyupdate", "dailyimage"):
            (self.auto / folder).mkdir(parents=True, exist_ok=True)
        self.location = EarthLocation.from_geodetic(
            site["longitude_deg"] * u.deg, site["latitude_deg"] * u.deg, site["elevation_m"] * u.m
        )
        self.grid_dict = np.load(self.data / "grid_dict.npy")
        self.widths = np.load(self.data / "w_fov_changed.npy", allow_pickle=True).item()
        self.active = np.load(options.pop("act_set_file", self.data / "idset_galaxymask_DW_4.npy"))
        self.centers = np.load(
            options.pop("id_centers_2layer_file", self.data / "id_centers_2layer_DW_4.npy")
        )
        self.groups = np.load(
            options.pop("set_2layer_file", self.data / "set_2layer_DW_4.npy"), allow_pickle=True
        ).item()
        self.group_starts = np.load(
            options.pop("group_starts_file", self.data / "id_starts_2layer_DW_4.npy")
        )
        if set(self.groups) != set(range(len(self.centers))) or len(self.group_starts) != len(
            self.centers
        ):
            raise ValueError(
                "Group memberships, centers and starts must describe the same contiguous group IDs"
            )
        dh_count = int(options.get("DH_group_num", 4))
        self.wf_count = len(self.groups) - dh_count
        if not 0 <= dh_count <= len(self.groups):
            raise ValueError("DH_group_num exceeds the number of groups in the layout")
        self.tile_tree = KDTree(np.column_stack((self.grid_dict["ra"], self.grid_dict["dec"])))
        bands = set(options.get("band_order", {0: "r", 1: "g"}).values())
        bands.update(options.get("dh_filters") or ())
        bands.update((options.get("DH_band_order") or {}).values())
        self.list_file = {
            b: {
                "repair": [[], []],
                "repair_sci": [[], []],
                "new": [],
                "sci": [],
                "extra_radec": [[], []],
                "extra_target": [],
            }
            for b in bands
        }
        self.region = [[None, None], [None, None]]
        self.band_regions = {b: {} for b in bands}


def create_survey(prepared_data_dir, *, site, start_time, end_time, night=None, **options):
    """Construct a night in a prepared scratch directory using WFST Beijing time labels.

    Supply the observing date as YYYY-MM-DD when the start falls after midnight.
    The caller supplies the telescope site's geodetic coordinates in degrees and metres.
    """
    from .scheduler import AutoSurvey

    runtime = RunInputs(prepared_data_dir, site, options)
    with terrestrial_time():
        survey = AutoSurvey(runtime, start_time=start_time, end_time=end_time, **options)
    from astropy.time import Time

    survey.observing_date = (
        Time(str(night)) if night is not None else Time(survey.start_time.iso[:10])
    )
    return survey
