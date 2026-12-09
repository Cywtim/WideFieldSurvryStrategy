"""Trial outputs cannot recreate directories under the official obs tree."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from wfst_strategy.period_io import _trial_destination

class TrialLayoutTests(unittest.TestCase):
    def test_official_tree_and_legacy_trial_destinations_are_rejected(self):
        with TemporaryDirectory() as tmp:
            root=Path(tmp);obs=root/'obs';source=obs/'261207'
            for destination in [obs,source,obs/'trials/new',obs/'misc/new']:
                with self.subTest(destination=destination):
                    with self.assertRaises(ValueError):_trial_destination(destination,source,obs)
            self.assertEqual(_trial_destination(root/'trials/new',source,obs),(root/'trials/new').resolve())
            self.assertEqual(_trial_destination(root/'external/new',source,obs),(root/'external/new').resolve())

    def test_symlink_cannot_redirect_trial_into_obs(self):
        with TemporaryDirectory() as tmp:
            root=Path(tmp);obs=root/'obs';obs.mkdir();link=root/'trials';link.symlink_to(obs,target_is_directory=True)
            with self.assertRaises(ValueError):_trial_destination(link/'new',root/'input',obs)
