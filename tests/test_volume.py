from pathlib import Path
import unittest
from scripts.omics_volume import verified_root


class ExternalVolume(unittest.TestCase):
    def test_fail_closed(self):
        volume='/mnt/omics-volume'
        item={'image-path':'/mnt/omics-bundle/OmicsEnv.sparsebundle',
              'system-entities':[{'mount-point':volume}]}
        self.assertEqual(verified_root({'images':[item]},True),Path(volume)/'omicsflow')
        for data,mounted in [({},False),({'images':[item]},False),
                             ({'images':[dict(item,**{'image-path':'other'})]},True),
                             ({'images':[dict(item,**{'system-entities':[]})]},True)]:
            with self.assertRaises(RuntimeError):
                verified_root(data,mounted)
