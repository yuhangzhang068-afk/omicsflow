import unittest
from pathlib import Path

import yaml


class Registry(unittest.TestCase):
    def test_template_bijection(self):
        ids = set()
        for file in Path("docs/parity").glob("items_*.yaml"):
            self.assertNotIn("STOP-POINT", file.read_text())
            registry = yaml.safe_load(file.read_text())
            root = Path("docs/readme_templates") / registry["modality"]
            items = {row["id"] for row in registry["items"]}
            self.assertTrue(items.isdisjoint(ids))
            self.assertEqual(len(items), len(registry["items"]))
            ids.update(items)
            self.assertEqual(items, {p.stem for p in root.glob("*.md")})
            for item in items:
                text = (root / (item + ".md")).read_text()
                self.assertNotIn("STOP-POINT", text)
                self.assertIn(item, text)
        self.assertGreaterEqual(len(ids), 336)

    def test_design_dimensions_and_counts(self):
        from scripts.floor_calc import compute_all
        floors = compute_all()
        for path in Path('docs/parity').glob('items_*.yaml'):
            reg = yaml.safe_load(path.read_text())
            design = reg['reference_design']
            samples = 3 if reg['modality']=='scrna' else 18
            self.assertEqual(samples, design['samples'])
            multiplicities = dict(global_=1, per_sample=samples, per_comparison=3,
                                  per_group=3, per_cluster=12)
            multiplicities['global'] = multiplicities.pop('global_')
            total = 0
            for item in reg['items']:
                m = multiplicities[item['multiplicity']]
                for key in ('feature_levels','value_forms'):
                    self.assertTrue(item[key])
                    self.assertEqual(len(set(item[key])), len(item[key]))
                    m *= len(item[key])
                self.assertGreaterEqual(item['base_files'],5)
                total += m * item['base_files']
            self.assertEqual(floors[reg['modality']]['formula']['files'], total)
