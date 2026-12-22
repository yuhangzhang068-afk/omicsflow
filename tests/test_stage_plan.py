import unittest
from scripts.stage_plan import expand, stage_rows, render, PARITY, MODALITIES


class StagePlan(unittest.TestCase):
    def test_partition(self):
        self.assertEqual(expand('1-3,5'), [1,2,3,5])
        for bad in ('4-1','1-3,2','0','1,','2-2-2'):
            with self.assertRaises(ValueError):
                expand(bad)

    def test_registered(self):
        covered=set()
        for modality in MODALITIES:
            rows=stage_rows(modality)
            self.assertEqual([s['stage'] for s in rows], ['S'+str(i) for i in range(1,10)])
            self.assertEqual((PARITY/f'stages_{modality}.md').read_text(),render(modality,rows))
            for row in rows:
                self.assertTrue(row['paths'] and row['tools'] and row['deliverable'])
                self.assertTrue(all(p.endswith('README.md') for p in row['paths']))
                self.assertFalse(covered.intersection(row['items']))
                covered.update(row['items'])
        self.assertEqual(len(covered),336)
