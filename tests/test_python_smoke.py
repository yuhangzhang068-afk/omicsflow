import json
from types import SimpleNamespace
from unittest import TestCase
from unittest.mock import patch
from scripts.python_smoke import probe,verify_distribution


class IsolatedSmoke(TestCase):
    def test_lock_mismatch_and_missing_origin(self):
        dist=SimpleNamespace(version='1.0',read_text=lambda key:None)
        self.assertFalse(verify_distribution(dist,'2.0',''))
        self.assertFalse(verify_distribution(dist,'','a'*40))
        url='https://github.com/o/r/archive/'+'a'*40+'.zip'
        dist.read_text=lambda key:json.dumps({'url':url})
        self.assertTrue(verify_distribution(dist,'','a'*40))
        self.assertFalse(verify_distribution(dist,'','b'*40))

    @patch('scripts.python_smoke.metadata.distribution')
    def test_per_import_outcomes(self,lookup):
        lookup.return_value.version='1'
        task=dict(package='test',version='1',commit='')
        self.assertEqual(probe(dict(task,imports='import sys')),'imported')
        self.assertEqual(probe(dict(task,imports='import os; print(1)')),'invalid import')
        self.assertEqual(probe(dict(task,imports='import unknown_component_xyz')),'missing module unknown_component_xyz')
        self.assertEqual(probe(dict(task,imports='from sys import missing_attribute_xyz')),'import error ImportError')
