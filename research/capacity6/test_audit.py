"""Small regression checks for corruption, edge direction and the strictness case."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from zipfile import ZipFile

from audit import BUNDLE, ROOT, maximal
from verify_expanded import edge_type, independent_masses, verify


class TestCertificates(unittest.TestCase):
    def test_moves(self):
        self.assertEqual(edge_type((1, 2), (0, 3), 1), 'cross_block')
        self.assertEqual(edge_type((2, 0, 1), (1, 1, 1), 2), 'upper_balance')
        self.assertEqual(edge_type((1, 2, 0), (1, 1, 1), 1), 'lower_balance')
        for u, v in [((0, 3), (1, 2)), ((1, 1, 1), (1, 2, 0)),
                     ((1, 2, 0), (1, 2, 0)), ((2, 0), (0, 2))]:
            with self.assertRaises(AssertionError):
                edge_type(u, v, 1)

    def test_small_maximal_support(self):
        for c in range(1, 5):
            for cut in range(1, 2*c+1):
                self.assertEqual(maximal(c, cut), independent_masses(c, 2*c+1, cut))

    def test_tampering(self):
        with ZipFile(BUNDLE) as archive, TemporaryDirectory() as tmp:
            raw = archive.read(ROOT + 'witnesses/expanded-6-12-1.json')
            path = Path(tmp) / 'case.json'
            path.write_bytes(raw)
            self.assertEqual(verify(path)['positive_transfers'], 507)
            for bad in [0, -1, True, 1.5, 39916801]:
                doc = json.loads(raw)
                doc['witness'][0][2] = bad
                path.write_text(json.dumps(doc))
                with self.assertRaises(AssertionError):
                    verify(path)
            doc = json.loads(raw)
            doc['witness'].pop()
            doc['result']['positive_transfers'] -= 1
            path.write_text(json.dumps(doc))
            with self.assertRaises(AssertionError):
                verify(path)


if __name__ == '__main__':
    unittest.main()
