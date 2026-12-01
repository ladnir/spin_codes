"""Fast artifact regression tests; no benchmarks or interval replay."""
import hashlib
from pathlib import Path
import re
import tempfile
import unittest

import reproduce


class ArtifactChecks(unittest.TestCase):
    def test_contained_path(self):
        self.assertEqual(reproduce.checked_path('paper/main.tex'), reproduce.ROOT / 'paper/main.tex')

    def test_escape_rejected(self):
        with self.assertRaises(ValueError):
            reproduce.checked_path('../outside')

    def test_manifest_authentication_rejects_changes(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'manifest.json'
            path.write_bytes(b'{}')
            digest = hashlib.sha256(b'{}').hexdigest()
            self.assertEqual(reproduce.authenticated_json(path, digest), {})
            path.write_bytes(b'{"changed": true}')
            with self.assertRaises(ValueError):
                reproduce.authenticated_json(path, digest)

    def test_asymptotic_pins(self):
        reproduce.check_asymptotic()

    def test_document_links(self):
        docs = [reproduce.ROOT / 'README.md', reproduce.ROOT / 'paper/README.md'] + \
            list((reproduce.ROOT / 'artifact').glob('*.md'))
        for doc in docs:
            for target in re.findall(r'\]\(([^)]+)\)', doc.read_text(encoding='utf-8')):
                if '://' in target or target.startswith('#'):
                    continue
                self.assertTrue((doc.parent / target.split('#')[0]).exists(), f'{doc}: {target}')


if __name__ == '__main__':
    unittest.main()
