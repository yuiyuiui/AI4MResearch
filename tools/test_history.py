"""Regression tests for manuscript and Lean proof history."""
import tempfile
import unittest
from pathlib import Path

import build


class HistoryTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name)
        pdf = self.path / 'paper.pdf'
        proof = self.path / 'lean' / 'Solution.lean'
        proof.parent.mkdir()
        pdf.write_bytes(b'%PDF-1.7')
        proof.write_text('example : True := trivial\n', encoding='utf-8')
        self.base = 'https://github.com/owner/repo/blob/' + 'a' * 40 + '/'
        self.pdf = dict(change='First manuscript', url=self.base + 'paper.pdf', sha256=build.checksum(pdf))
        self.proof = dict(change='Lean 4 proof added', artifact='lean',
                          url=self.base + 'Solution.lean', sha256=build.checksum(proof))
        self.paper = dict(lean='Example', history=[self.pdf, self.proof])

    def test_proof_links(self):
        build.check_history_files(self.paper, self.path)
        raw = 'https://raw.githubusercontent.com/owner/repo/' + 'a' * 40 + '/Solution.lean'
        for markdown in (False, True):
            self.assertEqual(list(build.history_links(self.proof, markdown)),
                             [(self.proof['url'], 'Original Lean proof'), (raw, 'Raw source')])

    def test_reject_pdf_on_lean_event(self):
        self.proof.update(url=self.pdf['url'], sha256=self.pdf['sha256'])
        with self.assertRaises(ValueError):
            build.check_history_files(self.paper, self.path)
        del self.proof['artifact']
        with self.assertRaises(ValueError):
            build.check_history_files(self.paper, self.path)

    def test_reject_unpinned_github_url(self):
        self.proof['url'] = self.proof['url'].replace('a' * 40, 'main')
        with self.assertRaises(ValueError):
            build.check_history_files(self.paper, self.path)

    def test_hashes_are_independent(self):
        (self.path / 'paper.pdf').write_bytes(b'%PDF-1.7 new edition')
        with self.assertRaisesRegex(ValueError, 'Changed paper'):
            build.check_history_files(self.paper, self.path)
        self.paper['history'].append(dict(change='New edition', sha256=build.checksum(self.path / 'paper.pdf')))
        build.check_history_files(self.paper, self.path)
        self.proof['sha256'] = self.pdf['sha256']
        with self.assertRaisesRegex(ValueError, 'Lean proof'):
            build.check_history_files(self.paper, self.path)


if __name__ == '__main__':
    unittest.main()
