"""Regression tests for the public catalogue's status rules."""
import unittest

import build


def listing(name, state):
    return {'name': name, 'status': state, 'url': 'https://example.org/record'}


class StatusTests(unittest.TestCase):
    def setUp(self):
        self.aim = {'id': '001', 'pr': 1, 'statement': 'https://example.org/question',
                    'opened': '2026-01-01T00:00:00Z', 'status': 'AIM-Submitted'}
        self.other = listing('Example Archive', 'Example Archive-Submitted')
        self.preprint = listing('arXiv', 'Preprint')

    def states(self, paper):
        build.check_platforms([paper])
        return [state for state, _, _ in build.ranked_records(paper)]

    def test_priority(self):
        self.assertEqual(self.states({}), ['Posted'])
        paper = {'aim': self.aim}
        self.assertEqual(self.states(paper), ['AIM-Submitted'])
        paper['listings'] = [self.preprint]
        for state in ('AIM-Submitted', 'AIM-Partial', 'AIM-Solved'):
            if state != 'AIM-Submitted':
                self.aim.update(status=state, listing='https://example.org/result', merged='2026-01-03T00:00:00Z')
            self.assertEqual(self.states(paper), ['Preprint', state])
            for journal in ('Submitted', 'Under Review', 'Accepted', 'Published'):
                paper['journal'] = {'status': journal}
                self.assertEqual(self.states(paper), [journal, 'Preprint', state])
            del paper['journal']

    def test_issue_and_pr_backlinks(self):
        report = {k: v for k, v in self.aim.items() if k != 'pr'}
        issue = dict(report, issue=274)
        self.assertEqual(build.aim_report(self.aim), ('PR #1', build.AIM + '1'))
        self.assertEqual(build.aim_report(issue), ('Issue #274', build.ISSUES + '274'))
        self.assertEqual(self.states({'aim': issue}), ['AIM-Submitted'])
        self.assertEqual(next(build.ranked_records({'aim': issue}))[1], build.ISSUES + '274')
        body = build.record_links({'aim': issue}, 'AIM-Submitted')
        self.assertIn('Issue #274', body)
        self.assertNotIn('/pull/', body)
        for bad in (report, dict(issue, pr=1), dict(issue, issue=0), dict(issue, issue=True)):
            with self.assertRaises(ValueError):
                self.states({'aim': bad})

    def test_other_first_platform(self):
        for status in ('Example Archive-Submitted', 'Example Archive-Solved', 'Example Archive-Partial'):
            self.other['status'] = status
            self.assertEqual(self.states({'listings': [self.other]}), [status])
            for entries in ([self.other, self.preprint], [self.preprint, self.other]):
                self.assertEqual(self.states({'listings': entries}), ['Preprint', status])

    def test_reject_mirrors(self):
        for papers in ([{'aim': self.aim, 'listings': [self.other]}],
                       [{'listings': [self.other, listing('Mirror', 'Mirror-Solved')]}],
                       [{'aim': self.aim}, {'listings': [self.other]}]):
            with self.assertRaises(ValueError):
                build.check_platforms(papers)

    def test_reject_misplaced_or_unqualified_states(self):
        for paper in ({'status': 'Posted'}, {'aim': dict(self.aim, status='Submitted')},
                      {'aim': dict(self.aim, status='AIM-Solved')},
                      {'listings': [listing('Hexagon', 'Accepted')]},
                      {'listings': [listing('Example', 'Other-Solved')]},
                      {'journal': {'status': 'Preprint'}}):
            with self.assertRaises(ValueError):
                self.states(paper)

    def test_multipart_and_qualification(self):
        common = {'model': 'Example', 'title': 'Example', 'keywords': [], 'question': 'Question',
                  'abstract': 'Abstract', 'history': [{'date': '2026-01-01'}]}
        papers = [dict(common, aim=self.aim, qualification='Conditional result', journal={'status': 'Published'}),
                  dict(common, aim=dict(self.aim, pr=2))]
        build.check_platforms(papers)
        work = {'slug': 'example', 'area': 'Analysis', 'papers': papers}
        page = build.home([work], '', [], [])
        self.assertIn('>Published</span>', page)
        self.assertIn('>Conditional</span>', page)
        self.assertIn('>AIM-Submitted</span>', page)
        self.assertEqual(page.count('class="paper-row"'), 2)


if __name__ == '__main__':
    unittest.main()
