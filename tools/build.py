"""Generate the public catalogue. Python 3.10+ standard library, no network."""
from __future__ import annotations
import argparse
import hashlib
import html
import json
import re
import xml.etree.ElementTree as ET
from datetime import date, datetime, timedelta, timezone
from pathlib import Path
from urllib.parse import urlparse

ROOT = Path(__file__).resolve().parents[1]
SITE = 'https://yuiyuiui.github.io/AI4MResearch/'
REPO = 'https://github.com/yuiyuiui/AI4MResearch'
AIM = 'https://github.com/MColbrook/AIM/pull/'
ISSUES = 'https://github.com/MColbrook/AIM/issues/'
AUTHOR = 'Kaiwen Jin'
EMAIL = 'yui.ui.siki@gmail.com'
INTRO = ('I developed Azusa, a research agent for applied and computational mathematics, '
         'and Tsumugi, a long-term learning system. I use them together to investigate open '
         'problems in mathematics, especially in applied and computational mathematics. '
         'This collection brings together my AI-assisted research.')
TZ = timezone(timedelta(hours=8))
SLUG = re.compile(r'[a-z0-9]+(?:-[a-z0-9]+)*')
JOURNAL_STATES = ('Submitted', 'Under Review', 'Accepted', 'Published')
esc = html.escape


def require(value, reason):
    if not value:
        raise ValueError(reason)


def text(value):
    return ' '.join(value.split())


def first(p):
    return p['history'][0]['date']


def title(w):
    return w.get('title', w['papers'][0]['title'])


def md(s):
    return s.replace('|', r'\|').replace('[', r'\[').replace(']', r'\]').replace('\n', ' ')


def link(url, label, kind=''):
    return f'<a class="{kind}" href="{esc(url)}">{esc(label)}</a>'


def sub(p):
    return p['part'] + '/' if p.get('part') else ''


def plain(a):
    return text(html.unescape(re.sub('<[^>]*>', '', re.sub(
        r'<annotation\b.*?</annotation>', '', a, flags=re.S))))


def abstract(a):
    # Plain text by default. Imported expressions may contain native MathML.
    parts = re.split(r'(<math\b.*?</math>)', a, flags=re.S)
    for i, part in enumerate(parts):
        if i % 2 == 0:
            parts[i] = esc(html.unescape(part))
            continue
        tree = ET.fromstring(part)
        for el in tree.iter():
            tag = el.tag.removeprefix('{http://www.w3.org/1998/Math/MathML}')
            require(tag in 'math mi mo mn mrow msub msup msubsup mfrac msqrt mover munderover mspace semantics annotation'.split(), tag)
            require(set(el.attrib) <= set('display encoding accent form stretchy minsize maxsize width mathvariant movablelimits lspace rspace fence separator linethickness'.split()), str(el.attrib))
    return ''.join(parts)


def checksum(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


def verify_url(s):
    u = urlparse(s)
    require(u.scheme == 'https' and u.hostname and not u.username and not u.password
            and not re.search(r'[\s<>"\x00-\x1f]', s), f'Invalid public URL {s}')


def problem_states(platform):
    return (platform + '-Submitted', platform + '-Solved', platform + '-Partial')


def aim_report(aim):
    """AIM numbers share a namespace. Preserve the actual report type and URL."""
    require(('issue' in aim) != ('pr' in aim), 'Choose exactly one AIM Issue or PR')
    kind, base = ('Issue', ISSUES) if 'issue' in aim else ('PR', AIM)
    number = aim.get('issue', aim.get('pr'))
    require(type(number) is int and number > 0, 'Check the AIM report number')
    return f'{kind} #{number}', base + str(number)


def ranked_records(p):
    """Yield the paper's stored statuses and evidence in display order."""
    journal = p.get('journal')
    if journal:
        yield journal['status'], journal.get('url', ''), journal.get('name', '')
    listings = p.get('listings', [])
    for item in listings:
        if item['status'] == 'Preprint':
            yield item['status'], item['url'], reference(item)
    aim = p.get('aim')
    if aim:
        yield aim['status'], aim.get('listing', aim_report(aim)[1]), ''
    for item in listings:
        if item['status'] != 'Preprint':
            yield item['status'], item['url'], ''
    if not (journal or aim or listings):
        yield 'Posted', '', ''


def reference(item):
    return item['name'] + (f' {item["id"]}' if 'id' in item else '')


def problem_refs(p, include_preprints=True):
    if p.get('aim'):
        yield 'AIM', p['aim']['id']
    for item in p.get('listings', []):
        if include_preprints or item['status'] != 'Preprint':
            yield item['name'], str(item.get('id', ''))


def listing_label(item):
    if item['status'] == 'Preprint':
        return reference(item) + ' · Preprint'
    return item['status'] + (f' · #{item["id"]}' if 'id' in item else '')


def public_events(p):
    # A repository posting is a public event, not a change to the local PDF.
    events = list(p['history'])
    for item in p.get('listings', []):
        if 'posted' in item:
            stamp = datetime.fromisoformat(item['posted'].replace('Z', '+00:00'))
            events.append({'date': stamp.astimezone(TZ).date().isoformat(), 'utc': item['posted'],
                           'change': listing_label(item), 'listing': item['url']})
    return sorted(events, key=lambda event: (event['date'], event.get('utc', '')))


def check_platforms(papers):
    platforms = set()
    for p in papers:
        require('status' not in p, 'Set the status on the platform record only')
        if 'journal' in p:
            journal = p['journal']
            require(isinstance(journal, dict) and journal.get('status') in JOURNAL_STATES, 'Check journal status')
            if 'name' in journal:
                require(journal['name'].strip().casefold() not in ('', 'aim', 'hexagon', 'arxiv'), 'Check journal name')
            if 'url' in journal:
                verify_url(journal['url'])
        if 'aim' in p:
            aim = p['aim']
            platforms.add('AIM')
            aim_report(aim)
            require(aim['status'] in problem_states('AIM') and aim['id'].isdigit()
                    and aim.get('opened'), 'Check AIM record')
            if aim['status'] != 'AIM-Submitted':
                require(aim.get('listing') and aim.get('merged'), 'Add the AIM listing and merge date')
            verify_url(aim['statement'])
            for key in ('archive', 'listing'):
                if aim.get(key):
                    verify_url(aim[key])
        has_problem = 'aim' in p
        for item in p.get('listings', []):
            for key in ('name', 'status'):
                require(isinstance(item.get(key), str) and item[key].strip(), 'Missing listing ' + key)
            name = item['name']
            require(name == name.strip() and name.casefold() != 'aim', 'Use the aim field for AIM and trim platform names')
            if item['status'] != 'Preprint':
                require(name.casefold() not in ('hexagon', 'arxiv') and item['status'] in problem_states(name),
                        'Use Preprint or the exact platform name with -Submitted, -Solved or -Partial')
                require(not has_problem, 'Keep only the first problem platform for each paper')
                platforms.add(name)
                has_problem = True
            if 'posted' in item:
                require(item['posted'].endswith('Z'), 'Use a UTC posting timestamp ending in Z')
                stamp = datetime.fromisoformat(item['posted'][:-1] + '+00:00')
                require(stamp <= datetime.now(timezone.utc), 'Check the public posting time')
            if 'id' in item:
                number = item['id']
                require((isinstance(number, str) and number.strip()) or (type(number) is int and number >= 0),
                        'Use a nonempty problem identifier or omit id')
            verify_url(item['url'])
    require(len(platforms) <= 1, 'Use only the first problem platform across all parts')


def check_history_files(p, path):
    """Check the latest version of each file independently."""
    pdf_hash = lean_hash = None
    for h in p['history']:
        url = urlparse(h.get('url', ''))
        if h.get('artifact') == 'lean':
            require(p.get('lean') and url.path.endswith('.lean'), 'Link the original Lean proof file')
            if url.hostname == 'github.com':
                require(re.fullmatch(r'/[^/]+/[^/]+/blob/[0-9a-f]{40}/.+\.lean', url.path),
                        'Use the Lean file permalink at the original commit')
            require(re.fullmatch(r'[0-9a-f]{64}', h.get('sha256', '')), 'Add the Lean file SHA-256')
            lean_hash = h['sha256']
        else:
            require(not url.path.endswith('.lean') and not re.search(r'\bLean(?:\s*4)? proof\b', h['change'], re.I),
                    'Set artifact to lean for Lean proof history')
            pdf_hash = h.get('current_pdf_sha256', h.get('sha256', pdf_hash))
    if pdf_hash:
        require(checksum(path / 'paper.pdf') == pdf_hash, 'Changed paper requires a new history entry')
    if lean_hash:
        require(checksum(path / 'lean' / 'Solution.lean') == lean_hash, 'Lean proof SHA-256 mismatch')


def check(w, directory):
    require(SLUG.fullmatch(directory.name), 'Use a permanent lowercase slug')
    require('status' not in w, 'Set the status on each paper’s platform record')
    require('featured' not in w, 'Set featured on individual papers only')
    require(w['area'].strip() and w['papers'], 'Missing subject or manuscript')
    multi = len(w['papers']) > 1
    require(not multi or w.get('title'), 'A collection needs a title')
    folders = set()
    check_platforms(w['papers'])
    for p in w['papers']:
        require(isinstance(p.get('featured', False), bool), 'Use true or false for featured')
        part = p.get('part', '')
        require((multi and SLUG.fullmatch(part)) or (not multi and not part), 'Invalid part')
        require(part not in folders, 'Duplicate part')
        folders.add(part)
        path = directory / part
        for key in ('title', 'question', 'abstract', 'model'):
            require(p[key].strip(), 'Missing ' + key)
        require(isinstance(p['keywords'], list) and all(isinstance(k, str) for k in p['keywords']), 'Use a keyword list')
        require(p['history'], 'Add a public record')
        previous = ''
        for h in p['history']:
            day = date.fromisoformat(h['date'])
            require(h['date'] >= previous and day <= datetime.now(TZ).date() and h['change'], 'Check version dates')
            previous = h['date']
            if 'utc' in h:
                stamp = datetime.fromisoformat(h['utc'].replace('Z', '+00:00'))
                require(stamp.astimezone(TZ).date() == day, 'Public event date mismatch')
            for key in ('url', 'activity'):
                if h.get(key):
                    verify_url(h[key])
        if 'reference' in p:
            verify_url(p['reference'])
        pdf = path / 'paper.pdf'
        require(pdf.read_bytes().startswith(b'%PDF-'), 'Missing or invalid paper.pdf')
        if p.get('source'):
            f = (path / 'source' / p['source']).resolve()
            require(f.is_relative_to(path / 'source') and f.is_file(), 'Missing source')
        if p.get('lean'):
            for name in ('Solution.lean', 'lean-toolchain', 'lakefile.toml', 'lake-manifest.json', 'Check.lean'):
                require((path / 'lean' / name).is_file(), 'Incomplete Lean package')
        check_history_files(p, path)
        abstract(p['abstract'])


def read():
    works = []
    seen = set()
    for folder in sorted((ROOT / 'papers').iterdir()):
        if not folder.is_dir():
            continue
        try:
            w = json.loads((folder / 'record.json').read_text(encoding='utf-8'))
            check(w, folder)
            for p in w['papers']:
                if 'aim' in p:
                    n = p['aim'].get('issue', p['aim'].get('pr'))
                    require(n not in seen, f'Duplicate AIM report {n}')
                    seen.add(n)
            w['slug'] = folder.name
            works.append(w)
        except Exception as e:
            raise ValueError(f'{folder.name} — {e}') from e
    return sorted(works, key=lambda w: min(first(p) for p in w['papers']), reverse=True)


def page(path, heading, description, body, paper=None):
    base = '../' * path.count('/')
    url = SITE + path
    author = AUTHOR
    tags = {'description': description, 'author': author}
    script = ''
    if paper:
        p = paper
        tags.update(citation_title=p['title'], citation_author=author,
                    citation_publication_date=first(p).replace('-', '/'),
                    citation_pdf_url=url + 'paper.pdf', citation_abstract_html_url=url,
                    citation_language='en', citation_keywords=', '.join(p['keywords']))
        data = {'@context': 'https://schema.org', '@type': 'ScholarlyArticle',
                'headline': p['title'], 'author': {'@type': 'Person', 'name': author},
                'datePublished': first(p), 'dateModified': p['history'][-1]['date'],
                'abstract': plain(p['abstract']), 'keywords': p['keywords'], 'url': url,
                'encoding': {'@type': 'MediaObject', 'encodingFormat': 'application/pdf',
                             'contentUrl': url + 'paper.pdf'}}
        schema = json.dumps(data, ensure_ascii=False).replace('<', r'\u003c')
        script = f'<script type="application/ld+json">{schema}</script>'
    elif not path:
        version = checksum(ROOT / 'site/search.js')[:12]
        script = f'<script defer src="site/search.js?v={version}"></script>'
    meta = '\n'.join(f'<meta name="{k}" content="{esc(v)}">' for k, v in tags.items())
    nav = ''
    return f'''<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>{esc(heading)} · AI4MResearch</title>
<link rel="canonical" href="{esc(url)}">
<link rel="icon" href="{base}site/mark.svg" type="image/svg+xml">
<link rel="stylesheet" href="{base}site/style.css">
<meta property="og:title" content="{esc(heading)}">
<meta property="og:description" content="{esc(description)}">
<meta property="og:url" content="{esc(url)}">
{meta}
{script}
</head>
<body>
<header><nav class="wrap"><a href="{base or './'}" class="brand"><img alt="" src="{base}site/mark.svg" width="32" height="32">AI4MResearch</a>
{nav}{link(REPO, 'GitHub ↗')}</nav></header>
{body}
<footer class="wrap"><span>{AUTHOR} · AI4MResearch</span>{link(REPO, 'Repository ↗')}</footer>
</body></html>
'''


def bibtex(p, path):
    key = 'Jin' + first(p)[:4] + ''.join(x.capitalize() for x in path[7:].split('-'))[:40]
    key = re.sub('[^a-zA-Z0-9]', '', key) + ''.join(x.capitalize() for x in p.get('part','').split('-'))
    name = re.sub(r'([&%#_$])', r'\\\1', p['title'])
    return f'''@misc{{{key},
  author = {{Jin, Kaiwen}},
  title = {{{{{name}}}}},
  year = {{{first(p)[:4]}}},
  date = {{{first(p)}}},
  howpublished = {{AI4MResearch preprint}},
  url = {{{SITE + path}}}
}}
'''


def history_links(h, markdown=False):
    url = h.get('url')
    if not url:
        return
    if h.get('artifact') == 'lean':
        yield url, 'Original Lean proof'
        # GitHub cannot preview large proofs. Keep the raw link pinned to the same commit.
        parsed = urlparse(url)
        if parsed.hostname == 'github.com':
            _, owner, repo, _, source = parsed.path.split('/', 4)
            yield f'https://raw.githubusercontent.com/{owner}/{repo}/{source}', 'Raw source'
    elif markdown:
        yield url, 'Original'
    else:
        yield url, 'File history' if '/commits/' in url else 'Original file' if 'sha256' in h else 'Materials'


def history(p):
    out = []
    for h in public_events(p):
        if 'listing' in h:
            out.append(f'<li><time>{h["date"]}</time><div><b>{link(h["listing"], h["change"])}</b><small>{esc(h["utc"])}</small></div></li>')
            continue
        links = [link(url, label) for url, label in history_links(h)]
        if h.get('activity'):
            links.append(link(h['activity'], 'GitHub event ' + str(h['event'])))
        if h.get('pr'):
            links.append(link(AIM + str(h['pr']), 'PR #' + str(h['pr'])))
        stamp = f'<small>{esc(h["utc"])}</small>' if h.get('utc') else ''
        hashline = f'<small>SHA-256 · {h["sha256"]}</small>' if 'sha256' in h else ''
        out.append(f'<li><time>{h["date"]}</time><div><b>{esc(h["change"])}</b>{stamp}<div class="links">{"".join(links)}</div>{hashline}</div></li>')
    return ''.join(out)


def record_links(p, primary):
    links = []
    a = p.get('aim')
    if a:
        label, url = aim_report(a)
        label += ' · opened ' + a['opened'][:10] + ' UTC'
        if not a.get('listing') and a['status'] != primary:
            label = a['status'] + ' · ' + label
        links += [link(a['statement'], 'AIM ' + a['id'] + ' · original question'),
                  link(url, label)]
        if a.get('listing') and a['status'] != primary:
            links += [link(a['listing'], a['status'])]
        if a.get('archive'):
            links += [link(a['archive'], 'Submission files')]
    links += [link(x['url'], listing_label(x)) for x in p.get('listings', []) if 'posted' not in x]
    return '<div class="links">' + ''.join(links) + '</div>' if links else ''


def manuscript(w, p, path):
    github = REPO + '/tree/main/' + path
    pdfhash = checksum(ROOT / path / 'paper.pdf')
    badge, target, source = next(ranked_records(p))
    label = link(target, badge) if target else esc(badge)
    if source:
        label += ' · ' + esc(source)
    qual = esc(p.get('qualification', ''))
    actions = [link('paper.pdf', 'Read PDF ↗', 'primary')]
    if p.get('source'):
        actions.append(link(github + 'source/', 'Source files'))
    if p.get('lean'):
        actions.append(link(github + 'lean/', '✓ Lean 4'))
    actions.append(link('citation.bib', 'BibTeX'))
    notice = ''
    if qual or p.get('note'):
        ref = link(p['reference'], 'Cited release ↗') if p.get('reference') else ''
        notice = f'<aside><h2>{qual or "Scope"}</h2>{esc(p.get("note", ""))} {ref}</aside>'
    back = link('../', '← ' + title(w)) if sub(p) else link('../../', '← All papers')
    keywords = ' · '.join(esc(k) for k in p['keywords'])
    body = f'''<main class="reading">
<div class="crumb">{back}</div>
<div class="eyebrow">{esc(w["area"])}</div>
<h1>{esc(p["title"])}</h1>
<div class="byline"><b>{AUTHOR}</b> <span>First public {link("#public-record", first(p))}</span> <span>Research model · {esc(p["model"])}</span></div>
<div class="buttons">{"".join(actions)}</div>
{notice}
<section><h2>Question</h2><p class="question">{esc(p["question"])}</p>
<h2>Abstract</h2><div class="abstract">{abstract(p["abstract"])}</div>
<p class="terms">{keywords}</p></section>
<section id="public-record"><h2>Public record</h2><p>{label} · {link(github, "Repository files ↗")}</p>{record_links(p, badge)}
<ol class="history">{history(p)}</ol>
<p class="fine">Dates use UTC+8. The first date is the earliest documented public version here. Follow the version links to check the source and date of each release.</p></section>
<section><h2>Citation</h2><p>{AUTHOR}. <i>{esc(p["title"])}</i>. AI4MResearch, {first(p)[:4]}. {link("citation.bib", "Download BibTeX")}</p>
<small>Current PDF · SHA-256 · {pdfhash}</small></section>
</main>'''
    return page(path, p['title'], (qual + '. ' if qual else '') + p['question'], body, p)


def paper_readme(w, p, path):
    badge, target, source = next(ranked_records(p))
    label = f'[{md(badge)}]({target})' if target else md(badge)
    if source:
        label += ' · ' + md(source)
    items = ['[Paper](paper.pdf)', '[BibTeX](citation.bib)']
    if p.get('source'):
        items.insert(1, '[Source](source/)')
    if p.get('lean'):
        items.append('[✓ Lean 4](lean/)')
    body = [f'# {p["title"]}', f'{AUTHOR} · {p["model"]} · {label}',
            f'[Full abstract and public record]({SITE + path}) · ' + ' · '.join(items),
            p['question']]
    if p.get('qualification') or p.get('note'):
        body.append('**' + p.get('qualification', 'Scope') + '**\n\n' + p.get('note', '') +
                    (f' [Cited release]({p["reference"]})' if 'reference' in p else ''))
    body.append('## Public record')
    a = p.get('aim')
    if a:
        label, url = aim_report(a)
        if not a.get('listing'):
            label = a['status'] + ' · ' + label
        row = f'[AIM {a["id"]}]({a["statement"]}) · [{label}]({url})'
        if a.get('listing'):
            row += f' · [{a["status"]}]({a["listing"]})'
        if a.get('archive'):
            row += f' · [Submission files]({a["archive"]})'
        body.append(row)
    for item in p.get('listings', []):
        if 'posted' not in item:
            body.append(f'[{md(listing_label(item))}]({item["url"]})')
    lines = []
    for h in public_events(p):
        if 'listing' in h:
            lines.append(f'- {h["date"]} · [{md(h["change"])}]({h["listing"]}) · {h["utc"]}')
            continue
        entry = '- ' + h['date'] + ' · ' + h['change']
        for url, label in history_links(h, markdown=True):
            entry += f' · [{label}]({url})'
        if h.get('activity'):
            entry += f' · [GitHub event {h["event"]}]({h["activity"]}) · {h["utc"]}'
        if h.get('pr'):
            entry += f' · [PR #{h["pr"]}]({AIM}{h["pr"]})'
        if h.get('artifact') == 'lean':
            entry += ' · Lean SHA-256 `' + h['sha256'] + '`'
        lines.append(entry)
    body.extend(['\n'.join(lines), 'PDF SHA-256 · `' + checksum(ROOT / path / 'paper.pdf') + '`'])
    return '\n\n'.join(body) + '\n'



def paths(w):
    return 'papers/' + w['slug'] + '/'


def unique(items):
    return list(dict.fromkeys(items))


def markdown_record(p):
    labels = []
    for state, target, source in ranked_records(p):
        label = md(state + (' · ' + source if source else ''))
        labels.append(f'[{label}]({target})' if target else label)
    if p.get('qualification'):
        labels.append(md(p['qualification']))
    return ' · '.join(labels)


def catalog(works):
    papers = [p for w in works for p in w['papers']]
    areas = sorted({w['area'] for w in works})
    models = sorted({p['model'] for p in papers})
    counts = (f'{len(works)} problems · {len(papers)} papers · '
              f'{sum(bool(p.get("lean")) for p in papers)} Lean 4 proofs')
    readme = ['# AI4MResearch', INTRO, f'**{AUTHOR}** · [Search the collection]({SITE}) · [Add a paper](CONTRIBUTING.md)',
              counts, 'Titles open the files in this repository. First public dates link to version records and use UTC+8. '
              'The model column gives the principal research model for each paper. A check mark links to a complete Lean 4 proof of the main result. '
              'The [record](CONTRIBUTING.md#status-rules) lists journal, preprint and problem platform updates in that order. '
              'A preprint does not imply peer review.']
    for area in areas:
        rows = ['| Problem or paper | First public | Research model | Lean 4 | Record |',
                '|:--|:--|:--|:--:|:--|']
        for w in works:
            if w['area'] != area:
                continue
            path = paths(w)
            dates, research, proofs, records = [], [], [], []
            for p in w['papers']:
                here = path + sub(p)
                dates.append(f'[{first(p)}]({here}#public-record)')
                research.append(md(p['model']))
                if p.get('lean'):
                    proofs.append(f'[✓]({here}lean/)')
                records.append(markdown_record(p))
            refs = unique(' '.join(ref).strip() for p in w['papers'] for ref in problem_refs(p, False))
            heading = f'[{md(title(w))}]({path})' + ''.join(' · ' + md(ref) for ref in refs)
            row = [heading, '<br>'.join(dates), '<br>'.join(research),
                   '<br>'.join(proofs) or '—', '<br>'.join(records)]
            rows.append('| ' + ' | '.join(row) + ' |')
        readme.extend(['## ' + area, '\n'.join(rows)])
    readme.append('New papers can appear here before submission to any external catalogue. [Maintenance guide](CONTRIBUTING.md)')
    return '\n\n'.join(readme) + '\n', counts, areas, models


def collection(w):
    path = paths(w)
    items = []
    mdparts = ['# ' + title(w), '## Public record']
    for p in w['papers']:
        linkto = sub(p)
        badge = next(ranked_records(p))[0]
        if p.get('qualification'):
            badge += ' · ' + p['qualification']
        items.append(f'''<section><div class="eyebrow">{esc(badge)}</div><h2>{link(linkto, p["title"])}</h2>
<p>{esc(p["question"])}</p><p class="terms">{first(p)} · {esc(p["model"])}</p>
<div class="links">{link(linkto, "Abstract and history")}{link(linkto + "paper.pdf", "Paper ↗")}</div></section>''')
        mdparts.append(f'[{md(p["title"])}]({linkto})\n\n{first(p)} · {p["model"]} · {md(badge)}')
    body = f'''<main class="reading"><div class="crumb">{link("../../", "← All papers")}</div>
<div class="eyebrow">{esc(w["area"])}</div><h1>{esc(title(w))}</h1>{"".join(items)}</main>'''
    return page(path, title(w), ' '.join(p['question'] for p in w['papers']), body), '\n\n'.join(mdparts) + '\n'


def search_fields(papers):
    model = ' / '.join(unique(p['model'] for p in papers))
    lean = any(p.get('lean') for p in papers)
    refs = unique(ref for p in papers for ref in problem_refs(p))
    encoded = esc(json.dumps(refs, ensure_ascii=False, separators=(',', ':')))
    hint = ' '.join(' '.join([p['title'], p['question'], *p['keywords'], plain(p['abstract']),
                              p.get('qualification', ''), *(state for state, _, _ in ranked_records(p)),
                              p.get('note', ''), aim_report(p['aim'])[0].replace('#', '') if p.get('aim') else 'PR ']) for p in papers)
    return f'data-model="{esc(model)}" data-refs="{encoded}" data-search="{esc(hint)}" data-lean="{int(lean)}"'


FEATURED = '<span class="featured"><span aria-hidden="true">★</span> Featured</span> '
LEAN = '<span class="lean">✓ Lean 4</span>'


def paper_row(p, state, show_title=False):
    fields = heading = ''
    if show_title:
        marked = p.get('featured') is True
        if marked:
            fields = ' ' + search_fields([p])
        badge = LEAN if p.get('lean') else ''
        heading = f'<div class="part-title">{FEATURED if marked else ""}{esc(p["title"])}{badge}</div>'
    qualifier = ''
    if p.get('qualification'):
        full = p['qualification']
        short = 'Conditional' if full.startswith('Conditional ') else full
        qualifier = f'<span class="qualification" title="{esc(full)}">{esc(short)}</span>'
    color = ' green' if state.endswith('-Solved') else ''
    return f'''<div class="paper-row"{fields}>{heading}
<div class="meta"><time>{first(p)}</time><span>{esc(p["model"])}</span></div>
<div><span class="state{color}">{esc(state)}</span>{qualifier}</div></div>'''


def home(works, counts, areas, models):
    def select(id_, label, options):
        opts = ''.join(f'<option>{esc(v)}</option>' for v in options)
        return f'<select id="{id_}" aria-label="{label}"><option value="">{label}</option>{opts}</select>'
    featured, regular = [], []
    for position, w in enumerate(works):
        papers = w['papers']
        path = paths(w)
        marked = any(p.get('featured') is True for p in papers)
        parts = marked and len(papers) > 1
        lean = any(p.get('lean') for p in papers)
        refs = unique(ref for p in papers for ref in problem_refs(p))
        caption = ' · '.join([' '.join(ref).rstrip() for ref in refs] + [w['area']])
        tags = [next(ranked_records(p))[0] for p in papers]
        labels = ' / '.join(tags)
        details = ''.join(paper_row(p, state, parts) for p, state in zip(papers, tags))
        badge = LEAN if lean and not parts else ''
        plural = f'<span class="group">{len(papers)} papers</span>' if len(papers) > 1 else ''
        extra = f' data-position="{position}"' if marked else ''
        if parts:
            extra += ' class="parts"'
        rows = featured if marked else regular
        rows.append(f'''<li data-area="{esc(w["area"])}" {search_fields(papers)} data-status="{esc(labels)}"{extra}>
<a href="{path}"><div><h2>{FEATURED if marked and not parts else ""}{esc(title(w))}{plural}</h2>
<div class="category">{esc(caption)}{badge}</div></div>
<div class="paper-rows">{details}</div><span class="arrow" aria-hidden="true">↗</span></a></li>''')
    body = f'''<main class="wrap">
<section class="hero"><div><div class="contact"><span class="eyebrow">{AUTHOR}</span><a href="mailto:{EMAIL}">{EMAIL}</a></div>
<h1>Mathematics research</h1><p>{INTRO}</p>
<div class="count">{counts}</div></div>
<img class="surface" alt="" src="site/surface.svg" width="420" height="235"></section>
<form id="filters" hidden role="search">
<label class="search"><svg viewBox="0 0 24 24" width="20" height="20" fill="none" stroke="currentColor" stroke-width="1.8" aria-hidden="true"><circle cx="10" cy="10" r="7"/><path d="m15 15 6 6"/></svg><input type="search" id="query" placeholder="Search by topic, keyword or problem number" aria-label="Search by topic, keyword or problem number" autocomplete="off"></label>
{select('area','All subjects',areas)}{select('model','All models',models)}{select('proof','All papers',['Lean 4 only'])}
</form>
<div class="list-head"><h2 id="total" aria-live="polite">{len(works)} problems</h2>
<button type="reset" form="filters" hidden id="clear">Clear filters</button><span>First public</span><span>Record</span></div>
<ol class="list">{"".join(featured + regular)}</ol>
<p id="empty" hidden>No papers match these filters. Try a shorter phrase or the original problem number.</p>
<p class="fine">Dates refer to the earliest public versions documented here, in UTC+8. Search a problem number across all catalogues or add the catalogue name to narrow the results. Open submissions await review.</p>
</main>'''
    return page('', 'Mathematics research by ' + AUTHOR, INTRO, body)


def generate():
    works = read()
    readme, counts, areas, models = catalog(works)
    out = {'README.md': readme, 'index.html': home(works, counts, areas, models)}
    keys = set()
    for w in works:
        folder = paths(w)
        if len(w['papers']) > 1:
            out[folder + 'index.html'], out[folder + 'README.md'] = collection(w)
        for p in w['papers']:
            path = folder + sub(p)
            out[path + 'README.md'] = paper_readme(w, p, path)
            out[path + 'index.html'] = manuscript(w, p, path)
            bib = bibtex(p, path)
            require(bib.splitlines()[0] not in keys, 'Duplicate citation key')
            keys.add(bib.splitlines()[0])
            out[path + 'citation.bib'] = bib
    urls = [SITE + f.removesuffix('index.html') for f in out if f.endswith('index.html')]
    out['sitemap.xml'] = ('<?xml version="1.0" encoding="UTF-8"?>\n'
                          '<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">\n' +
                          ''.join(f'  <url><loc>{esc(u)}</loc></url>\n' for u in sorted(urls)) + '</urlset>\n')
    return out, counts


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--check', action='store_true', help='Check all pages without writing')
    args = ap.parse_args(argv)
    out, counts = generate()
    changed = []
    for f, value in out.items():
        dst = ROOT / f
        if not dst.exists() or dst.read_bytes() != value.encode('utf-8'):
            changed.append(f)
            if not args.check:
                dst.write_bytes(value.encode('utf-8'))
    if args.check and changed:
        raise SystemExit('Regenerate with python3 tools/build.py\n' + '\n'.join(changed[:10]))
    print(f'{counts} · {len(changed)} files updated')


if __name__ == '__main__':
    main()
