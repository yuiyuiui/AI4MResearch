"""Add one released paper from a small metadata file, then rebuild the catalogue."""
import argparse
import json
import shutil
import tempfile
from datetime import datetime
from pathlib import Path

import build


def add(meta, pdf, tex=None):
    data = json.loads(Path(meta).read_text(encoding='utf-8'))
    allowed = {'slug','title','area','question','keywords','abstract','model','note','qualification','reference','listings','journal'}
    build.require(set(data) <= allowed, 'Use only the public metadata fields from the guide')
    slug, area = data.pop('slug'), data.pop('area')
    build.require(build.SLUG.fullmatch(slug), 'Use a lowercase permanent slug')
    root = build.ROOT / 'papers'
    dst = root / slug
    build.require(not dst.exists(), 'Already exists. Edit record.json for a revision.')
    day = datetime.now(build.TZ).date().isoformat()
    data['history'] = [{'date': day, 'change': 'First manuscript',
                        'url': f'{build.REPO}/commits/main/papers/{slug}/paper.pdf',
                        'sha256': build.checksum(pdf)}]
    if tex:
        data['source'] = 'main.tex'
    w = {'area': area, 'papers': [data]}
    with tempfile.TemporaryDirectory(dir=build.ROOT) as tmp:
        stage = Path(tmp) / slug
        stage.mkdir()
        shutil.copyfile(pdf, stage / 'paper.pdf')
        if tex:
            (stage / 'source').mkdir()
            shutil.copyfile(tex, stage / 'source/main.tex')
        (stage / 'record.json').write_text(json.dumps(w, indent=2, ensure_ascii=False) + '\n', encoding='utf-8')
        build.check(w, stage)
        stage.rename(dst)
    return dst


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('metadata', type=Path)
    parser.add_argument('pdf', type=Path)
    parser.add_argument('--tex', type=Path)
    args = parser.parse_args()
    folder = add(args.metadata, args.pdf, args.tex)
    print('Added', folder.relative_to(build.ROOT))
    print('Check the release date and review the generated files before publishing.')
    build.main([])
