"""Reproducible SPGENPOS factual matrix snapshot; no credentials or private data.
Source: https://cryst.ehu.es/cgi-bin/cryst/programs/spingroups/spgenpos.pl
Reference: https://arxiv.org/abs/2606.19254v1 (Elcoro et al., 2026).
Run with Python 3, requests, beautifulsoup4. Caches raw public responses.
"""
import concurrent.futures, hashlib, json, pathlib, re, threading, time
import requests
from bs4 import BeautifulSoup

BASE = 'https://cryst.ehu.es/cgi-bin/cryst/programs/spingroups/spgenpos.pl'
ROOT = pathlib.Path(__file__).resolve().parent
CACHE = ROOT / 'spin_catalog_cache'
CACHE.mkdir(exist_ok=True)
LOCAL = threading.local()
KINDS = ('Non-coplanar groups', 'Non-coplanar groups with TR', 'Coplanar groups', 'Coplanar groups with TR', 'Collinear groups', 'Collinear groups with TR')

def fetch(name, data):
    path = CACHE / (name + '.html')
    if path.exists():
        return path.read_text()
    if not hasattr(LOCAL, 'session'):
        LOCAL.session = requests.Session()
        LOCAL.session.headers['User-Agent'] = 'FreeFermionicSPT research data import (public SPGENPOS matrices)'
    for attempt in range(4):
        try:
            response = LOCAL.session.post(BASE, data=data, timeout=45)
            response.raise_for_status()
            content = response.text
            if 'SPGENPOS' not in content:
                raise ValueError('not a SPGENPOS response')
            path.write_text(content)
            return content
        except Exception:
            if attempt == 3:
                raise
            time.sleep(2 * (attempt + 1))

def listing(task):
    parent, kind = task
    text = fetch('list_%02d_%d' % (parent, KINDS.index(kind)), dict(numberparent=parent, gettypegroup=kind))
    soup = BeautifulSoup(text, 'html.parser')
    entries = []
    for form in soup.find_all('form'):
        data = {inp.get('name'): inp.get('value', '') for inp in form.find_all('input') if inp.get('name')}
        if 'idSPG' not in data:
            continue
        button = form.find('button')
        if button:
            data[button['name']] = button.get('value', '')
        entries.append(dict(id=data['numberSPG'], request=data, parent=parent, kind=kind, continuous=kind.startswith('Collinear')))
    return entries

def operations(entry):
    if entry['continuous']:
        return entry
    data = entry['request']
    key = 'ops_' + re.sub(r'[^a-zA-Z0-9_.-]', '_', entry['id'])
    content = fetch(key, data)
    entry['sourceSHA256'] = hashlib.sha256(content.encode('utf-8')).hexdigest()
    soup = BeautifulSoup(content, 'html.parser')
    heading = soup.find('h2')
    entry['heading'] = heading.get_text(' ', strip=True) if heading else ''
    headings = [h.get_text(' ', strip=True) for h in soup.find_all('h3')]
    entry['headings'] = headings
    number = re.search(r'Spin space point group:.*?\(N\.\s*(\d+)\)', ' '.join(headings))
    entry['spinParent'] = int(number.group(1)) if number else None
    pairs = []
    for row in soup.find_all('tr'):
        tables = row.find_all('mtable')
        if len(tables) != 2:
            continue
        matrices = []
        for table in tables:
            rows = []
            for mr in table.find_all('mtr'):
                values = []
                for cell in mr.find_all('mtd', recursive=False):
                    value = cell.get_text('', strip=True).replace('−', '-')
                    if not re.fullmatch(r'-?\d+', value):
                        raise ValueError((entry['id'], value))
                    values.append(int(value))
                rows.append(values)
            if len(rows) != 3 or any(len(r) != 3 for r in rows):
                raise ValueError((entry['id'], rows))
            matrices.append(rows)
        spin, real = matrices
        pairs.append(dict(realSpace=real, spinSpace=spin))
    if not pairs:
        raise ValueError(('no operations', entry['id'], entry['heading']))
    entry['operations'] = pairs
    entry['order'] = len(pairs)
    entry['realBasis'] = 'hexagonal-120' if 16 <= entry['parent'] <= 27 else 'orthogonal'
    entry['spinBasis'] = 'hexagonal-120' if entry['spinParent'] and 16 <= entry['spinParent'] <= 27 else 'orthogonal'
    return entry

def main():
    entries = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        tasks = [(p, k) for p in range(1,33) for k in KINDS]
        for index, result in enumerate(pool.map(listing, tasks), 1):
            entries.extend(result)
            if index % 32 == 0:
                print('lists', index, '/', len(tasks), 'entries', len(entries), flush=True)
    assert len({e['id'] for e in entries}) == len(entries), 'IDs not unique'
    counts = {k:sum(e['kind']==k for e in entries) for k in KINDS}
    print('counts', counts, flush=True)
    (ROOT / 'spin_catalog_index.json').write_text(json.dumps(entries, ensure_ascii=False, indent=2))
    assert list(counts.values()) == [598,162,253,114,90,32], counts
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        for index, result in enumerate(pool.map(operations, entries),1):
            results.append(result)
            if index % 100 == 0:
                print('operations', index, '/', len(entries), flush=True)
    (ROOT / 'spin_catalog_raw.json').write_text(json.dumps(results, ensure_ascii=False, indent=2))
    print('DONE', len(results), flush=True)

if __name__ == '__main__':
    main()
