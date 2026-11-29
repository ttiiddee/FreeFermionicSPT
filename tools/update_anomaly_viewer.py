"""Refresh the HTML's offline snapshot after updating the adjacent GAP JSON.

Usage: python tools/update_anomaly_viewer.py
HTTP viewers already read the latest JSON directly. This command keeps a
downloaded or file:// copy equally current; it never changes the data values.
"""
from pathlib import Path
import argparse
import json
import re


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory', type=Path, default=Path(__file__).resolve().parents[1] / 'data')
    args = parser.parse_args()
    folder = args.directory
    data = json.loads((folder/'anomaly_patterns_data.json').read_text(encoding='utf-8'))
    if not isinstance(data, list) or not all(isinstance(r, dict) for r in data):
        raise ValueError('Expected a list of symmetry-input records')
    path = folder/'anomaly_patterns_data.html'
    html = path.read_text(encoding='utf-8')
    text = json.dumps(data, ensure_ascii=False, separators=(',', ':')).replace('<', '\\u003c').replace('\u2028', '\\u2028').replace('\u2029', '\\u2029')
    pattern = r'(<script\b[^>]*\bid=[\"\x27]anomaly-data[\"\x27][^>]*>)[\s\S]*?(</script>)'
    updated, count = re.subn(pattern, lambda m: m[1]+text+m[2], html)
    if count != 1:
        raise ValueError('Expected exactly one script#anomaly-data in the viewer')
    temporary = path.with_suffix('.html.tmp')
    temporary.write_text(updated, encoding='utf-8')
    temporary.replace(path)
    print(f'Updated offline snapshot: {len(data)} symmetry inputs')


if __name__ == '__main__':
    main()
