"""Embed the posture study and the block diagram in docs/index.html for offline use.
Edit scope.json for status, links to block keys, evidence and citations.
Run python docs/blocks/run.py, then python docs/blocks/build.py [page.html].
"""
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PAGE = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE.parent / 'index.html'


def put(html, name, body, anchor):
    """Replace the block between <!-- blocks:name --> markers, or insert it before `anchor` (first build)."""
    a, b = f'<!-- blocks:{name} -->', f'<!-- /blocks:{name} -->'
    block = f'{a}\n{body}\n{b}'
    if a in html:
        return re.sub(re.escape(a) + '.*?' + re.escape(b), lambda _: block, html, flags=re.S)
    assert html.count(anchor) == 1, anchor
    return html.replace(anchor, block + '\n' + anchor)


def inline_data(name):
    data = (HERE / f'{name}.json').read_text()
    json.loads(data)  # Fail the build on malformed data, before updating the page.
    data = data.replace('</', '<\\/')
    return f'<script type="application/json" id="bk-{name}">{data}</script>'


def script(data, *names):
    code = '\n'.join((HERE / f'{name}.js').read_text() for name in names)
    return inline_data(data) + '\n<script>\n' + code + '</script>'


html = PAGE.read_text()
art = (HERE / 'maternal.svg').read_text().strip()
html = put(html, 'tour', (HERE / 'tour.html').read_text().strip(), '    <div class="annlist" id="annlist"')
html = put(html, 'scope', art + '\n' + (HERE / 'scope.html').read_text().strip(), '<section id="steps"')
html = put(html, 'css', '<style>\n' + (HERE / 'blocks.css').read_text() + '</style>', '</head>')
html = put(html, 'section', (HERE / 'section.html').read_text().strip(), '\n    </div>\n    <aside class="panel" id="panel"')
# The main layout calls postureScope when it draws the cross-section.
html = put(html, 'posture', inline_data('posture_check') + '\n' + script('scope', 'scope'), '<script>\n"use strict";')
html = put(html, 'script', script('traces', 'lateral', 'blocks'), '</body>')
PAGE.write_text(html)
print(PAGE, len(html) // 1024, 'KB')
