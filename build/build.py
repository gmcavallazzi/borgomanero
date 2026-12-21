#!/usr/bin/env python3
"""Inline the data blob into the page template."""
import sys
out = sys.argv[1] if len(sys.argv) > 1 else '../borgomanero.html'
html = open('template.html').read().replace('<!--DATA-->', open('data.b64').read())
# Optional second argument: a private list of findings to bake into this copy as pins (never into the public page).
if len(sys.argv) > 2:
    import json
    html = html.replace('/*FINDINGS*/[]', json.dumps(json.load(open(sys.argv[2])), ensure_ascii=False))
open(out, 'w').write(html)
print(out, len(html) // 1024, 'KB')
