#!/usr/bin/env python3
"""Inline the data blob into the page template."""
import sys
out = sys.argv[1] if len(sys.argv) > 1 else '../borgomanero.html'
html = open('template.html').read().replace('<!--DATA-->', open('data.b64').read())
# The findings (buildings not in the cadastral map, and candidates to check) become the page's layer of pins.
import json, os
findings = sys.argv[2] if len(sys.argv) > 2 else 'findings.json'
if os.path.exists(findings):
    html = html.replace('/*FINDINGS*/[]', json.dumps(json.load(open(findings)), ensure_ascii=False))
open(out, 'w').write(html)
print(out, len(html) // 1024, 'KB')
