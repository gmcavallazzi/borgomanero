#!/usr/bin/env python3
"""Inline the data blob into the page template."""
import sys
out = sys.argv[1] if len(sys.argv) > 1 else '../borgomanero.html'
html = open('template.html').read().replace('<!--DATA-->', open('data.b64').read())
open(out, 'w').write(html)
print(out, len(html) // 1024, 'KB')
