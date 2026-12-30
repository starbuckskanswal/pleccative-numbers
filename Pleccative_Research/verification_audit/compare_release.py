"""Compare the complete rendering and text against the saved original PDF.
Usage: python compare_release.py original.pdf checked.pdf
"""
from pathlib import Path
from sys import argv
import fitz
import hashlib
import re
if not __debug__:raise RuntimeError("Enable assertions.")
p,q=map(Path,argv[1:3])
print('Original',hashlib.sha256(p.read_bytes()).hexdigest())
print('Checked',hashlib.sha256(q.read_bytes()).hexdigest())
a=fitz.open(p);b=fitz.open(q)
assert len(a)==len(b)==119
assert a.get_toc()==b.get_toc()
assert a.metadata['title']==b.metadata['title']=='Positive, Negative... Pleccative????'
assert a.metadata['author']==b.metadata['author']=='Sarthak Kanswal'
texts=[];render=[];hrefs=0
for i,(x,y) in enumerate(zip(a,b),1):
    assert x.rect==y.rect
    def dest(page):return [(l.get('page'),l.get('uri')) for l in page.get_links()]
    assert dest(x)==dest(y)
    hrefs+=len(dest(x))
    if x.get_text()!=y.get_text():texts.append(i)
    if x.get_pixmap(dpi=144).samples!=y.get_pixmap(dpi=144).samples:render.append(i)
print('Pages with text changes',texts,'and with rendered changes at 144 dpi',render)
print('All bookmarks match and all',hrefs,'link targets have the same destination page or URL.')
assert texts==render==[96,98,119]
def words(doc,page):
    txt=re.sub(r'\s+', ' ',doc[page-1].get_text())
    # Text extraction infers spaces around math operators from glyph gaps.
    if page==96:txt=re.sub(r'(9173|65537)\s*([+−])\s*b',r'\1\2b',txt)
    return txt
assert words(a,96).replace('and take each output','and takes each output')==words(b,96)
assert words(a,98).replace('42665492','42665337')==words(b,98)
old=words(a,119);new=words(b,119)
split=lambda s:(s.partition('[13]')[0],s.partition('[14]')[2])
assert split(old)==split(new) and 'T. Kennedy' in new
print('All changed text accounted for on the three pages.')
