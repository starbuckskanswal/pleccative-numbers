"""Inspect a version of the integrated manuscript.
python inspect_paper.py Pleccative_Research [saved.pdf] [rebuilt.pdf]
Requires PyMuPDF. Run without -O.
"""
import collections, hashlib, pathlib, re, sys, unicodedata
import fitz

def sha(f): return hashlib.sha256(f.read_bytes()).hexdigest()
def inspect(project, saved, compiled):
    s=next((project/'manuscript').glob('*Integrated.tex'))
    text=s.read_text(encoding="utf-8")
    print('Source',sha(s))
    keys=re.findall(r'\\label\{([^}]+)\}',text)
    xrefs=re.findall(r'\\(?:ref|eqref|[cC]ref|pageref|autoref)\{([^}]+)\}',text)
    bib=re.findall(r'\\bibitem\{([^}]+)\}',text)
    cites=[k.strip() for line in re.findall(r'\\cite(?:\[[^\]]*\])?\{([^}]+)\}',text) for k in line.split(',')]
    print('Labels and reference calls',len(keys),len(xrefs))
    assert len(keys)==len(set(keys)) and set(xrefs)<=set(keys)
    print('Bibliography entries',len(bib),'calls including group members',len(cites),'unused',set(bib)-set(cites))
    assert len(bib)==len(set(bib)) and set(bib)==set(cites)
    assert not re.search(r'TODO|FIXME|research preprint|insert (?:image|table|graph) here',text,re.I)
    urls=set(re.findall(r'\\href\{([^}]+)\}',text))
    assets=set(x.replace(r'\_','_') for x in re.findall(r'\\(?:texttt|code)\{([-\w\\./]+/[-\w\\./]+\.\w+)\}',text))
    print('Literal paths',len(assets),'unresolved',sorted(x for x in assets if not (project/x).exists()))
    assert all((project/x).exists() for x in assets)
    doc=fitz.open(saved)
    assert len(doc)==119
    print('PDF',sha(saved))
    print('Title',doc.metadata['title'],'by',doc.metadata['author'])
    assert doc.metadata['title']==doc[0].get_text().strip().splitlines()[0]=='Positive, Negative... Pleccative????'
    assert doc.metadata['author']=='Sarthak Kanswal'
    print('Pages',len(doc),'bookmarks',len(doc.get_toc()))
    for depth,title,page in doc.get_toc(): assert 1<=page<=len(doc)
    inside=[]; web=[]; tabs=[]; figs=[]; minm=[1000]*4
    for k,p in enumerate(doc,1):
        st=p.get_text()
        assert st.strip().splitlines()[-1]==str(k) and len(p.get_text('words'))>100,k
        assert '\ufffd' not in st and '??' not in st.replace(doc.metadata['title'],''),k
        for link in p.get_links():
            if 'uri' in link:web.append(link['uri'])
            else:
                assert 0<=link['page']<len(doc)
                inside.append((k,link['page']+1))
        for x,y,x2,y2,*_ in p.get_text('words'):
            minm=list(map(min,minm,[x,y,p.rect.width-x2,p.rect.height-y2]))
        tabs+=list(map(int,re.findall(r'Table\s+(\d+):',st)))
        figs+=list(map(int,re.findall(r'Figure\s+(\d+):',st)))
    print('Text margins in points, including running heads/feet',list(map(lambda v:round(v,2),minm)))
    print('Internal links',len(inside),'web annotations',len(web),'distinct URLs',len(set(web)))
    print('Addresses only in the source',urls-set(web),'only in PDF',set(web)-urls)
    assert set(web)==urls
    print('Numbered tables',len(tabs),'figures',len(figs))
    assert sorted(tabs)==list(range(1,66)) and sorted(figs)==list(range(1,18))
    print('Labels for named statements',collections.Counter(re.findall(r'\\begin\{(theorem|lemma|corollary|proposition|conjecture|definition|example|proof)\}',text)))
    if compiled is not None:
        d=fitz.open(compiled)
        assert len(doc)==len(d)
        nt=[]; np=[]
        for i,(a,b) in enumerate(zip(doc,d),1):
            if a.get_text()!=b.get_text():nt.append(i)
            if a.get_pixmap().samples!=b.get_pixmap().samples:np.append(i)
        print('Rebuilt PDF',sha(compiled))
        print('Text differences by page',nt,'pixel differences at 72 dpi',np)
        assert len(nt)==len(np)==0
        assert d.get_toc()==doc.get_toc()
    print('Structural checks complete.')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    root=pathlib.Path(sys.argv[1])
    saved=pathlib.Path(sys.argv[2]) if len(sys.argv)>2 else next((root/'manuscript').glob('*Integrated.pdf'))
    compiled=pathlib.Path(sys.argv[3]) if len(sys.argv)>3 else None
    inspect(root,saved,compiled)
