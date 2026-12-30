"""Compare printed LaTeX table cells with the underlying finite certificates."""
from pathlib import Path
import re,json,csv
from statistics import median
from fractions import Fraction as Q

def check(root):
    src=next((root/"manuscript").glob("*Integrated.tex")).read_text(encoding="utf-8")
    base=root/"roots"/"extremal"
    def table(key):
        raw=src.split(r"\label{tab:"+key+"}",1)[1].split(r"\end{table}",1)[0]
        return raw.replace(",","").replace(" ","").replace("---","0").replace("$","")
    def present(key,rows):
        for row in rows:
            fragment="&".join(map(str,row))+r"\\"
            assert "\n"+fragment in table(key),(key,fragment)
        print(key,len(rows),"rows agree")
    raw=json.loads((base/"upper.json").read_text(encoding="utf-8"))[-1]
    rows=raw["refined"]
    n=sorted(set(r[0] for r in rows))
    tests=[["N",*n],["Numberoftrees",*[int(raw["frequencies"][str(i)]) for i in n]]]
    for j,name in ((2,"Largestspanningtreeweight"),(1,"Largestpathweight")):
        tests.append([name,*[max(a[j] for a in rows if a[0]==i) for i in n]])
    present("refined",tests)
    for file,key,skip in (("grouped","grouped",()),("joint","filter124",(5,)),
                          ("crossing","filter120",(2,)),("screen119","filter119",(2,))):
        rows=[]
        lines=(base/(file+".txt")).read_text().splitlines()
        width=len(lines[0].split())
        for line in lines[1:]:
            line=line.split()
            if not line or len(line)!=width or not line[0].isdigit():break
            rows.append([v for i,v in enumerate(line) if i not in skip])
        assert len(rows)=={"grouped":12,"joint":13,"crossing":14,"screen119":14}[file]
        present(key,rows)
    for file,key in (("joint","comb124"),("screen119","fivefolds")):
        count=0
        for line in (base/(file+".txt")).read_text().splitlines():
            if not re.match("[ABC]{9} ",line):continue
            name,*vals=line.split()
            hist=dict(tuple(map(int,x.split("="))) for x in vals)
            assert sum(hist.values())==181440
            hi=max(hist)
            target=f"{hi}({hist[hi]})" if key=="comb124" else f"{hi}&{hist[hi]}"
            assert re.search(name+r"&[0-9&]+"+re.escape("&"+target+r"\\"),table(key)),name
            count+=1
        print(key,count,"maxima and frequencies agree")
        assert count==(3 if file=="joint" else 5)
    records=json.loads((root/"roots/census/octic.json").read_text())
    o,a=[dict(records["stats"][k]) for k in ("ordered","free")]
    for j in range(1,12):
        left=f"{j}&{o.get(j,0)}&{a.get(j,0)}&"
        right=f"{j+11}&{o.get(j+11,0)}&{a.get(j+11,0)}" if j<11 else ""
        assert "\n"+left+right in table("binaryhist")
    print("binaryhist 21 frequencies for each convention agree")
    with (root/"roots/census/host_benchmark.csv").open(encoding="utf-8-sig") as f:
        data=list(csv.DictReader(f))
    for w in (1,2,4,8):
        v=[Q(r["elapsed_s"]) for r in data if int(r["workers"])==w]
        if w==1:den=median(v)
        terms=[f"{float(t):.2f}" for t in v+[median(v),den/median(v)]]
        assert str(w)+"&"+"&".join(terms)+r"\times" in table("rootworkers")
    print("rootworkers 12 observations, medians and speedups agree")
if __name__=="__main__":
    assert __debug__
    check(Path(__file__).resolve().parents[1])
