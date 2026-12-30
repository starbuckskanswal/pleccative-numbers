"""Necessary crossing orders and exact interlacing exclusions for flat sums.

An event is named by the colour NOT in the pair. E.g. C is an AB tie.
Only the top two possible root counts (2d-3 and 2d-4) are considered.
Every exclusion is combinatorial. A survivor need not be realizable.
"""
from functools import lru_cache
from itertools import combinations
import argparse
import json

ABC = "ABC"
CHAINS = ((0,2,3,5,6,8), (0,1,3,4,6,7), (2,3,5), (0,2,5),
          (0,3,4), (0,2,4), (1,2,3,5), (1,4,7))


def patterns(d):
    """Canonical full words with at most one repeated projected letter.

    Append each letter in first-occurrence order. Projecting onto a pair
    charges one unit exactly when the new letter repeats the previous one.
    """
    def extend(c, previous, used, lost):
        if len(c) == d+1:
            if used == 3:
                yield c
            return
        for a in ABC[:used+1]:
            cost = sum(previous[i] == a for i,b in enumerate(ABC) if a != b)
            if cost + lost <= 1:
                nxt = tuple(a if a != b else previous[i] for i,b in enumerate(ABC))
                yield from extend(c+a, nxt, max(used,1+ABC.index(a)), lost+cost)
    yield from extend("", ("",)*3, 0, 0)


@lru_cache(maxsize=4096)
def state(colours, removed):
    """Initial order and Descartes bounds after factors (t d/dt - k)."""
    active = [i for i in range(len(colours)) if i not in removed]
    signs = {i: (-1)**sum(k>i for k in removed) for i in active}
    # The earliest monomial dominates all later ones as t tends to zero.
    first = dict.fromkeys(ABC,0)
    for i in reversed(active):
        first[colours[i]] = signs[i]*(len(colours)-i)
    if list(first.values()).count(0)>1:
        raise ValueError("fewer than two nonempty colours")
    order = "".join(sorted(ABC,key=first.get,reverse=True))
    limits = []
    for absent in ABC:
        left = ABC.replace(absent,"")[0]
        seq = [signs[i]*(1 if colours[i]==left else -1)
               for i in active if colours[i]!=absent]
        limits.append(sum(x!=y for x,y in zip(seq,seq[1:])))
    return order, tuple(limits)


def initial(d):
    """List all saturated orders with at least 2d-4 top crossings, d>=8."""
    if type(d) is not int or d < 8:
        raise ValueError("the reduction requires degree at least 8")
    for c in patterns(d):
        start,v = state(c,())
        finish = "".join(dict.fromkeys(c[::-1]))
        length = sum(v)
        for nlow in range(2,length-(2*d-4)+1):
            for low in combinations(range(length),nlow):
                order = start
                win = order[0]
                events = ""
                for i in range(length):
                    x,y,z = order
                    if i in low:
                        order = x+z+y
                        events += x
                    else:
                        order = y+x+z
                        events += z
                        win += y
                if order==finish and tuple(events.count(a) for a in ABC)==v:
                    yield dict(colours=c, events=events, winners=win, roots=len(win)-1,
                               lower_swaps=[j+1 for j in low])


def children(word, start, next_start, limits):
    """Enumerate exact interleavings via slots between old events.

    In one pair there is a mandatory child between each two old zeros.
    A matching initial sign forces a further child before the first zero.
    Only use a step if these facts (possibly with one last child) exhaust
    the derivative's Descartes bound by parity. All pair counts here are >0
    before the step. A zero count with zero next bound is harmless.
    """
    n = len(word)
    left,right = {},{}
    for a,m in zip(ABC,limits):
        js = [j for j,t in enumerate(word) if t==a]
        if not js and not m:
            left[a],right[a] = [],[n+1]
            continue
        pre = int(start.replace(a,"") == next_start.replace(a,""))
        if not js or m not in (len(js)-1+pre,len(js)+pre):
            raise ValueError("step lacks a saturated interlacing guarantee")
        left[a] = (([-1] if pre else []) + js)[:m]
        right[a] = (js[1-pre:]+[n])[:m]+[n+1]
    used = dict.fromkeys(ABC,0)
    size = sum(limits)

    def visit(order, last, prefix):
        if len(prefix)==size:
            yield prefix
            return
        x,y,z = order
        deadline = min(right[a][used[a]] for a in ABC)
        for a,after in ((x,x+z+y),(z,y+x+z)):
            i = used[a]
            if i==len(left[a]):
                continue
            earliest = max(last,left[a][i])
            if earliest>=deadline:
                continue
            used[a] += 1
            yield from visit(after,earliest,prefix+a)
            used[a] -= 1
    yield from visit(next_start,-1,"")


def trace(c,word,chain):
    """All reachable words along one differentiation chain. Stops on a gap."""
    seen = ()
    words = {word}
    rows = []
    for k in chain:
        if k in seen or k<0 or k>=len(c):
            raise ValueError("expected distinct in-range exponents")
        x,v = state(c,seen)
        nxt = seen+(k,)
        if len({a for j,a in enumerate(c) if j not in nxt}) < 2:
            break
        y,r = state(c,nxt)
        if any(m>n for m,n in zip(r,v)):
            break
        # For any saturated old pair the next count is forced by Rolle,
        # parity and the nonincreasing bound. Check start signs as well.
        if any(n>0 and m<n-1+int(x.replace(a,"")==y.replace(a,""))
               for a,n,m in zip(ABC,v,r)):
            raise ArithmeticError("inconsistent counts")
        words = {new for old in words for new in children(old,x,y,r)}
        rows.append(dict(k=k, order=y, limits=list(r), count=len(words),
                         words=sorted(words)))
        seen = nxt
        if not words:
            break
    return rows


def scan(d):
    records = []
    for row in initial(d):
        for chain in CHAINS:
            rows = trace(row["colours"],row["events"],chain)
            if rows and rows[-1]["count"]==0:
                row["exclusion"] = rows
                break
        records.append(row)
    return records


def summary(d,records):
    left = [r for r in records if "exclusion" not in r]
    return dict(degree=d,initial=len(records),excluded=len(records)-len(left),
                survivors=len(left),upper=max([2*d-5]+[r["roots"] for r in left]))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("degree",type=int,choices=range(8,19))
    p.add_argument("--json",action="store_true")
    args = p.parse_args()
    rows = scan(args.degree)
    if args.json:
        print(json.dumps(rows,indent=2))
    else:
        for r in rows:
            steps = r.get("exclusion")
            status = ("eliminated by "+str([x["k"] for x in steps]) if steps
                      else "survives this filter")
            print(r["roots"],r["colours"],r["events"],status)
        print(summary(args.degree,rows))
