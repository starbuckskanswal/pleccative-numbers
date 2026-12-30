"""Run in the supplement root. Each generation executes in its own interpreter."""
from pathlib import Path
import itertools,json,sys,subprocess
base=Path(__file__).resolve().parent
def evaluate(folder):
    sys.path.insert(0,str(folder))
    import pleccative_core as c
    import track1_compiler as t
    import track3_hashtable as h
    from fractions import Fraction
    counts={}
    points=[c.ZERO]+[c.Pl(i,m) for i in range(3) for m in range(1,32)]
    def status(f):
        try:return str(f())
        except Exception as e:return type(e).__name__
    answers=[]
    for a,b in itertools.product(points,repeat=2):
        w,z=map(c.pack_pl,(a,b))
        x=c.combine(a,b)
        assert x==c.unpack(c.combine_packed(w,z))
        assert c.distance(a,b)==c.packed_dist(w,z)
        answers.append([tuple(x),tuple(c.mul(a,b)),c.distance(a,b),list(map(str,c.div(a,b))) if b.mag else None])
    counts['arithmetic_pairs']=len(answers)
    units=[c.Pl(i,1) for i in range(3)]
    policies=[]
    for n in range(1,7):
        for xs in itertools.product(units,repeat=n):
            src=" <+> ".join(map(repr,xs))
            for policy in t.Assoc:
                try:tree=t.parse_expr(src,policy)
                except t.PlecError:
                    assert policy==t.Assoc.STRICT and n>=3
                    policies.append(None)
                    continue
                assert policy!=t.Assoc.STRICT or n<=2
                v=t.eval_rec(tree)
                assert v==t.eval_iter(tree)==t.vm(t.compile_bc(tree))
                policies.append(tuple(v))
    counts['policy_inputs']=len(policies)
    counts['strict_rejections']=policies.count(None)
    tables=[]
    for cls in [h.PleccativeHashTable,h.OrbitHashTable]:
        for mode in ('linear','triangular'):
            for fn in ('identity','mag','split','full'):
                store=cls(hash_name=fn,probing=mode)
                oracle={}
                actions=0
                for i,a in enumerate(points):
                    store.put(a,i)
                    oracle[a]=i
                    actions+=1
                for a in points[::3]:
                    store.delete(a)
                    del oracle[a]
                    actions+=1
                for a in points[::5]:
                    store.put(a,999)
                    oracle[a]=999
                    actions+=1
                vals=[store.get(a) for a in points]
                assert vals==[oracle.get(a) for a in points]
                tables.append(vals)
    counts['table_configurations']=len(tables)
    counts['operations_per_configuration']=actions+len(points)
    boundary=dict(zero=status(lambda:c.Pl(2,0)==c.ZERO),
                  fraction=status(lambda:c.pack_pl(c.Pl(0,Fraction(1,2)))),
                  tag=status(lambda:c.unpack(3*2**30+1).ray),
                  suffix=status(lambda:t.eval_rec(t.parse_expr('+1; +2'))),
                  unknown=status(lambda:t.vm([('PUSH',c.Pl(0,2)),('PUSH',c.Pl(1,1)),('OTHER',2)])),
                  full=status(lambda:h.PleccativeHashTable(max_load=1).max_load))
    print(json.dumps([answers,policies,tables,counts,boundary]))
if __name__=='__main__':
    if not __debug__:raise ValueError('Assertions required')
    if len(sys.argv)>1:evaluate(Path(sys.argv[1]))
    else:
        def check(path):
            return json.loads(subprocess.check_output([sys.executable,'-B',__file__,str(base/'arithmetic'/path)]))
        early=check('history/original_code')
        revised=check('code')
        assert early[:4]==revised[:4]
        print(json.dumps(dict(matched=early[3],earlier=early[4],revised=revised[4]),indent=2))
