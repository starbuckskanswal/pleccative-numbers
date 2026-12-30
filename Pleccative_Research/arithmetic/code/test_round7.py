"""Independent small-tree oracles, coefficient identities and semigroup tests."""
from fractions import Fraction as Q
from itertools import product, permutations
from math import factorial, prod, comb
from collections import Counter
from random import Random
import pytest
import numpy as np

from pleccative_core import Pl, ZERO, combine
from pleccative_spectrum import left_fold, exact_spectrum, distinguishing_chunk
from pleccative_theory import region_points
from pleccative_zero_cases import (verify_zero, ordered_equal, free_fine_ray, UnsupportedFamily)
import pleccative_laws as laws
from pleccative_transitions import (compile_transition, prefix_deficits, UnitWalk,
                                    Transition, PieceLimit, tent_chunk)


def tree_outputs(xs):
    if len(xs) <= 1:
        yield xs[0] if xs else ZERO
        return
    for i in range(1,len(xs)):
        for a in tree_outputs(xs[:i]):
            for b in tree_outputs(xs[i:]):
                yield combine(a,b)


@pytest.mark.parametrize("n",range(7))
def test_ordered_equal_vs_all_parentheses(n):
    for rays in product(range(3),repeat=n):
        xs=tuple(Pl(r,Q(2,7)) for r in rays)
        result=ordered_equal(xs)
        assert result.possible == (ZERO in set(tree_outputs(xs)))
        if result.possible:
            assert verify_zero(xs,result.tree,ordered=True)


def test_ordered_equal_with_zeros_and_deep_certificate():
    xs=[ZERO,Pl(0,2),ZERO,Pl(1,2),ZERO]*4000
    cert=ordered_equal(xs)
    assert cert.possible and verify_zero(xs,cert.tree,ordered=True)
    assert not verify_zero(xs,(0,0)) and not verify_zero(xs,None)
    assert not verify_zero([ZERO,ZERO],(1,0),ordered=True)
    assert verify_zero([ZERO,ZERO],(1,0))
    with pytest.raises(UnsupportedFamily):
        ordered_equal([Pl(0,2),Pl(1,1)])


def test_fine_ray_vs_old_free_oracle():
    for a in range(1,5):
        for b,c in product(range(1,6),repeat=2):
            for perm in ((0,1,2),(1,2,0),(2,0,1)):
                xs=[Pl(perm[0],Q(1,3))]*a+[Pl(perm[1],Q(b,3)),Pl(perm[2],Q(c,3))]
                result=free_fine_ray(xs)
                assert result.possible==(ZERO in exact_spectrum(xs).values)
                if result.possible:
                    assert verify_zero(xs,result.tree)
    xs=[Pl(0,3),Pl(1,3),Pl(2,2)]
    with pytest.raises(UnsupportedFamily):
        free_fine_ray(xs)
    for xs in ([],[ZERO],[Pl(1,5),Pl(2,2),Pl(2,3),ZERO],[Pl(0,1),Pl(1,3),Pl(1,1),Pl(2,3)]):
        assert verify_zero(xs,free_fine_ray(xs).tree)


@pytest.mark.parametrize("n",range(1,7))
def test_iid_catalan_direct_enumeration(n):
    seen=Counter()
    for rays in product(range(3),repeat=n):
        xs=tuple(Pl(r,1) for r in rays)
        seen.update(x.mag for x in tree_outputs(xs))
    assert tuple(seen[r] for r in range(n+1))==laws.exact_counts(n)[n]


def test_fixed_unit_multiplicity_vs_labelled_dp():
    for t in product(range(4),repeat=3):
        if sum(t)>8:
            continue
        xs=[Pl(r,1) for r,n in enumerate(t) for _ in range(n)]
        c=laws.fixed_unit_counts(t)
        assert c=={y:e.count for y,e in exact_spectrum(xs).entries.items()}
        assert sum(c.values())==prod(range(1,2*sum(t)-2,2))
        assert set(c)==set(region_points(t))
    with pytest.raises(ValueError):
        laws.fixed_unit_counts((2,-1,3))
    with pytest.raises(ValueError):
        laws.fixed_unit_counts((100,100,100))


def test_fixed_colour_mixture_equivalence():
    for n in range(1,9):
        mixture=Counter()
        for a in range(n+1):
            for b in range(n-a+1):
                w=comb(n,a)*comb(n-a,b)
                for y,count in laws.fixed_unit_counts((a,b,n-a-b)).items():
                    mixture[y.mag]+=w*count
        assert {m:Q(c,sum(mixture.values())) for m,c in mixture.items()}==laws.exact_law(n)


def test_uniform_split_by_gap_rankings():
    def recover(xs,ranks):
        if len(xs)==1:
            return xs[0]
        p=ranks.index(max(ranks))
        return combine(recover(xs[:p+1],ranks[:p]),recover(xs[p+1:],ranks[p+1:]))
    for n in range(1,6):
        sample=Counter(recover(tuple(Pl(r,1) for r in rays),perm).mag
                       for rays in product(range(3),repeat=n)
                       for perm in permutations(range(n-1)))
        assert tuple(sample[k] for k in range(n+1))==laws.exact_counts(n,'split')[-1]


@pytest.mark.parametrize("model",['comb','balanced','catalan','split'])
def test_moments_tree_parity_and_normalization(model):
    for n,row in enumerate(laws.exact_counts(30,model)[1:],1):
        expected=3**n*({'comb':1,'balanced':1,'catalan':laws.catalan(n-1),'split':factorial(n-1)}[model])
        assert sum(row)==expected and all(v==0 for j,v in enumerate(row) if (j-n)%2)
        first,second=laws.exact_moments(row)
        assert first**2 <= second <= n
        assert Q(row[-1],sum(row))==Q(1,3**(n-1))


def test_comb_limit_and_markov_equations():
    for n in (200,201):
        law=laws.exact_law(n,"comb")
        for j in range(n%2,12,2):
            assert abs(float(law[j]-laws.comb_limit(j)))<1e-6
    assert laws.comb_limit(0)==Q(1,2)
    assert laws.comb_limit(1)*Q(2,3)==laws.comb_limit(0)
    for r in range(1,20):
        assert laws.comb_limit(r)*Q(1,3)==laws.comb_limit(r+1)*Q(2,3)


def test_critical_truncations_and_second_moment_coefficient_identity():
    p=[0]+[laws.critical_size(n) for n in range(1,41)]
    rows=laws.exact_counts(40)
    A,B=zip(*((w*u,w*v) for w,row in zip(p,rows) for u,v in [laws.exact_moments(row)]))
    assert sum(A)**2<Q(3,2)
    for n in range(2,41):
        conv=sum(A[k]*A[n-k] for k in range(1,n))
        assert B[n]==sum(p[k]*B[n-k] for k in range(1,n))-conv/3
        c=sum(A[i]*A[j] for i in range(1,n) for j in range(1,n-i+1))
        assert B[n] <= n*p[n]*(1-Q(2,3)*c)


def test_float_vs_rationals_and_sampling():
    rows=laws.float_catalan(40)
    exact=laws.exact_counts(40)
    for n,row in enumerate(rows):
        assert np.max(np.abs(row-np.array([float(Q(v,sum(exact[n]))) for v in exact[n]])))<1e-12
    rng=Random(42)
    assert all(laws.sample_catalan(i,rng).mag%2==i%2 for i in range(1,200))
    proxy=laws.approximate_spine(rows,radius=32)
    assert proxy["invariant_residual_l1"]<2e-13
    assert abs(sum(proxy["radial"])-1)<1e-12


def test_fold_transition_small_words_and_fractional_probes():
    for n in range(6):
        for word in product(range(3),repeat=n):
            xs=[Pl(r,1) for r in word]
            f=compile_transition(xs)
            assert UnitWalk.encode(f).decode()==f
            deficits, shifts=prefix_deficits(xs)
            assert f.size<=3+sum(deficits)<=3+2*n
            for r in range(3):
                for m in range(2*n+3):
                    x=Pl(r,Q(m,2))
                    assert f(x)==left_fold(xs,x)
                    if x.mag>=deficits[r]:
                        assert f(x)==Pl(r,x.mag+shifts[r])


def test_fractional_composition_associative_and_exact_at_cuts():
    rng=Random(71)
    for _ in range(50):
        xs=tuple(Pl(rng.randrange(3),Q(rng.randrange(11),rng.randint(1,5))) for _ in range(18))
        a,b,c=map(compile_transition,(xs[:6],xs[6:12],xs[12:]))
        f=compile_transition(xs)
        assert a.then(b).then(c)==a.then(b.then(c))==f
        for r,starts in enumerate(f.starts):
            for j,cut in enumerate(starts):
                hi=starts[j+1] if j+1<len(starts) else cut+5
                for t in (cut,(cut+hi)/Q(2)):
                    x=Pl(r,t)
                    assert f(x)==left_fold(xs,x)


def test_fold_exponential_family_and_budget():
    for k in range(1,10):
        f=compile_transition(tent_chunk(k))
        assert sum(p.lo<2**k for p in f.rows[0])==2**k
        assert [f(Pl(0,j)).mag for j in range(2**k+1)]==[j%2 for j in range(2**k+1)]
    with pytest.raises(PieceLimit):
        compile_transition(tent_chunk(10),max_pieces=32)
    with pytest.raises(ValueError):
        UnitWalk.encode(compile_transition([Pl(0,Q(1,2))]))


def test_walk_payload_and_bits():
    for k in range(1,8):
        seen=set()
        for bits in product(range(2),repeat=k):
            f=compile_transition(distinguishing_chunk(bits))
            walk=UnitWalk.encode(f)
            assert len(walk.payload)<=(6*(2*k)+7)//8
            assert walk.decode()==f
            seen.add(walk)
        assert len(seen)==1<<k
    assert compile_transition([Pl(1,1)]*100_000).size==5
    with pytest.raises(PieceLimit):
        UnitWalk.encode(compile_transition([Pl(1,1)]*100), max_edges=10)


def test_certified_catalan_limit_and_rejection():
    from pathlib import Path
    import json
    from pleccative_bounds import verify_certificate, check_subsolution
    path=Path(__file__).resolve().parents[1]/"research"/"round7"/"limit_certificate.json"
    lo,hi,error=verify_certificate(path)
    assert Q("0.2674346277")<lo<=hi<Q("0.2674346281")
    assert 0<error<Q("1e-11")
    proof=json.loads(path.read_text())
    proof["drive_lower_numerators"]=[0, 3*(1<<proof["denominator_bits"])//4]
    with pytest.raises(ValueError):
        check_subsolution(proof)
