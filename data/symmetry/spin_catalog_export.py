"""Validate SPGENPOS integer matrices, reduce generators, write exact GAP data.

Input is the cached factual snapshot made by spin_catalog_fetch.py.
The generated matrices use Cartesian column vectors. Source hexagonal bases
are converted independently in real and spin space with B M B^-1.
"""
import collections, functools, gzip, hashlib, json, pathlib
import sympy as sy

ROOT = pathlib.Path(__file__).resolve().parent
I = (1,0,0,0,1,0,0,0,1)
Q = (2,-1,0,-1,2,0,0,0,2)  # Twice the hexagonal metric.
B = sy.Matrix([[1, -sy.Rational(1,2),0],[0,sy.sqrt(3)/2,0],[0,0,1]])
BI = B.inv()

def mat(m): return tuple(x for row in m for x in row)
def mul(a,b): return tuple(sum(a[i*3+k]*b[k*3+j] for k in range(3)) for i in range(3) for j in range(3))
def trans(a): return tuple(a[j*3+i] for i in range(3) for j in range(3))
def pmul(a,b): return mul(a[0],b[0]), mul(a[1],b[1])
def det(a): return a[0]*(a[4]*a[8]-a[5]*a[7])-a[1]*(a[3]*a[8]-a[5]*a[6])+a[2]*(a[3]*a[7]-a[4]*a[6])

def closure(gens, expected):
    result = {(I,I)}
    todo = collections.deque(result)
    while todo:
        x = todo.popleft()
        for g in gens:
            y = pmul(x,g)
            if y not in expected:
                raise ValueError('source operation list is not closed')
            if y not in result:
                result.add(y)
                todo.append(y)
    return result

def strq(q):
    q=sy.simplify(q)
    if q.is_Rational:
        return str(q)
    quotient=sy.simplify(q/sy.sqrt(3))
    if quotient.is_Rational:
        return '('+str(quotient)+'*ER(3))'
    raise ValueError(('unexpected algebraic entry',q))

@functools.lru_cache(None)
def gapmatrix(a, hexa):
    original=sy.Matrix(3,3,a)
    m=original
    if hexa:
        m=B*m*BI
    assert sy.simplify(m.T*m)==sy.eye(3)
    assert sy.simplify(m.trace()-original.trace())==0
    assert sy.simplify(m.det()-original.det())==0
    return '['+','.join('['+','.join(strq(m[i,j]) for j in range(3))+']' for i in range(3))+']'

def quote(value):
    return json.dumps(value, ensure_ascii=True)

def main():
    source=ROOT/'spin_catalog_raw.json'
    if source.exists():
        raw=source.read_bytes()
    else:
        raw=gzip.decompress((ROOT/'spin_catalog_raw.json.gz').read_bytes())
    data=json.loads(raw)
    finite=[e for e in data if not e['continuous']]
    continuous=[e for e in data if e['continuous']]
    assert len(finite)==1127 and len(continuous)==122
    counts=collections.Counter()
    output=['# Exact finite SPGENPOS catalogue snapshot, retrieved 2026-10-28.',
        '# Source: https://cryst.ehu.es/cgi-bin/cryst/programs/spingroups/spgenpos.pl',
        '# Reference: Elcoro et al., arXiv:2606.19254v1 (2026), supporting information.',
        '# 1127 finite groups; the 122 continuous collinear IDs are listed separately.',
        '# Matrices act on Cartesian column vectors; original hexagonal bases converted.',
        '# Factual operation matrices; see spin_catalog_provenance.txt for attribution.',
        'BindGlobal("FFSPT_ST_SPIN_CATALOG", [']
    report=[]
    for e in finite:
        assert e['spinParent'] is not None, e['id']
        expected={(mat(p['realSpace']),mat(p['spinSpace'])) for p in e['operations']}
        assert len(expected)==len(e['operations']), ('duplicate source operations',e['id'])
        assert (I,I) in expected, ('missing identity',e['id'])
        for p in expected:
            for j,space in enumerate(('realBasis','spinBasis')):
                metric=Q if e[space]=='hexagonal-120' else I
                assert mul(mul(trans(p[j]),metric),p[j])==metric, ('metric', e['id'],space,p[j])
                assert det(p[j]) in (-1,1)
        generators=[]
        subgroup={(I,I)}
        for p in e['operations']:
            pair=mat(p['realSpace']),mat(p['spinSpace'])
            if pair not in subgroup:
                generators.append(pair)
                subgroup=closure(generators,expected)
        assert subgroup==expected
        # Give the trivial group one identity generator for GAP's Group(list).
        if not generators: generators=[(I,I)]
        cols=[f'id:={quote(e["id"])}', f'name:={quote("SPGENPOS " + e["id"])}',
            f'parent:={e["parent"]}',f'spinParent:={e["spinParent"]}',
            f'type:={quote(e["request"]["type"])}','continuous:=false',
            f'order:={e["order"]}',f'litvin:={int(e["id"].split(".")[1])}',
            f'realBasis:={quote(e["realBasis"])}',f'spinBasis:={quote(e["spinBasis"])}',
            'matrixBasis:="cartesian"']
        gs=['rec(realSpace:='+gapmatrix(p[0],e['realBasis']=='hexagonal-120')+',spinSpace:='+gapmatrix(p[1],e['spinBasis']=='hexagonal-120')+')' for p in generators]
        cols.append('generators:=['+','.join(gs)+']')
        output.append('  rec('+','.join(cols)+'),')
        counts[e['request']['type']]+=1
        source_html=ROOT/'spin_catalog_cache'/('ops_'+__import__('re').sub(r'[^a-zA-Z0-9_.-]','_',e['id'])+'.html')
        source_hash=hashlib.sha256(source_html.read_bytes()).hexdigest() if source_html.exists() else e.get('sourceSHA256')
        report.append(dict(id=e['id'],order=e['order'],generators=len(generators),realBasis=e['realBasis'],spinBasis=e['spinBasis'],sourceSHA256=source_hash))
    output[-1]=output[-1].removesuffix(',')
    output.append(']);')
    output.append('BindGlobal("FFSPT_ST_SPIN_CONTINUOUS_IDS", [')
    output.append(','.join(quote(e['id']) for e in continuous))
    output.append(']);')
    (ROOT/'spin_catalog_data.gi').write_text('\n'.join(output)+'\n')
    (ROOT/'spin_catalog_validation.json').write_text(json.dumps(dict(counts=dict(counts),finite=len(finite),continuousExcluded=len(continuous),maxOrder=max(e['order'] for e in finite),maxGenerators=max(e['generators'] for e in report),checks=['all source operations unique','identity present','all source matrices preserve source metrics','source determinants are +/-1','generator closure equals full source operation list','Cartesian generators orthogonal','Cartesian generator traces and determinants equal source values'],entries=report),indent=2))
    print('Validated',dict(counts),'finite',len(report),'continuous excluded',len(continuous),'maxorder',max(e['order'] for e in finite),'maxgens',max(e['generators'] for e in report),flush=True)

if __name__=='__main__': main()
