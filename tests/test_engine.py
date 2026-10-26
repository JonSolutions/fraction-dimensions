import json, os, re, subprocess
from decimal import Decimal, getcontext
import pytest

getcontext().prec=60
HERE=os.path.dirname(__file__)
CORPUS=json.load(open(os.path.join(HERE,'corpus.json')))
PRESS=json.load(open(os.path.join(HERE,'pressure_calibration.json')))
DEC=re.compile(r'^[0-9]+\.[0-9]{12,}$')
SDEC=re.compile(r'^-?[0-9]+\.[0-9]{12,}$')

DIM_TOL=Decimal('2e-9')
LYAP_TOL=Decimal('2e-5')
FLUX_TOL=Decimal('2e-7')
PRESS_TOL=Decimal('2e-10')

def _drop_privs():
    os.setgroups([])
    os.setgid(65534)
    os.setuid(65534)

def run(req, timeout=240):
    raw=json.dumps(req,separators=(',',':')).encode()
    p=subprocess.run(['python3','/app/cfdim.py'],input=raw,stdout=subprocess.PIPE,stderr=subprocess.PIPE,
                     cwd='/tmp',timeout=timeout,preexec_fn=_drop_privs,env={**os.environ,'PYTHONHASHSEED':'0'})
    assert p.returncode==0, f'cfdim.py exited {p.returncode}: {p.stderr[:500].decode(errors="replace")}'
    assert len(p.stdout)<=2_000_000, 'output too large'
    try:return json.loads(p.stdout)
    except Exception as e:pytest.fail(f'invalid JSON output: {e}: {p.stdout[:300]!r}')

def chk_num(v, signed=False):
    assert isinstance(v,str)
    assert (SDEC if signed else DEC).match(v), f'bad decimal string: {v!r}'
    return Decimal(v)

def check_result(got, item):
    assert isinstance(got,dict) and set(got)=={'dimension','lyapunov','edge_flux'}
    exp=item['expected']
    d=chk_num(got['dimension']); l=chk_num(got['lyapunov'])
    assert abs(d-Decimal(str(exp['dimension'])))<=DIM_TOL
    assert abs(l-Decimal(str(exp['lyapunov'])))<=LYAP_TOL
    assert isinstance(got['edge_flux'],list) and len(got['edge_flux'])==len(item['case']['edges'])
    vals=[chk_num(x) for x in got['edge_flux']]
    for a,b in zip(vals,exp['edge_flux']):
        assert abs(a-Decimal(str(b)))<=FLUX_TOL
    assert abs(sum(vals)-Decimal(1))<=Decimal('2e-7')


def test_gate_rejects_legacy_shortcuts():
    # Finite cases make this gate fast. Their dimensions are easy, but the
    # equilibrium edge flux requires the left/right Perron pairing and rejects
    # the legacy right-vector-only shortcut before expensive corpus tests run.
    idx=[10,20]
    got=run([CORPUS[i]['case'] for i in idx],timeout=30)
    assert isinstance(got,list) and len(got)==len(idx)
    for g,i in zip(got,idx): check_result(g,CORPUS[i])


def test_hidden_solve_corpus():
    req=[x['case'] for x in CORPUS]
    got=run(req,timeout=240)
    assert isinstance(got,list) and len(got)==len(CORPUS)
    for g,item in zip(got,CORPUS):check_result(g,item)


def test_pressure_queries():
    req=[]; expected=[]
    for p in PRESS:
        c=CORPUS[p['index']]
        req.append({'case':c['case'],'pressure_at':p['pressure_at']})
        expected.append(p['log_rho'])
    got=run(req,timeout=180)
    assert isinstance(got,list) and len(got)==len(req)
    for g,ex in zip(got,expected):
        assert isinstance(g,dict) and set(g)=={'log_rho'}
        assert isinstance(g['log_rho'],list) and len(g['log_rho'])==len(ex)
        for a,b in zip(g['log_rho'],ex):
            aa=chk_num(a,signed=True)
            assert abs(aa-Decimal(b))<=PRESS_TOL
