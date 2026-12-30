"""Generate or check an exact-integer two-variable polynomial defect ledger.
Requires only a standard C++17 compiler with __int128 and Python 3.10+.
"""
from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
from math import isqrt
import tempfile,subprocess,json,gzip,sys,os
B=Path(__file__).resolve().parents[1]
BASE=B.parent
RES=B/'results'
D=16
N=16
S=1<<56
L=(D+1)*(D+2)//2
TAPE=RES/'surface.gz'
LOG=RES/'surface.log.gz'
INFO=RES/'surface.json'
if not __debug__:raise RuntimeError('Use assertions')
def digest(v):return sha256(v).hexdigest()
def initial(count=N):
    def get(name,expected):
        path=BASE/name
        v=path.read_bytes()
        assert digest(v)==expected
        return json.loads(v) if name.endswith('json') else v.decode('ascii').splitlines()
    graph=get('trappist-full-orbit/adm-2.graph','5bfb4c24cf0283387a0192c53968bd185eafa7d72190ecfed909cc4b385af68a')
    assert graph[0]=='28 2791'
    lines=[graph[0]+' '+str(count)+' '+str(D)]
    for c in graph[1:]:
        if c.startswith('c '):
            val=F(c[2:])*S
            c='c '+str(round(val))+' '+str(int(val!=round(val)))
        lines.append(c)
    chart=get('trappist-mass-continuation/inputs/chart35-proposal.json','7def8e4620d9f1d2217f00c9c845b349dd25e45b8b9052b52a4da9a0f4658d16')
    poly=get('trappist-full-orbit/family-polynomial.json','144aebf0506d1746f4fae324498b803774052ab38916bf235df119292c00a769')
    assert poly['exact_phase']=={'1':'0','5':chart['phase_y_d']}
    p=[[F(z) for z in r] for r in poly['coefficients']]
    for j,x in poly['exact_phase'].items():
        p[0][int(j)]=F(x)
        assert all(v[int(j)]==0 for v in p[1:])
    assert len(p)==13 and all(len(v)==2018 for v in p)
    md=F(chart['masses'][2])
    h=F(poly['parameter_size'])
    assert md==F('.000013073') and h==F('1e-8')
    def line(v,r=None):
        assert len(v)==13
        u=[round(t*S) for t in v]
        assert sum(abs(z*S-m) for z,m in zip(v,u,strict=True))<=F(13,2)
        if r:u.append(r)
        lines.append(' '.join(map(str,u)))
    line([md,h]+[F(0)]*11,2)
    assert 4<=count<=96 and F('1e-16')*S/count+F(13,2)<10
    line([v[-2]/count for v in p],10)
    for j in range(2016):line([v[j] for v in p])
    return ('\n'.join(lines)+'\n').encode('ascii')
def check(log,buf,bytecode):
    rows=log.decode('ascii').splitlines()
    tag,t,d,n,s=rows.pop(0).split()
    count,panels=int(t),int(n)
    assert tag=='S' and int(d)==D and int(s)==S
    assert len(rows)==count*panels+1 and rows.pop()=='end'
    assert len(buf)==count*panels*L*28*8
    assert 4<=count<=96 and 1<=panels<=72
    cap=F('2.1')*151/(72*count)
    assert 0<cap<2
    # exp(x) <= 1 + x/(1-x/2) for 0 <= x < 2.
    growth=1+cap/(1-cap/2)
    H=10**19
    def upper(x):return -((-x*H)//1)
    field=(BASE/'trappist-spatial-range/range.json').read_bytes()
    assert digest(field)=='d8615040333329b87bbaad2b4aa74f201673cc1a5251736b034829fa6662fee6'
    c=json.loads(field)['field']
    assert F(c['first'])<F('2.1') and F(c['pad'])>=F('1e-5')
    init=upper(6*(F('1e-16')+F(13,2*S)))
    log_max=[]
    for i in range(panels):
        z=init;block=[]
        for j in range(count):
            a,b,*v=list(map(int,rows[i*count+j].split()))
            assert (a,b)==(i,j) and len(v)==28 and min(v)>=0
            err=F(isqrt(sum(t*t for t in v))+1,S)
            z=upper((F(z,H)+err)*growth)
            block.append([upper(err),z])
        log_max.append(block)
    lim=max(x for w in log_max for x,z in w)
    peak=max(z for w in log_max for x,z in w)
    print('Panels',panels,'steps per panel',count,'highest residual',lim/H,'continuous Euclidean',peak/H,flush=True)
    return dict(degree=D,scale=S,steps=count,panels=panels,grid=H,growth=growth,initial=init,
                tape=digest(buf),graph=digest(bytecode),log=digest(log),errors=log_max,
                defect=F(lim,H),continuous=F(peak,H))
def metadata():
    log=gzip.decompress(LOG.read_bytes())
    buf=gzip.decompress(TAPE.read_bytes())
    z=check(log,buf,initial())
    assert z['panels']==72 and z['steps']==N and z['continuous']<F('1e-7')
    assert json.loads(INFO.read_bytes())==json.loads(json.dumps(z,default=str))
    return z,buf

def main(mode,panels=72,count=N):
    assert mode in ('emit','pilot','check') and 1<=panels<=72
    if mode=='check':metadata()
    if mode!='pilot':assert count==N and panels==72
    if mode=='emit':assert not any(p.exists() for p in (TAPE,LOG,INFO))
    graph=initial(count)
    with tempfile.TemporaryDirectory() as root:
        root=Path(root)
        compiler=os.environ.get('CXX','c++')
        cmd=[compiler,'-O3','-std=c++17','-Wall','-fno-fast-math','-ffp-contract=off',
              str(B/'validation/surface.cpp'),'-o',str(root/'surface')]
        subprocess.run(cmd,check=True)
        data=root/'input';data.write_bytes(graph)
        out=root/'coefficients'
        log=root/'residual'
        if mode=='check':out.write_bytes(gzip.decompress(TAPE.read_bytes()))
        subprocess.run([str(root/'surface'),'check' if mode=='check' else 'emit',str(data),
                        str(out),str(log),str(panels)],check=True)
        v,w=log.read_bytes(),out.read_bytes()
        z=check(v,w,graph)
        if mode=='pilot':return
        assert z['continuous']<F('1e-7')
        if mode=='emit':
            for p,b in [(LOG,v),(TAPE,w)]:
                with p.open('xb') as f:f.write(gzip.compress(b,compresslevel=6,mtime=0))
            with INFO.open('xb') as f:f.write((json.dumps(z,default=str,indent=1,sort_keys=True)+'\n').encode())
        assert v==gzip.decompress(LOG.read_bytes())
        assert metadata()[0]==z
        print('Authenticated native surface',digest(INFO.read_bytes()),flush=True)
        # Corrupt the first time-independent coefficient. The native verifier
        # must stop on entrance equality, even before comparing any digest.
        with out.open('r+b') as f:
            x=f.read(1);f.seek(0);f.write(bytes([x[0]^1]))
        res=subprocess.run([str(root/'surface'),'check',str(data),str(out),str(log),str(panels)],
                capture_output=True)
        assert res.returncode and b'discontinuous initial polynomial' in res.stderr
        print('Rejected changed entrance coefficient',flush=True)
if __name__=='__main__':main(sys.argv[1],*map(int,sys.argv[2:]))
