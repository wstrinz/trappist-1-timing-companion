"""Re-read the two historical source tables from hash-verified HTML copies.
Optional. Offline scoring uses the small pinned decimal inputs.
"""
from pathlib import Path
from hashlib import sha256
from fractions import Fraction as F
import statistics,re,sys,json

B=Path(__file__).resolve().parents[1]
P='bcdefgh'
def get(name):return json.loads((B/'inputs'/name).read_bytes())
def parse(f):
    return [(p,n,F(t),F(e)) for p,n,t,e in f]
def whole(pairs):
    # Legacy integrity screen reproduced with rational medians.
    slopes=[(t-u)/(m-n) for m,t in pairs for n,u in pairs if n<m]
    s=statistics.median(slopes)
    return statistics.median([t-s*n for n,t in pairs]),s
def linear(rows,p):
    pairs=[(n,t) for planet,n,t,e in rows if planet==p]
    n=len(pairs)
    a=sum(k for k,v in pairs)*F(1,n)
    b=sum(t for k,t in pairs)/n
    u=sum((k-a)*t for k,t in pairs)/sum((k-a)**2 for k,t in pairs)
    return b-a*u,u
def verify():
    tr=get('spitzer.json');old=get('legacy-jwst.json')
    obs=parse(tr['observations']);dropped=parse(tr['rejected'])
    assert len(obs)==157 and len(dropped)==2
    for p in P:
        loc,s=whole([(n,t) for planet,n,t,e in obs+dropped if planet==p])
        for planet,n,t,e in obs+dropped:
            if p==planet:assert (abs((t-loc)/s-n)<F('.20'))==((p,n,t,e) in obs)
        c,S=linear(obs,p)
        for planet,n,t,e in parse(old['agol']+old['other']):
            if p==planet:assert abs((t-c)/S-n)<F('.08')
    print('The rational median gate drops exactly b334 and d90. All historical identifiers pass.')
def tables(download=False):
    from bs4 import BeautifulSoup
    tr=get('spitzer.json');old=get('legacy-jwst.json')
    def source(slug,name,h):
        p=B/'scratch'/(name+'.html')
        if not p.exists() and download:
            import requests
            r=requests.get('https://arxiv.org/html/'+slug,timeout=55)
            r.raise_for_status()
            assert sha256(r.content).hexdigest()==h
            p.parent.mkdir(exist_ok=True)
            p.write_bytes(r.content)
        raw=p.read_bytes()
        assert sha256(raw).hexdigest()==h
        return BeautifulSoup(raw.decode('utf-8'),'html.parser')
    d=source('2006.13826','ducrot',tr['source_sha256'])
    allrows=[]
    for row in d.find(id='A1.T13').find_all('tr'):
        cells=[e.get_text(strip=True) for e in row.find_all('td')]
        if not cells:continue
        if cells[0].startswith('TRAPPIST'):planet=cells[0][-1]
        else:allrows.append((planet,int(cells[0]),F(cells[1]),F(cells[2])))
    assert sorted(allrows)==sorted(parse(tr['observations']+tr['rejected']))
    a=source('2409.11620','agol',old['agol_source_sha256']).get_text(' ',strip=True)
    excerpt=a.split('The measured times are for planet b:')[1].split('Each time is given')[0]
    groups=re.split('planet [c-h]:',excerpt)
    data=[(p,F(t),F(s)) for p,group in zip(P,groups,strict=True)
          for t,s in re.findall(r'(\d{4,5}\.\d+)\\pm (0\.\d+)',group)]
    assert data==[(p,t,s) for p,n,t,s in parse(old['agol'])]
    print('Exact historical input check passed for',len(allrows),'Spitzer and',len(data),'JWST pairs of values and printed errors.')
if __name__=='__main__':
    verify()
    if '--source' in sys.argv or '--download' in sys.argv:tables('--download' in sys.argv)

