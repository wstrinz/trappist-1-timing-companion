"""Reconstruct the exact timing input outside the repository. Standard library only."""
import argparse, csv, hashlib, io, json, statistics, re
from fractions import Fraction as F
from html.parser import HTMLParser
from pathlib import Path
from urllib.request import urlopen,Request

URL='https://arxiv.org/html/2006.13826'
SOURCE='b71c2bd1b726ee371876f331c32d418fc8825daf990328314129f1c69cd619bb'
EXPECTED='38c1bf9922a0437c2b3439035f9cdf06851b0d0818347cffd7a2b4f270fff71c'
COLUMNS=['planet','epoch','midtime','quoted_error']
def sha(b):return hashlib.sha256(b).hexdigest()
def require(ok,msg):
    if not ok: raise ValueError(msg)
class Table(HTMLParser):
    def __init__(self):
        super().__init__()
        self.active=False
        self.rows=[]
        self.planet=None
        self.cell=None
    def handle_starttag(self,tag,attrs):
        if dict(attrs).get('id')=='A1.T13':self.active=True
        if not self.active:return
        if tag=='tr':self.row=[]
        if tag=='td':self.cell=[]
    def handle_data(self,s):
        if self.cell is not None:self.cell.append(s.strip())
    def handle_endtag(self,tag):
        if not self.active:return
        if tag=='td' and self.cell is not None:
            self.row.append(''.join(self.cell));self.cell=None
        if tag=='tr' and self.row:
            if self.row[0].startswith('TRAPPIST'):self.planet=self.row[0][-1]
            else:self.rows.append([self.planet,*self.row[:3]])
        if tag=='table':self.active=False
def encode(raw):
    rows=[]
    for p,j,t,w in raw:
        require(p in list('bcdefgh') and re.fullmatch(r'-?\d+',j) and
                all(re.fullmatch(r'\d+\.\d+',x) for x in (t,w)), 'Unexpected field in Table 13')
        rows.append([p,int(j),t,w])
    require(len(rows)==159==len({(p,j) for p,j,t,w in rows}),'Need all 159 distinct rows')
    obs=[];bad=[]
    for p in 'bcdefgh':
        group=sorted(r for r in rows if r[0]==p)
        pairs=[(j,F(t)) for _,j,t,_ in group]
        slope=statistics.median((t-u)/(j-i) for j,t in pairs for i,u in pairs if j>i)
        base=statistics.median(t-slope*j for j,t in pairs)
        for r in group:(obs if abs((F(r[2])-base)/slope-r[1])<F(1,5) else bad).append(r)
    require([(r[0],r[1]) for r in bad]==[('b',334),('d',90)],'Historical filter changed')
    obj=dict(columns=COLUMNS,observations=obs,rejected=bad,source=URL+'#A1.T13',
             source_sha256=SOURCE,units='BJD_TDB - 2450000 days')
    out=(json.dumps(obj,indent=1,sort_keys=True)+'\n').encode()
    require(sha(out)==EXPECTED,'Canonical input digest mismatch: '+sha(out))
    return out
def build(b,kind):
    if kind=='csv':
        r=csv.reader(io.StringIO(b.decode('utf-8-sig')))
        require(next(r)==COLUMNS,'Unexpected CSV header')
        return encode(r)
    if kind=='json':
        require(sha(b)==EXPECTED,'Incorrect JSON digest')
        return b
    parser=Table();parser.feed(b.decode('utf-8'));parser.close()
    return encode(parser.rows)
def main():
    ap=argparse.ArgumentParser()
    m=ap.add_mutually_exclusive_group(required=True)
    m.add_argument('--fetch',action='store_true')
    for k in ['html','csv','json']:m.add_argument('--'+k,type=Path)
    ap.add_argument('--out',type=Path,required=True)
    a=ap.parse_args()
    require(not a.out.resolve().is_relative_to(Path(__file__).resolve().parent),'Use a location outside the repository')
    if a.fetch:
        with urlopen(Request(URL,headers={'User-Agent':'TransitTimingReplay/1.0 (Table 13)'}),timeout=55) as f:
            require(f.geturl() in (URL,URL+'v1'),'Unexpected final source URL')
            b=f.read(8*1024**2+1)
        require(len(b)<=8*1024**2,'Unexpected HTML size')
        kind='html'
    else:
        kind=next(k for k in ['html','csv','json'] if getattr(a,k))
        b=getattr(a,kind).read_bytes()
    print(kind,'source SHA-256',sha(b))
    if kind=='html' and sha(b)!=SOURCE:
        print('HTML bytes differ from the historical capture. Only exact canonical data can pass.')
    data=build(b,kind)
    with a.out.open('xb') as f:f.write(data)
    print('PASS canonical input',sha(data))
if __name__=='__main__':main()
