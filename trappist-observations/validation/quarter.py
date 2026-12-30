"""Alternative signed-step validator from the same sources.

Use four subintervals for geometry, change only the Gronwall multipliers,
and request a different step with its own distinct replay marker.
"""
from pathlib import Path
from tempfile import TemporaryDirectory
import shutil,sys,os
import native
here=Path(__file__).resolve().parent
HASH={
'local.hpp':'ae43a8282b7aed350626b52d565e57ad9acdb4291067bff1153f4de6550aea0e',
'tangent.hpp':'e15e9a7394fff170d2ba9ee37cb51c01d70e633df2775c5123a964250fa5d746',
'green.hpp':'99578343f6ca42cdd89eef4aadb4076b0c86b3e26d75467e57edd2b05f993976',
'solve.cpp':'b51de94e66b9335cd18b77dc2489acb563237531ed5ab8f49a70ecb1f2c81302',
'native.py':'4c976c61fdb619026a4906332746e3c535fcb847350294fb9f99e821599693e6'}
QUARTERS=r'''
    double tau=.125;
    Point ball(int i,int j=-1)const{
        const auto&x=a[i];const auto&y=a[i+1];
        double vx=x.p[0],vy=y.p[0],wx=x.p[1],wy=y.p[1],ax=x.p[2],ay=y.p[2];
        double r=x.conv+y.conv+x.end[3]+y.end[3];
        if(j>=0){
            const auto&X=a[j];const auto&Y=a[j+1];
            vx-=X.p[0];vy-=Y.p[0];wx-=X.p[1];wy-=Y.p[1];ax-=X.p[2];ay-=Y.p[2];
            r+=X.conv+Y.conv+X.end[3]+Y.end[3];
        }
        need(x.sum<10 && y.sum<10,"state size");
        // |u-tau| <= 1/8 and |u^2-tau^2| <= 2/8 for 0<=u<=1.
        r+=.125*std::sqrt(sq(wx)+sq(wy))+.25*std::sqrt(sq(ax)+sq(ay));
        return {vx+tau*(wx+tau*ax),vy+tau*(wy+tau*ay),upper(r+1.e-12)};
    }
'''
def replace(doc,start,stop):
    assert doc.count(start)==1,start
    return doc.replace(start,stop)
def build(name):
    assert native.digest(here/name)==HASH[name]
    s=(here/name).read_text()
    if name=='local.hpp':
        s=replace(s,'std::abs(h)<=.125','std::abs(h)==.25')
        s=s[:s.index('    Point ball(')]+QUARTERS+s[s.index('    void geometry()'):]
        s=replace(s,'here={};','here={};\n        for(tau=.125;tau<1.;tau+=.25)')
    elif name=='green.hpp':
        s=replace(s,'1.5*c.head','2.2*c.head')
        s=replace(s,'1.5*d.residual','2.2*d.residual')
        s=replace(s,'std::sqrt(count)*3.','std::sqrt(count)*18.')
    elif name=='solve.cpp':
        s=replace(s,'std::abs(c.h)==.125 || std::abs(c.h)==.0625 || std::abs(c.h)==.03125','std::abs(c.h)==.25')
        s=replace(s,'"S2 "','"S4 "')
    return s
def run(args):
    if not __debug__:raise RuntimeError('Enable assertions')
    assert native.digest(here/'native.py')==HASH['native.py']
    # Keep the pinned file paths for the libraries and graph.
    with TemporaryDirectory() as folder:
        root=Path(folder)
        dst=root/'work/validation'
        dst.mkdir(parents=True)
        upstream=root/'trappist-full-orbit'
        upstream.mkdir()
        shutil.copyfile(native.source/'interval_flow.cpp',upstream/'interval_flow.cpp')
        for name in list(HASH)[:-1]:
            (dst/name).write_text(build(name))
        save=native.unpack
        def unpack(path):
            native.here=here
            libs=save(path)
            native.here=dst
            return libs
        native.unpack=unpack
        native.here=dst
        native.run('solve',args)
if __name__=='__main__':run(sys.argv[1:])

