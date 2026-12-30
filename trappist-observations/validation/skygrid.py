"""Optional output during a native signed replay: quantized x,y at each knot.

The state bounds remain those of the native solver. Never use samples
alone to infer a continuous signed phase or an event count.
"""
import quarter as q
from quarter import Path,native
import sys
here=Path(__file__).resolve().parent
header=r'''
// Additional output only, signed little-endian pairs in 1e-8 units.
struct KnotLog{
    std::ofstream out;
    explicit KnotLog(const std::string&path):out(path+".xy",std::ios::binary){
        need(bool(out),"coordinate stream");
    }
    void save(Center&c){
        for(int j=0;j<21;j++)if(j%3!=2){
            need(arb_is_exact(c.state[j].x),"non-dyadic knot");
            double u=midpoint(c.state[j].x);
            need(std::abs(u)<6,"coordinate magnitude");
            int32_t t=static_cast<int32_t>(std::llround(u*1.e8));
            // Check against exact Arb knot (including the conversion).
            Ball a,b;
            arb_mul_ui(a.x,c.state[j].x,100000000,144);
            arb_sub_si(a.x,a.x,t,144);arb_abs(a.x,a.x);
            arb_one(b.x);
            need(arb_lt(a.x,b.x),"coordinate conversion");
            uint32_t raw=static_cast<uint32_t>(t);
            for(int i=0;i<4;i++)out.put(static_cast<char>((raw>>(8*i))&255U));
        }
        need(bool(out),"save coordinates");
    }
};
'''
def code(name,wide=False):
    assert name in q.HASH and native.digest(here/name)==q.HASH[name]
    source=original(name) if wide else (here/name).read_text()
    if name=='solve.cpp':
        source=q.replace(source,'struct Passage {',header+'\nstruct Passage {')
        source=q.replace(source,'Passage times(c,argv[7]);','Passage times(c,argv[7]);\n        KnotLog grid_xy(argv[7]);grid_xy.save(c);')
        source=q.replace(source,'times.process(k);','times.process(k);grid_xy.save(c);')
        source=q.replace(source,'times.stream<<"Z ";','grid_xy.out.close();need(bool(grid_xy.out),"close coordinates");\n        times.stream<<"Z ";')
    return source
original=q.build
def run(args):
    if not __debug__:raise RuntimeError('Assertions required')
    assert len(args)==6
    start,n,m,h,count,file=args
    wide=abs(float(h))==.25
    assert (n,m)==(('40','20') if wide else ('32','16'))
    assert abs(float(h)) in (.125,.25)
    f=Path(file);g=Path(file+'.xy')
    assert not f.exists() and not g.exists() and Path(start).is_file()
    q.build=lambda name:code(name,wide)
    try:q.run(args)
    finally:q.build=original
    assert g.stat().st_size==56*(int(count)+1)
    print('Coordinates',g.name,native.digest(g))
if __name__=='__main__':run(sys.argv[1:])
