"""Independent xy via a cheaper signed center only, at a different degree.

Use no tangent matrix from this run. views/coupling.py places its *knots*
in the archived tubes with the previously certified matrix-product bound.
"""
from skygrid import Path,native,header
import quarter,sys
driver=r'''
#include "local.hpp"
using namespace cert;
''' + header + r'''
int main(int argc,char**argv){
    try{
        environment();
        need(argc==8,"args graph state degree low step count output");
        Center c(argv[1],atoi(argv[3]),atoi(argv[4]),atof(argv[5]));
        int count=atoi(argv[6]);
        need(std::abs(c.h)==.125 && count>0 && count<=108800,"interval");
        std::ifstream file(argv[2]);c.start(file);
        std::ofstream result(argv[7]);
        result<<"C1 "<<c.n<<" "<<c.m<<" "<<c.h<<" "<<count<<std::endl;
        KnotLog knots(argv[7]);knots.save(c);
        auto start=std::chrono::steady_clock::now();
        double high=0.;
        Limits env;
        for(int j=0;j<count;j++){
            c.advance();
            env.merge(c.here);
            high=std::max(high,upper(1.5*c.head+c.rnd));
            knots.save(c);
            if(!j || (j+1)%1000==0 || j==count-1){
                auto sec=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
                std::cout<<"at "<<j+1<<" ms "<<sec*1000/(j+1)<<" max defect "<<high<<std::endl;
                result<<"R "<<j+1<<" "<<std::setprecision(17)<<high<<" "<<env.l<<" "<<env.u<<" "
                      <<env.pair<<" "<<env.speed<<" "<<env.ang<<std::endl;
                need(bool(result),"checkpoint");
            }
        }
        knots.out.close();need(bool(knots.out),"finish xy");
        result<<"Z "<<count<<std::endl;
        result.close();need(bool(result),"output");
    }catch(const std::exception&e){std::cerr<<e.what()<<std::endl;return 1;}
    return 0;
}
'''
def code(name):
    source=Path(__file__).resolve().parent/name
    assert native.digest(source)==quarter.HASH[name]
    if name=='solve.cpp':return driver
    return source.read_text()
def run(args):
    assert len(args)==6
    start,n,m,h,count,file=args
    assert 24<=int(n)<=32 and int(m)==16 and abs(float(h))==.125
    f=Path(file);g=Path(file+'.xy')
    assert not f.exists() and not g.exists() and Path(start).is_file()
    old=quarter.build
    try:
        quarter.build=code
        quarter.run(args)
    finally:quarter.build=old
    assert g.stat().st_size==56*(int(count)+1)
    print('Coordinates',g.name,native.digest(g))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    run(sys.argv[1:])

