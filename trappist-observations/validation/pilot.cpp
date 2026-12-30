#include "local.hpp"
using namespace cert;
int main(int argc,char**argv){
    environment();
    need(argc==7,"usage: pilot graph start degree variational step count");
    Center c(argv[1],atoi(argv[3]),atoi(argv[4]),atof(argv[5]));
    std::ifstream file(argv[2]);
    c.start(file);
    auto begin=std::chrono::steady_clock::now();
    double def=0,round=0;
    Limits geom;
    for(int it=1;it<=atoi(argv[6]);it++){
        c.advance();
        def=std::max(def,c.head);round=std::max(round,c.rnd);
        geom.merge(c.here);
        if(it==1 || it%250==0 || it==atoi(argv[6])){
            double dt=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();
            std::cout<<"steps "<<it<<" defect "<<def<<" rnd "<<round<<" floors "<<geom.l<<" "<<geom.pair<<" "<<geom.ang
                <<" ms "<<dt*1000/it<<" cx "<<std::setprecision(16)<<midpoint(c.state[0].x)<<std::endl;
        }
    }
}
