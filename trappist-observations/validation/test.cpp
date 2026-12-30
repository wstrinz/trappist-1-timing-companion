#include "green.hpp"
using namespace cert;
int main(int argc,char**argv){
    environment();
    need(argc==7,"usage: test graph start degree variational step count");
    Center c(argv[1],atoi(argv[3]),atoi(argv[4]),atof(argv[5]));
    std::ifstream file(argv[2]);
    c.start(file);
    Deriv d(c);
    Green grid;
    auto begin=std::chrono::steady_clock::now();
    for(int it=1;it<=atoi(argv[6]);it++){
        c.advance();
        d.advance();
        grid.push(c,d);
        if(it==1 || it%250==0 || it==atoi(argv[6])){
            double dt=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();
            std::cout<<"at "<<it<<" ms "<<dt*1000/it;
            grid.screen(std::cout);
            std::cout<<std::endl;
        }
    }
    grid.log(std::cout);std::cout<<std::endl;
}
