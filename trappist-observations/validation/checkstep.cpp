// Independent local enclosure test. Integrate the first jet by strict Picard
// inclusions and order-32 tube Taylor tails on 16 subdivisions at 224 bits.
// Match to the separate polynomial-defect method at interior times too.
#include "green.hpp"
using namespace cert;
constexpr int bits=224;
struct Pair {
    double center=0, variation=0;
    void merge(const Pair& other) {
        center=std::max(center,other.center);
        variation=std::max(variation,other.variation);
    }
};
Pair compare(Center& c,Engine& high,Deriv& d,const std::vector<Ball>& path,double u,const double* dir){
    Ball t;arb_set_d(t.x,u);
    Pair error;
    for(int i=0;i<DIM;i++){
        Ball p,z,v,w,difference;
        for(int k=c.n;k>=0;k--){
            arb_mul(p.x,p.x,t.x,bits);arb_add(p.x,p.x,high.at(i,0,k),bits);
        }
        for(int k=c.m;k>=0;k--){
            arb_mul(z.x,z.x,t.x,bits);
            for(int j=0;j<DIM;j++){
                arb_set_d(v.x,dir[j]);arb_set_d(w.x,d.get(i,k)->y[j]);
                arb_addmul(z.x,v.x,w.x,bits);
            }
        }
        arb_sub(difference.x,path[2*i].x,p.x,bits);
        error.center+=sq(value(difference.x));
        arb_sub(difference.x,path[2*i+1].x,z.x,bits);
        error.variation+=sq(value(difference.x));
    }
    error.center=upper(std::sqrt(error.center));
    error.variation=upper(std::sqrt(error.variation));
    return error;
}
Pair execute(const char *graph,const char *initial,double h,int axis) {
    Center c(graph,32,16,h);
    std::ifstream data(initial);
    c.start(data);
    Deriv d(c);
    double q[DIM],len=0;
    Engine independent(graph,bits,32,1);
    std::vector<Ball> path(2*(DIM+2));
    for(int i=0;i<DIM+2;i++)arb_set(path[2*i].x,c.state[i].x);
    rational(path[2*DIM].x,"13073/1000000000",bits);
    for(int i=0;i<DIM;i++){
        q[i]=axis>=0?double(i==axis):double(((i*11)%9)-4)/32.;
        len+=sq(q[i]);
        arb_set_d(path[2*i+1].x,q[i]);
    }
    need(len<=1. && len>0.,"unit variation");
    // The 144-bit coefficient enclosure alone can exceed the truncation
    // error. Re-evaluate the SAME exact polynomial at higher precision.
    auto start=c.state;
    rational(start[DIM].x,"13073/1000000000",bits);
    Engine high(graph,bits,33,0);
    high.expansion(start,c.step,33);
    c.advance();d.advance();
    for(int j=0;j<DIM;j++)for(int k=0;k<=32;k++)
        need(arb_overlaps(c.g.at(j,0,k),high.at(j,0,k)),"center coefficient");
    Pair worst;
    Ball delta;arb_set_d(delta.x,h/16.);
    for(int k=1;k<=16;k++){
        independent.step(path,delta,0);
        if(k%4==0)worst.merge(compare(c,high,d,path,double(k)/16.,q));
    }
    std::cout<<std::setprecision(13)<<"side "<<h<<" variation "<<axis
        <<" center "<<worst.center<<" budget "<<1.5*c.head
        <<" tangent "<<worst.variation<<" budget "<<1.5*d.residual+6.*c.head<<std::endl;
    need(worst.center<1.5*c.head,"center comparison");
    need(worst.variation<1.5*d.residual+6.*c.head,"tangent comparison");
    return worst;
}
int main(int argc,char**argv){
    try{
        environment();
        need(argc==4,"usage: checkstep graph first second");
        for(int axis:{0,2,-1}){
            execute(argv[1],argv[2],.125,axis);
            execute(argv[1],argv[3],-.125,axis);
        }
        std::cout<<"Passed six signed continuous jet comparisons and 24 interior or endpoint evaluations."<<std::endl;
    }catch(const std::exception&e){std::cerr<<e.what()<<std::endl;return 1;}
    return 0;
}

