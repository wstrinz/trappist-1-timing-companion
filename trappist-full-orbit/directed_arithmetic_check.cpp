#include <algorithm>
#include <cstdint>
#include <stdexcept>
#include <iostream>
#include "directed_columns.hpp"

struct Exact{
    arb_t x;
    Exact(){arb_init(x);}
    ~Exact(){arb_clear(x);}
};
void check(Interval enclosing,arb_srcptr value){
    Exact low,high;ci_to_arb(low.x,enclosing.lo);ci_to_arb(high.x,enclosing.hi);
    if(!arb_le(low.x,value)||!arb_le(value,high.x))throw std::runtime_error("missed reference value");
}
int main(){
    set_directed_rounding();
    uint64_t state=92178743;
    auto integer=[&](){state=state*6364136223846793005ULL+1442695040888963407ULL;return state;};
    auto number=[&](){
        int exp=int(integer()%140)-100;
        auto m=static_cast<long double>(integer()>>1);
        return std::ldexp((integer()>>63)?m:-m,exp);
    };
    for(int i=0;i<4000;i++){
        long double a=number(),b=number(),c=number(),d=number();
        if(i%4==0)b=a;if(i%8==0)d=c;if(i%12==0)b=0;if(i%15==0)c=-a;
        Interval x={std::min(a,b),std::max(a,b)},y={std::min(c,d),std::max(c,d)},z;
        for(auto p:{x.lo,x.hi})for(auto q:{y.lo,y.hi}){
            Exact u,v,w;ci_to_arb(u.x,p);ci_to_arb(v.x,q);
            arb_add(w.x,u.x,v.x,384);ci_add(&z,&x,&y,0);check(z,w.x);
            arb_sub(w.x,u.x,v.x,384);ci_sub(&z,&x,&y,0);check(z,w.x);
            arb_mul(w.x,u.x,v.x,384);ci_mul(&z,&x,&y,0);check(z,w.x);
            if(y.lo>0||y.hi<0){arb_div(w.x,u.x,v.x,384);ci_div(&z,&x,&y,0);check(z,w.x);}
            if(x.lo>=0){arb_sqrt(w.x,u.x,384);ci_sqrt(&z,&x,0);check(z,w.x);}
            check(ci_bounds(u.x),u.x);
        }
    }
    if(std::fegetround()!=FE_DOWNWARD)return 1;
    std::cout<<"4000 endpoint rectangles passed 384-bit reference comparisons\n";
}
