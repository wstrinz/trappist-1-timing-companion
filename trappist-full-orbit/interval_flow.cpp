// Native outward Taylor jets of the arithmetic graph generated from pilot31.f.
#include <flint/arb.h>
#include <flint/fmpq.h>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <string>
#include <algorithm>
struct Ball {
    arb_t x;
    Ball(){arb_init(x);}
    Ball(const Ball& b){arb_init(x);arb_set(x,b.x);}
    Ball& operator=(const Ball& b){arb_set(x,b.x);return *this;}
    ~Ball(){arb_clear(x);}
};
struct Op {char kind;int a=-1,b=-1;};
struct Engine {
    int n,total,order,dirs,stride,prec;
    std::vector<Op> ops;
    std::vector<int> output;
    arb_ptr data=nullptr;
    Ball tmp,tmp2;
    arb_ptr at(int id,int d,int k=0){return data+(id*dirs+d)*stride+k;}
    Engine(const char* graph,int p,int o,int d):order(o),dirs(d+1),stride(o+1),prec(p){
        std::ifstream file(graph);
        if(!(file>>n>>total)||n<1||n>42||total<1||total>100000)throw std::runtime_error("graph header");
        data=_arb_vec_init(total*dirs*stride);
        for(int i=0;i<total;i++){
            Op v;file>>v.kind;
            if(v.kind=='c'){
                std::string s;file>>s;fmpq_t q;fmpq_init(q);
                if(fmpq_set_str(q,s.c_str(),10))throw std::runtime_error("constant");
                arb_set_fmpq(at(i,0),q,prec);fmpq_clear(q);
            }else{
                file>>v.a;
                if(v.kind=='+'||v.kind=='-'||v.kind=='*')file>>v.b;
                if(v.kind=='x'){if(i!=v.a||i>=n+2)throw std::runtime_error("input order");}
                else if(v.a<0||v.a>=i||v.b>=i)throw std::runtime_error("graph order");
            }
            ops.push_back(v);
        }
        for(int i=0;i<n;i++){int j;if(!(file>>j)||j<0||j>=total)throw std::runtime_error("output");output.push_back(j);}
    }
    ~Engine(){_arb_vec_clear(data,total*dirs*stride);}
    void conv(arb_ptr z,int a,int da,int b,int db,int k,int start,int count,bool accumulate=false,bool subtract=false){
        if(count<=0){if(!accumulate)arb_zero(z);return;}
        arb_dot(z,accumulate?z:nullptr,subtract,at(a,da,start),1,at(b,db,k-start),-1,count,prec);
    }
    void coefficient(int i,int k){
        auto op=ops[i];int a=op.a,b=op.b;
        if(op.kind=='x'||op.kind=='c')return;
        if(op.kind=='+'||op.kind=='-'){
            for(int d=0;d<dirs;d++){
                if(op.kind=='+')arb_add(at(i,d,k),at(a,d,k),at(b,d,k),prec);
                else arb_sub(at(i,d,k),at(a,d,k),at(b,d,k),prec);
            }
        }else if(op.kind=='*'){
            if(ops[b].kind=='c')std::swap(a,b);
            if(ops[a].kind=='c'){
                for(int d=0;d<dirs;d++)arb_mul(at(i,d,k),at(a,0),at(b,d,k),prec);
            }else{
                conv(at(i,0,k),a,0,b,0,k,0,k+1);
                for(int d=1;d<dirs;d++)
                    for(int e=0;e<=d;e++)conv(at(i,d,k),a,e,b,d-e,k,0,k+1,e!=0);
            }
        }else if(op.kind=='s'){
            auto y=at(i,0,k);
            if(!k)arb_sqrt(y,at(a,0),prec);
            else{
                arb_set(y,at(a,0,k));conv(y,i,0,i,0,k,1,k-1,true,true);
                arb_div(y,y,at(i,0),prec);arb_mul_2exp_si(y,y,-1);
            }
            for(int d=1;d<dirs;d++){
                auto dy=at(i,d,k);arb_set(dy,at(a,d,k));
                for(int e=1;e<d;e++)conv(dy,i,e,i,d-e,k,0,k+1,true,true);
                arb_mul_2exp_si(dy,dy,-1);
                conv(dy,i,0,i,d,k,1,k,true,true);arb_div(dy,dy,at(i,0),prec);
            }
        }else if(op.kind=='i'){
            auto y=at(i,0,k);
            if(!k)arb_inv(y,at(a,0),prec);
            else{
                conv(y,a,0,i,0,k,1,k);arb_neg(y,y);arb_div(y,y,at(a,0),prec);
            }
            for(int d=1;d<dirs;d++){
                auto dy=at(i,d,k);
                for(int e=1;e<=d;e++)conv(dy,a,e,i,d-e,k,0,k+1,e!=1);
                conv(dy,a,0,i,d,k,1,k,true);
                arb_neg(dy,dy);arb_div(dy,dy,at(a,0),prec);
            }
        }else throw std::runtime_error("unknown graph operation");
    }
    void expansion(const std::vector<Ball>& init,const Ball& h,int degree){
        for(int i=0;i<n+2;i++)for(int d=0;d<dirs;d++)arb_set(at(i,d),init[i*dirs+d].x);
        for(int k=0;k<degree;k++){
            for(int j=n+2;j<total;j++)coefficient(j,k);
            for(int i=0;i<n;i++)for(int d=0;d<dirs;d++){
                auto z=at(i,d,k+1);arb_mul(z,h.x,at(output[i],d,k),prec);arb_div_ui(z,z,k+1,prec);
            }
        }
    }
    void step(std::vector<Ball>& init,const Ball& h,int depth){
        int count=n*dirs;std::vector<Ball> tube=init,pad(count),sum(count);
        expansion(init,h,1);
        for(int i=0;i<count;i++){
            auto v=at(i/dirs,i%dirs,1);
            arb_add(tmp.x,init[i].x,v,prec);arb_union(tube[i].x,init[i].x,tmp.x,prec);
            arb_abs(pad[i].x,v);arb_add_ui(pad[i].x,pad[i].x,1,prec);arb_mul_2exp_si(pad[i].x,pad[i].x,-8);
            arb_add_error(tube[i].x,pad[i].x);
        }
        bool ok=false;
        for(int it=0;it<12;it++){
            expansion(tube,h,1);ok=true;
            for(int i=0;i<count;i++){
                arb_add(tmp.x,init[i].x,at(i/dirs,i%dirs,1),prec);
                // Convex interval tube contains the start; checking the full
                // endpoint image suffices for every intermediate time fraction.
                if(!arb_is_finite(tmp.x)){ok=false;break;}
                if(!arb_contains_interior(tube[i].x,tmp.x)){
                    arb_union(tube[i].x,tube[i].x,tmp.x,prec);
                    arb_add_error(tube[i].x,pad[i].x);ok=false;
                }
            }
            if(ok)break;
        }
        if(!ok){
            if(depth>=4)throw std::runtime_error("Picard inclusion");
            Ball half;arb_mul_2exp_si(half.x,h.x,-1);step(init,half,depth+1);step(init,half,depth+1);return;
        }
        expansion(init,h,order-1);
        for(int i=0;i<count;i++)for(int k=0;k<order;k++)
            arb_add(sum[i].x,sum[i].x,at(i/dirs,i%dirs,k),prec);
        expansion(tube,h,order);
        for(int i=0;i<count;i++){
            arb_add(init[i].x,sum[i].x,at(i/dirs,i%dirs,order),prec);
            if(!arb_is_finite(init[i].x))throw std::runtime_error("nonfinite Taylor bound");
        }
    }
};
bool read_ball(arb_ptr x,int prec){
    std::string l,h;long le,he;if(!(std::cin>>l))return false;
    if(!(std::cin>>le>>h>>he))throw std::runtime_error("short input");
    fmpz_t z,e;fmpz_init(z);fmpz_init(e);Ball lo,hi;
    if(fmpz_set_str(z,l.c_str(),10))throw std::runtime_error("lower mantissa");
    fmpz_set_si(e,le);arb_set_fmpz_2exp(lo.x,z,e);
    if(fmpz_set_str(z,h.c_str(),10))throw std::runtime_error("upper mantissa");
    fmpz_set_si(e,he);arb_set_fmpz_2exp(hi.x,z,e);
    if(!arb_le(lo.x,hi.x))throw std::runtime_error("interval order");
    arb_union(x,lo.x,hi.x,prec);fmpz_clear(z);fmpz_clear(e);return true;
}
void print_ball(arb_srcptr x){
    fmpz_t l,h,e;fmpz_init(l);fmpz_init(h);fmpz_init(e);
    arb_get_interval_fmpz_2exp(l,h,e,x);
    for(auto p:{l,h,e}){char* s=fmpz_get_str(nullptr,10,p);std::cout<<s<<" ";flint_free(s);}
    fmpz_clear(l);fmpz_clear(h);fmpz_clear(e);
}
int main(int argc,char** argv){
    if(argc!=6)return 2;
    try{
        int prec=std::stoi(argv[2]),order=std::stoi(argv[3]),steps=std::stoi(argv[4]),degree=std::stoi(argv[5]);
        if(prec<96||order<3||order>40||steps<1||degree<0||degree>16)return 2;
        Engine en(argv[1],prec,order,degree);Ball h;arb_one(h.x);arb_div_ui(h.x,h.x,steps,prec);
        std::vector<Ball> init((en.n+2)*en.dirs);
        while(read_ball(init[0].x,prec)){
            for(size_t i=1;i<init.size();i++)if(!read_ball(init[i].x,prec))throw std::runtime_error("short request");
            for(int i=0;i<steps;i++)en.step(init,h,0);
            for(int i=0;i<en.n*en.dirs;i++)print_ball(init[i].x);
            std::cout<<"\n"<<std::flush;
        }
    }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
}
