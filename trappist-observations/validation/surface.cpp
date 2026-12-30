// Exact polynomial defect for a continuous planar family, all s and step fractions.
// A Taylor proposal is optional. The verifier uses integers throughout.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <vector>
#include <string>
using namespace std;
namespace field {
using I=int64_t;
using J=__int128_t;
constexpr I S=I(1)<<56,M=numeric_limits<I>::max();
constexpr int D=16,N=(D+1)*(D+2)/2;
static void test(bool ok,const string &s){if(!ok)throw runtime_error(s);}
static J mag(J x){return x>=0 ? x : -x;}
static I fit(J x){if(mag(x)>M)throw runtime_error("coefficient or norm overflow");return I(x);}
static I ceiling(J x,J y){
    test(x>=0 && y>0,"ceiling");
    return fit((x+y-1)/y);
}
static I nearest(J x,J y){
    test(y>0,"denominator");
    return fit(x>=0 ? (x+y/2)/y : -((-x+y/2)/y));
}
static I radical(J x){
    test(x>0,"real radical");
    I a=0,b=M;
    while(a+1<b){
        I c=a+(b-a)/2;
        if(J(c)*c<=x)a=c;else b=c;
    }
    return a;
}
// a is degree in mass, b is degree in normalized step time.
constexpr int idx(int a,int b){return (a+b)*(a+b+1)/2+a;}
struct Term{int x,y;};
struct Layout{
    array<int,N> degree,da,db;
    array<vector<Term>,N> factors;
    Layout(){
        for(int a=0;a<=D;++a)for(int b=0;a+b<=D;++b){
            int v=idx(a,b);
            degree[v]=a+b;da[v]=a;db[v]=b;
            for(int i=0;i<=a;++i)for(int j=0;j<=b;++j)
                factors[v].push_back(Term{idx(i,j),idx(a-i,b-j)});
        }
    }
};
const Layout L;
struct Poly{
    array<I,N> c{};
    array<I,D+1> norms{};
    I n=0,r=0;
    void check(){
        J u=0;
        norms.fill(0);
        for(int k=0;k<N;++k){
            J x=mag(c[k]);
            u+=x;
            int j=L.degree[k];
            norms[j]=fit(J(norms[j])+x);
        }
        n=fit(u);
        test(r>=0 && u+r<=M,"range overflow");
    }
    I low()const{return fit(2*J(c[0])-n-r);}
};
static void plusop(Poly& z,const Poly &a,const Poly &b,int sign){
    for(int k=0;k<N;++k)z.c[k]=fit(J(a.c[k])+J(sign)*b.c[k]);
    z.r=fit(J(a.r)+b.r);z.check();
}
static void product(Poly &z,const Poly &a,const Poly &b){
    // The included sums and total dropped mass are each <= ||a||_1 ||b||_1.
    J tail=J(a.r)*(b.n+b.r)+J(a.n)*b.r;
    I right=0;
    for(int j=1;j<=D;++j){
        right+=b.norms[D+1-j];
        tail+=J(a.norms[j])*right;
    }
    const bool ac=(a.n==a.norms[0]),bc=(b.n==b.norms[0]);
    for(int k=0;k<N;++k){
        J v=0;
        if(ac)v=J(a.c[0])*b.c[k];
        else if(bc)v=J(a.c[k])*b.c[0];
        else for(auto f:L.factors[k])v+=J(a.c[f.x])*b.c[f.y];
        z.c[k]=nearest(v,S);
        tail+=mag(v-J(z.c[k])*S);
    }
    z.r=ceiling(tail,S);
    z.check();
}
static void unary(Poly &z,const Poly &a,bool root){
    I l=a.low();
    test(l>0,"nonpositive operand");
    I u=z.c[0]=root ? radical(J(a.c[0])*S) : nearest(J(S)*S,a.c[0]);
    test(u>0,"root or reciprocal too small");
    J bound=u;
    for(int k=1;k<N;++k){
        J t=root ? J(a.c[k])*S : 0;
        for(auto f:L.factors[k])if(f.x && (!root || f.y))
            t-=J(root ? z.c[f.x] : a.c[f.x])*z.c[f.y];
        z.c[k]=nearest(t,root ? 2*J(u) : J(a.c[0]));
        bound+=mag(z.c[k]);fit(bound);
    }
    // Only the defect is trusted. This includes inherited field errors.
    z.r=0;z.check();
    Poly w;
    product(w,root ? z : a,z);
    J err=w.r;
    if(root)err+=a.r;
    for(int k=0;k<N;++k)
        err+=mag(J(w.c[k])-(root ? a.c[k] : k ? 0 : S));
    J denom=l;
    if(root){
        test(z.low()>0,"nonpositive proposed root");
        denom=J(z.low())+radical(J(l)*S);
    }
    z.r=ceiling(err*S,denom);
    z.check();
}
struct Op{char kind;int x=-1,y=-1;};
using FP=long double;
struct Guess{
    array<FP,N> c{};
};
static I quant(FP x){
    auto v=round(x*S);
    test(isfinite(v) && abs(v)<ldexp(FP(1),63),"proposal too large");
    return fit(J(v));
}
struct Graph{
    int n,g,steps,limit;
    vector<Op> ops;
    vector<Poly> p;
    vector<Guess> q;
    vector<int> dest;
    Graph(istream &in,int count){
        if(!(in>>n>>g>>steps>>limit))throw runtime_error("missing graph");
        test(n==28 && g==2791 && steps>=4 && steps<=96 && limit==D && count>=1 && count<=72,"graph header");
        ops.resize(g);p.resize(g);q.resize(g);
        for(int i=0;i<g;++i){
            Op &z=ops[i];
            in>>z.kind;
            if(z.kind=='c'){
                in>>p[i].c[0]>>p[i].r;
                test(i>=30 && p[i].r>=0 && p[i].r<=1,"constant");
                p[i].check();
            }else if(z.kind=='x'){
                in>>z.x;test(i<30 && z.x==i,"leaf");
            }else{
                in>>z.x;test(i>=30 && z.x>=0 && z.x<i,"operand");
                if(z.kind=='+'||z.kind=='-'||z.kind=='*'){
                    in>>z.y;test(z.y>=0 && z.y<i,"operand 2");
                }else test(z.kind=='i'||z.kind=='s',"opcode");
            }
        }
        dest.resize(n);
        for(int &u:dest){in>>u;test(u>=30 && u<g,"output");}
        for(int i=28;i<=29;++i){
            for(int j=0;j<=12;++j)in>>p[i].c[idx(j,0)];
            in>>p[i].r;
            test(p[i].r>0 && p[i].r<=32,"parameter precision");
            p[i].check();
        }
        test(bool(in),"incomplete graph");
    }
    void entrance(istream &in){
        for(int i=0;i<n;++i){
            p[i]=Poly();
            for(int j=0;j<=12;++j)in>>p[i].c[idx(j,0)];
            p[i].check();
        }
        test(bool(in),"knot");
    }
    void propose(){
        // No part of this routine supplies an inequality.
        for(int i=0;i<g;++i)if(i<=29||ops[i].kind=='c')
            for(int j=0;j<N;++j)q[i].c[j]=FP(p[i].c[j])/S;
        for(int b=0;b<D;++b)for(int a=0;a+b<D;++a){
            int k=idx(a,b);
            const auto &factors=L.factors[k];
            for(int i=30;i<g;++i){
                auto op=ops[i];
                if(op.kind=='c')continue;
                auto& x=q[op.x].c;
                auto& v=q[i].c;
                if(op.kind=='+')v[k]=x[k]+q[op.y].c[k];
                else if(op.kind=='-')v[k]=x[k]-q[op.y].c[k];
                else if(op.kind=='*'){
                    auto &y=q[op.y].c;
                    FP w=0;
                    for(auto t:factors)w+=x[t.x]*y[t.y];
                    v[k]=w;
                }else if(op.kind=='s'){
                    if(!k)v[k]=sqrt(x[0]);
                    else{
                        FP w=x[k];
                        for(auto t:factors)if(t.x&&t.y)w-=v[t.x]*v[t.y];
                        v[k]=w/(2*v[0]);
                    }
                }else{
                    if(!k)v[k]=1/x[0];
                    else{
                        FP w=0;
                        for(auto t:factors)if(t.x)w-=x[t.x]*v[t.y];
                        v[k]=w/x[0];
                    }
                }
            }
            for(int i=0;i<n;++i){
                FP v=q[dest[i]].c[k]/(b+1);
                q[i].c[idx(a,b+1)]=v;
                p[i].c[idx(a,b+1)]=quant(v);
            }
        }
    }
    void transfer(istream &tape,ostream &save,bool generate){
        for(int i=0;i<n;++i){
            auto &z=p[i];
            if(generate)save.write((const char*)z.c.data(),N*sizeof(I));
            else{
                array<I,N> c{};
                tape.read((char*)c.data(),N*sizeof(I));
                test(bool(tape),"short stream");
                for(int j=0;j<=D;++j)test(c[idx(j,0)]==z.c[idx(j,0)],"discontinuous initial polynomial");
                z.c=c;
            }
            z.check();
        }
        if(generate)test(bool(save),"write");
    }
    void defect(ostream &out){
        for(int i=30;i<g;++i){
            auto op=ops[i];
            if(op.kind=='c')continue;
            Poly &A=p[i],&X=p[op.x];
            if(op.kind=='+'||op.kind=='-')plusop(A,X,p[op.y],op.kind=='+'?1:-1);
            else if(op.kind=='*')product(A,X,p[op.y]);
            else unary(A,X,op.kind=='s');
        }
        for(int i=0;i<n;++i){
            auto& z=p[i];
            auto& v=p[dest[i]];
            J error=v.r;
            for(int k=0;k<N;++k){
                int a=L.da[k],b=L.db[k];
                J w=a+b<D ? J(b+1)*z.c[idx(a,b+1)] : 0;
                error+=mag(w-v.c[k]);
            }
            out<<' '<<fit(error);
            Poly next;
            for(int a=0;a<=D;++a){
                J w=0;
                for(int b=0;b<=D-a;++b)w+=z.c[idx(a,b)];
                next.c[idx(a,0)]=fit(w);
            }
            next.check();z=next;
        }
        out<<'\n';
    }
};
}
int main(int argc,char** argv){
    using namespace field;
    try{
        test(argc==6,"usage: emit/check input tape log panels");
        int count=stoi(argv[5]);
        bool gen=string(argv[1])=="emit";test(gen || string(argv[1])=="check","invalid mode");
        I x=1;test(sizeof(x)==8 && *(unsigned char*)&x==1,"requires little endian");
        ifstream in(argv[2]);Graph graph(in,count);
        ifstream source;ofstream output;
        if(gen)output.open(argv[3],ios::binary);
        else source.open(argv[3],ios::binary);
        ofstream log(argv[4]);
        log<<"S "<<graph.steps<<' '<<D<<' '<<count<<' '<<S<<"\n";
        for(int i=0;i<count;++i){
            graph.entrance(in);
            for(int j=0;j<graph.steps;++j){
                if(gen)graph.propose();
                graph.transfer(source,output,gen);
                log<<i<<' '<<j;graph.defect(log);
            }
            if(i%8==7 || count<8)cerr<<"panels "<<i+1<<"/"<<count<<endl;
        }
        if(!gen)test(source.peek()==EOF,"trailing bytes");
        log<<"end\n";log.close();
        test(bool(log),"log write");
        if(gen){output.close();test(bool(output),"output");}
    }catch(const exception &e){
        cerr<<e.what()<<endl;return 1;
    }
    return 0;
}
