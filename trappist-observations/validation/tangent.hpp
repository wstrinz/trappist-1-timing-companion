#pragma once
#include "local.hpp"
namespace cert {
// Approximate row polynomials followed by explicit scalar bounds on their
// algebraic residuals. No enclosure is assumed just from evaluating a tangent.
constexpr double eps=0x1p-52;
struct alignas(32) Row{
    double y[DIM];
    void sum(double a,const Row&b){
        for(int i=0;i<DIM;i++)y[i]+=a*b.y[i];
    }
    void set(double a,const Row&b){
        for(int i=0;i<DIM;i++)y[i]=a*b.y[i];
    }
    double norm()const{
        double v=0;
        for(int i=0;i<DIM;i++)v+=y[i]*y[i];
        return upper(std::sqrt(v));
    }
};
struct NS {
    double end[MAX+1],sum,err,last;
    void count(const Row* r,int m,int stride){
        double v=0.;
        for(int i=m;i>=0;i--){
            double n=r[i*stride].norm();if(i==m)last=n;
            v+=n;end[i]=upper(v);
        }
        sum=end[0];err=0.;
    }
    double times(const Scalar&b,int m)const{
        double spill=0;
        for(int i=1;i<=m;i++)spill+=end[m+1-i]*std::abs(b.p[i]);
        // b.sum+b.tail bounds the unrounded multiplier and its rounded polynomial.
        // At most 2(m+1) scaled contributions to any one coefficient.
        double N=b.sum+b.tail;
        return upper(spill+N*err+b.tail*sum+eps*(2*m+6)*N*sum);
    }
};
using Mat=std::array<Row,DIM>;
struct Deriv {
    Center& c;
    int m,size,out;
    std::vector<int> tmp;
    std::vector<Row> rows;
    std::vector<NS> norms;
    double residual=0,round=0;
    Mat A;
    Row* get(int i,int k=0){return &rows[size*k+i];}
    explicit Deriv(Center&center):c(center),m(c.m),size(c.g.total),out(c.g.total),tmp(size,-1){
        for(int i=0;i<out;i++)if(c.g.ops[i].kind=='i')tmp[i]=size++;
        norms.resize(size);rows.resize(size*(m+1));
        for(int i=0;i<DIM;i++)get(i,0)->y[i]=1.;
    }
    inline void add(Row &y,int j,int l,int k,double factor){
        const auto&a=c.a[j];
        if(c.g.ops[j].kind=='c'){
            y.sum(factor*a.p[0],*get(l,k));return;
        }
        if(l<out && c.g.ops[l].kind=='c')return;
        for(int d=0;d<=k;d++)y.sum(factor*a.p[d],*get(l,k-d));
    }
    void generate(){
        for(int k=0;k<=m;k++){
            for(int i=DIM+2;i<out;i++){
                const auto&op=c.g.ops[i];
                int a=op.a,b=op.b;
                Row &y=*get(i,k);
                switch(op.kind){
                case 'c':break;
                case '+':
                case '-':
                    y=*get(a,k);y.sum(op.kind=='+'?1.:-1.,*get(b,k));break;
                case '*':
                    y={};add(y,a,b,k,1.);add(y,b,a,k,1.);break;
                case 's':
                    y={};add(y,i+1,a,k,.5);break;
                case 'i':{
                    auto&v=*get(tmp[i],k);
                    v={};add(v,i,a,k,1.);
                    y={};add(y,i,tmp[i],k,-1.);break;
                }
                default:throw std::runtime_error("tangent opcode");
                }
            }
            if(k<m)for(int i=0;i<DIM;i++)
                get(i,k+1)->set(c.h/(k+1),*get(c.g.output[i],k));
        }
    }
    void advance(){
        generate();
        for(int i=0;i<size;i++)norms[i].count(get(i),m,size);
        for(int i=DIM+2;i<out;i++){
            const auto&op=c.g.ops[i];int a=op.a,b=op.b;
            double&z=norms[i].err;
            switch(op.kind){
            case 'c':break;
            case '+':
            case '-':
                z=upper(norms[a].err+norms[b].err+eps*(norms[a].sum+norms[b].sum));break;
            case '*':
                z=upper(norms[b].times(c.a[a],m)+norms[a].times(c.a[b],m));break;
            case 's':
                z=upper(.5*norms[a].times(c.a[i+1],m));break;
            case 'i':
                norms[tmp[i]].err=norms[a].times(c.a[i],m);
                z=norms[tmp[i]].times(c.a[i],m);break;
            default:throw std::runtime_error("tangent error opcode");
            }
        }
        double res=0,rnd=0;
        for(int i=0;i<DIM;i++){
            const auto&ns=norms[c.g.output[i]];
            res+=sq(ns.err+ns.last+eps*4*ns.sum);
            const auto&in=norms[i];
            rnd+=sq(eps*(in.sum+m*in.end[1]));
            Row &y=A[i];y=*get(i,m);
            for(int k=m-1;k>=0;k--)y.sum(1.,*get(i,k));
            for(int j=0;j<DIM;j++){
                need(std::isfinite(y.y[j]) && std::abs(y.y[j])<4.,"bad tangent end");
                if((i%3==2)!=(j%3==2))need(y.y[j]==0,"mixed parity");
            }
        }
        residual=upper(std::abs(c.h)*std::sqrt(res));
        round=upper(std::sqrt(rnd));
        need(residual<.01,"large tangent residual");
    }
};
} // cert
