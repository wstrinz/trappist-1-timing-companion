#pragma once
#include "tangent.hpp"
namespace cert {
// P_j is an upper solution in PSD order to the discrete controllability Gramian.
// Reflect one triangle and put an explicit error allowance on the diagonal.
struct Gram {
    int d;
    arb_ptr data,a,b,p;
    std::vector<int> index;
    double trace;
    static constexpr int prec=116;
    static constexpr unsigned int WEIGHT=65536;
    explicit Gram(bool odd){
        for(int i=0;i<DIM;i++)if((i%3==2)==odd)index.push_back(i);
        d=int(index.size());
        data=_arb_vec_init(d*d*3);
        a=data;b=a+d*d;p=b+d*d;
        for(int i=0;i<d;i++)arb_set_ui(p+i*d+i,WEIGHT);
        trace=double(d)*WEIGHT;
    }
    ~Gram(){_arb_vec_clear(data,d*d*3);}
    void push(const Mat&A){
        for(int i=0;i<d;i++)for(int j=0;j<d;j++)
            arb_set_d(a+d*i+j,A[index[i]].y[index[j]]);
        for(int i=0;i<d;i++)for(int j=0;j<d;j++)
            arb_dot(b+d*i+j,nullptr,0,a+d*i,1,p+d*j,1,d,prec);
        double cap=0;
        for(int i=0;i<d;i++)for(int j=0;j<=i;j++){
            auto z=p+d*i+j;
            arb_dot(z,nullptr,0,b+d*i,1,a+d*j,1,d,prec);
            cap=std::max(cap,radius(z));
            arb_get_mid_arb(z,z);
            if(i!=j)arb_set(p+d*j+i,z);
        }
        Ball add;
        arb_set_d(add.x,upper(1.+d*cap));
        double t=0;
        for(int i=0;i<d;i++){
            auto z=p+d*i+i;
            auto m=arb_midref(z);
            arf_add(m,m,arb_midref(add.x),prec,ARF_RND_CEIL);
            need(arb_is_positive(z),"Gramian diagonal");
            t+=value(z);
        }
        trace=upper(t);
    }
};
struct Green {
    Gram plane,normal;
    double high,ma=0,mb=0,se=0,sd=0;
    int count=0;
    Limits geom;
    Green():plane(false),normal(true),high(plane.trace){}
    void push(const Center&c,const Deriv&d){
        plane.push(d.A);normal.push(d.A);
        high=std::max({high,plane.trace,normal.trace});
        double a=upper(1.5*c.head+c.rnd),b=upper(1.5*d.residual+d.round);
        ma=std::max(ma,a);mb=std::max(mb,b);
        se=upper(se+a*a);sd=upper(sd+b*b);
        geom.merge(c.here);
        count++;
        need(count<=1000000,"Gramian step limit");
    }
    void log(std::ostream&os)const{
        os<<std::setprecision(17)<<count<<" "<<high<<" "<<se<<" "<<sd<<" "<<ma<<" "<<mb<<" "
            <<geom.l<<" "<<geom.u<<" "<<geom.pair<<" "<<geom.speed<<" "<<geom.ang;
    }
    void screen(std::ostream&os)const{
        double gain=std::sqrt(high);
        os<<" gain "<<gain<<" const "<<gain*std::sqrt(se)<<" linear "<<gain*std::sqrt(sd)
          <<" quad "<<gain*std::sqrt(count)*3.<<" peak residuals "<<ma<<" "<<mb;
    }
};
} // cert
