// A posteriori bounds, independent of the double precision TTV integrator.
// Use the pinned native scalar recurrence, with time multiplier 72 in its graph.
#define main unused_interval_flow_driver
#include "../../trappist-full-orbit/interval_flow.cpp"
#undef main
#include <cmath>
#include <cfloat>
#include <cfenv>
#include <cstdint>
#include <array>
#include <limits>
#include <chrono>
#include <sstream>
#include <iomanip>
#include <cstdlib>
#include <cstring>
#ifdef __FAST_MATH__
#error Fast math is incompatible with these bounds
#endif

namespace cert {
static_assert(DBL_MANT_DIG==53 && DBL_MAX_EXP==1024 && FLT_EVAL_METHOD==0,"binary64 required");
static_assert(std::numeric_limits<double>::is_iec559,"IEEE 754 required");
inline void need(bool a,const char*s){if(!a)throw std::runtime_error(s);}
inline void environment(){
    volatile double den=std::numeric_limits<double>::min();
    need(std::fegetround()==FE_TONEAREST && den/2>0 && (den/2)*2==den,"rounding or denormals");
}
constexpr int DIM=42,MAX=44;
// A lost subnormal in a sum of <= 42 squares costs < 1e-159 after
// taking the square root. Cover it even when the entire row is tiny.
constexpr double tiny=1.e-135;
inline double upper(double x){
    need(x>=0 && x<1.e100,"invalid nonnegative bound");
    return x*(1.+0x1p-37)+tiny;
}
inline double lower(double x){
    need(x>=1.e-120 && x<1.e100,"positive bound required");
    return x*(1.-0x1p-37);
}
inline double midpoint(arb_srcptr x){
    double v=arf_get_d(arb_midref(x),ARF_RND_NEAR);
    need(std::isfinite(v) && std::abs(v)<1.e50,"midpoint exponent");
    return v;
}
inline double radius(arb_srcptr x){
    // mag_get_d handles the finite nonnegative 30-bit significand.
    double v=mag_get_d(arb_radref(x));
    return upper(v);
}
inline double value(arb_srcptr x){return upper(std::abs(midpoint(x))+radius(x));}
inline double sq(double v){return v*v;}
inline void rational(arb_ptr x,const std::string&s,int prec){
    fmpq_t q;fmpq_init(q);
    need(!fmpq_set_str(q,s.c_str(),10),"invalid rational data");
    fmpq_canonicalise(q);arb_set_fmpq(x,q,prec);fmpq_clear(q);
}
struct Scalar {
    double p[MAX],mag[MAX],end[MAX+1],err,sum,tail,conv;
    // The tail bounds the part above degree n in a product of polynomials.
    double product(const Scalar& b,int n)const{
        double z=0;for(int i=1;i<=n;i++)z+=mag[i]*b.end[n+1-i];
        return upper(z);
    }
    void read(arb_srcptr v,int n,int m){
        double s=0.,e=0.;
        for(int k=n;k>=0;k--){
            p[k]=midpoint(v+k);
            double r=radius(v+k);
            mag[k]=upper(std::abs(p[k])+r);
            s+=mag[k];end[k]=upper(s);
            if(k<=m)e+=r+0x1p-52*std::abs(p[k]);
        }
        end[n+1]=0;
        err=0;sum=end[0];conv=upper(e);
    }
    void enclose(int i,int n,int m,const Op&o,Scalar *pool){
        if(o.kind=='s'||o.kind=='i'){
            const auto&a=pool[o.a];
            const double floor=lower(std::abs(a.p[0])-upper(a.conv+a.end[1]+a.err));
            need(floor>.001,"argument reserve");
            if(o.kind=='s'){
                need(a.p[0]>0,"negative squared separation");
                double base=lower(p[0]-upper(conv+end[1]));
                need(base>.01,"distance reserve");
                err=upper((a.err+product(*this,n))/base);
            }else err=upper((a.err*sum+product(a,n))/floor);
        }else if(o.kind!='x'&&o.kind!='c'){
            const auto&a=pool[o.a];const auto&b=pool[o.b];
            if(o.kind=='*')
                err=upper(a.product(b,n)+a.err*(b.sum+b.err)+b.err*a.sum);
            else {
                need(o.kind=='+'||o.kind=='-',"invalid arithmetic node");
                err=upper(a.err+b.err);
            }
        }
        // Full error when using only binary64 coefficients through degree m.
        tail=upper(err+conv+end[m+1]);
    }
};
struct Limits {
    double l=1.e4,u=0.,pair=1.e4,speed=0.,ang=1.e4;
    void merge(const Limits&b){
        l=std::min(l,b.l);u=std::max(u,b.u);pair=std::min(pair,b.pair);
        speed=std::max(speed,b.speed);ang=std::min(ang,b.ang);
    }
};
struct Point {
    double x,y,r;
    double norm()const{return std::sqrt(x*x+y*y);}
    double bound()const{return upper(norm()+r);}
    double lo()const{return lower(lower(norm())-upper(r));}
};
struct Center {
    int n,m;double h;
    Engine g;std::vector<Ball> state;
    std::vector<Scalar> a;
    Ball step;
    double head=0,rnd=0;
    Limits here;
    Center(const char* graph,int degree,int order,double delta):
        n(degree),m(order),h(delta),g(graph,144,n+1,0),state(DIM+2),a(g.total){
        need(g.n==DIM && g.total==3887 && 5<=m && m<n && n<=40,"degrees");
        need(std::abs(h)>0 && std::abs(h)<=.125,"step size");
        arb_set_d(step.x,h);
        for(int i=0;i<g.total;i++){
            auto op=g.ops[i];
            if(op.kind=='s')need(i<g.total-1 && g.ops[i+1].kind=='i' && g.ops[i+1].a==i,"sqrt graph");
        }
    }
    void start(std::istream&file){
        std::string s;
        for(int i=0;i<DIM;i++){
            need(bool(file>>s),"initial state");
            rational(state[i].x,s,g.prec);
            need(arb_is_exact(state[i].x),"dyadic initial state");
            if(i%3==2)need(arb_is_zero(state[i].x),"non-planar center");
        }
        rational(state[DIM].x,"13073/1000000000",g.prec);
        arb_set_ui(state[DIM+1].x,72);
    }
    Point ball(int i,int j=-1)const{
        // Center a time polynomial at the midpoint of its linear term.
        // Use a difference polynomial for close pairs.
        const auto&x=a[i];const auto&y=a[i+1];
        double vx=x.p[0],vy=y.p[0],wx=x.p[1],wy=y.p[1];
        double r=x.conv+y.conv+x.end[2]+y.end[2];
        if(j>=0){
            const auto&X=a[j];const auto&Y=a[j+1];
            vx-=X.p[0];vy-=Y.p[0];wx-=X.p[1];wy-=Y.p[1];
            r+=X.conv+Y.conv+X.end[2]+Y.end[2];
        }
        need(x.sum<10 && y.sum<10,"state size");
        return {vx+.5*wx,vy+.5*wy,upper(r+.5*std::sqrt(sq(wx)+sq(wy))+1.e-12)};
    }
    void geometry(){
        here={};
        for(int i=0;i<21;i+=3){
            auto q=ball(i),v=ball(i+21);
            here.l=std::min(here.l,q.lo());
            here.u=std::max(here.u,q.bound());
            here.speed=std::max(here.speed,v.bound());
            double k=q.x*v.y-q.y*v.x;
            here.ang=std::min(here.ang,lower(k-upper(1e-11+q.r*v.bound()+q.bound()*v.r)));
            for(int j=i+3;j<21;j+=3)here.pair=std::min(here.pair,ball(i,j).lo());
            for(int l:{i+2,i+23})for(int k=0;k<=n;k++)
                need(arb_is_zero(g.at(l,0,k)),"unexpected normal coefficient");
        }
        need(here.l>.875 && here.u<5.79 && here.pair>.225 && here.speed<1.24 && here.ang>.63,
             "geometry limits");
    }
    void advance(){
        g.expansion(state,step,n+1);
        for(int i=0;i<g.total;i++){
            auto&v=a[i];
            v.read(g.at(i,0),n,m);
            v.enclose(i,n,m,g.ops[i],a.data());
        }
        // The center polynomial is degree n. Its formal derivative equals
        // the truncated polynomial at the graph output through order n-1.
        double r=0,e=0;
        for(int i=0;i<DIM;i++){
            Ball total;
            for(int k=0;k<=n;k++)arb_add(total.x,total.x,g.at(i,0,k),g.prec);
            r+=sq(radius(total.x));
            arb_get_mid_arb(state[i].x,total.x);
            auto&v=a[g.output[i]];
            e+=sq(v.err+v.mag[n]);
        }
        rnd=upper(std::sqrt(r));
        head=upper(std::abs(h)*std::sqrt(e));
        need(head+rnd<1.e-16,"center residual reserve");
        geometry();
    }
};
} // cert
