// Extended-precision endpoint arithmetic for the first-variation time solver.
// The process keeps FE_DOWNWARD throughout. Volatile stores sequence the
// directed operation before negation when computing an upper endpoint.
#include <cfenv>
#include <cmath>
#include <limits>
#include <flint/arb.h>
#include <mpfr.h>
#pragma STDC FENV_ACCESS ON
struct Interval {long double lo=0, hi=0;};
using ci_t=Interval[1]; using ci_ptr=Interval*; using ci_srcptr=const Interval*;
inline long double down_add(long double x,long double y){volatile long double r=x+y;return r;}
inline long double down_mul(long double x,long double y){volatile long double r=x*y;return r;}
inline long double down_div(long double x,long double y){volatile long double r=x/y;return r;}
inline long double up_add(long double x,long double y){return -down_add(-x,-y);}
inline long double up_mul(long double x,long double y){return -down_mul(-x,y);}
inline long double up_div(long double x,long double y){return -down_div(-x,y);}
inline Interval finite_box(long double l,long double h){
    if(!(std::isfinite(l)&&std::isfinite(h)&&l<=h))throw std::runtime_error("nonfinite directed interval");
    return {l,h};
}
inline void ci_init(ci_ptr x){*x={};} inline void ci_clear(ci_ptr){}
inline ci_ptr _ci_vec_init(long n){return new Interval[n]();}
inline void _ci_vec_clear(ci_ptr p,long){delete[] p;}
inline void ci_set(ci_ptr z,ci_srcptr x){*z=*x;}
inline void ci_zero(ci_ptr z){*z={};} inline void ci_one(ci_ptr z){*z={1,1};}
inline Interval ci_bounds(arb_srcptr x){
    fmpz_t l,h,e;fmpz_init(l);fmpz_init(h);fmpz_init(e);
    arb_get_interval_fmpz_2exp(l,h,e,x);
    if(!fmpz_fits_si(e))throw std::runtime_error("unrepresentable endpoint exponent");
    mpfr_t v;mpfr_init2(v,160);mpz_t z;mpz_init(z);
    fmpz_get_mpz(z,l);mpfr_set_z_2exp(v,z,fmpz_get_si(e),MPFR_RNDD);long double lo=mpfr_get_ld(v,MPFR_RNDD);
    fmpz_get_mpz(z,h);mpfr_set_z_2exp(v,z,fmpz_get_si(e),MPFR_RNDU);long double hi=mpfr_get_ld(v,MPFR_RNDU);
    mpfr_clear(v);mpz_clear(z);fmpz_clear(l);fmpz_clear(h);fmpz_clear(e);
    if(std::fegetround()!=FE_DOWNWARD)throw std::runtime_error("rounding mode changed in input conversion");
    return finite_box(lo,hi);
}
inline void ci_to_arb(arb_ptr z,long double t){
    if(t==0){arb_zero(z);return;}
    mpfr_t v;mpfr_init2(v,128);mpfr_set_ld(v,t,MPFR_RNDN);
    mpz_t m;mpz_init(m);long ex=mpfr_get_z_2exp(m,v);fmpz_t n,e;fmpz_init(n);fmpz_init(e);
    fmpz_set_mpz(n,m);fmpz_set_si(e,ex);arb_set_fmpz_2exp(z,n,e);
    fmpz_clear(n);fmpz_clear(e);mpz_clear(m);mpfr_clear(v);
}
inline void ci_set_fmpq(ci_ptr z,const fmpq_t q,int){
    arb_t v;arb_init(v);arb_set_fmpq(v,q,256);*z=ci_bounds(v);arb_clear(v);
}
inline Interval positive_first(Interval x,Interval y){
    return finite_box(down_mul(y.lo>=0?x.lo:x.hi,y.lo),up_mul(y.hi<=0?x.lo:x.hi,y.hi));
}
inline Interval negative(Interval x){return {-x.hi,-x.lo};}
inline Interval times(Interval x,Interval y){
    if(x.lo>=0)return positive_first(x,y);
    if(x.hi<=0)return positive_first(negative(x),negative(y));
    if(y.lo>=0)return positive_first(y,x);
    if(y.hi<=0)return positive_first(negative(y),negative(x));
    return finite_box(std::min(down_mul(x.lo,y.hi),down_mul(x.hi,y.lo)),
                      std::max(up_mul(x.lo,y.lo),up_mul(x.hi,y.hi)));
}
inline Interval plus(Interval x,Interval y){return finite_box(down_add(x.lo,y.lo),up_add(x.hi,y.hi));}
inline void ci_add(ci_ptr z,ci_srcptr x,ci_srcptr y,int){*z=plus(*x,*y);}
inline void ci_sub(ci_ptr z,ci_srcptr x,ci_srcptr y,int){*z=plus(*x,negative(*y));}
inline void ci_mul(ci_ptr z,ci_srcptr x,ci_srcptr y,int){*z=times(*x,*y);}
inline void ci_neg(ci_ptr z,ci_srcptr x){*z=negative(*x);}
inline void ci_abs(ci_ptr z,ci_srcptr x){*z={std::max({0.L,x->lo,-x->hi}),std::max(-x->lo,x->hi)};}
inline void ci_inv(ci_ptr z,ci_srcptr x,int){
    if(x->lo<=0 && x->hi>=0)throw std::runtime_error("directed reciprocal domain");
    *z=finite_box(down_div(1,x->hi),up_div(1,x->lo));
}
inline void ci_div(ci_ptr z,ci_srcptr x,ci_srcptr y,int p){Interval r;ci_inv(&r,y,p);*z=times(*x,r);}
inline void ci_div_ui(ci_ptr z,ci_srcptr x,unsigned long v,int){*z=finite_box(down_div(x->lo,v),up_div(x->hi,v));}
inline void ci_add_ui(ci_ptr z,ci_srcptr x,unsigned long v,int){*z=plus(*x,{(long double)v,(long double)v});}
inline void ci_mul_2exp_si(ci_ptr z,ci_srcptr x,long e){
    if(e!= -1 && e!= -8)throw std::runtime_error("unexpected dyadic scale");
    long double f=(e== -1)?0.5L:0x1p-8L;*z=finite_box(down_mul(x->lo,f),up_mul(x->hi,f));
}
inline void ci_union(ci_ptr z,ci_srcptr x,ci_srcptr y,int){*z={std::min(x->lo,y->lo),std::max(x->hi,y->hi)};}
inline bool ci_contains_interior(ci_srcptr x,ci_srcptr y){return x->lo<y->lo && x->hi>y->hi;}
inline bool ci_is_finite(ci_srcptr x){return std::isfinite(x->lo)&&std::isfinite(x->hi)&&x->lo<=x->hi;}
inline void ci_add_error(ci_ptr z,ci_srcptr x){long double r=std::max(-x->lo,x->hi);*z=plus(*z,{-r,r});}
inline void ci_sqrt(ci_ptr z,ci_srcptr x,int){
    if(x->lo<0)throw std::runtime_error("directed square root domain");
    mpfr_t v;mpfr_init2(v,128);
    mpfr_set_ld(v,x->lo,MPFR_RNDN);mpfr_sqrt(v,v,MPFR_RNDD);long double l=mpfr_get_ld(v,MPFR_RNDD);
    mpfr_set_ld(v,x->hi,MPFR_RNDN);mpfr_sqrt(v,v,MPFR_RNDU);long double h=mpfr_get_ld(v,MPFR_RNDU);
    mpfr_clear(v);*z=finite_box(l,h);
}
inline void ci_dot(ci_ptr z,ci_srcptr initial,bool subtract,ci_srcptr a,long da,ci_srcptr b,long db,int n,int){
    Interval s=initial?*initial:Interval{};
    for(int k=0;k<n;k++){Interval v=times(a[k*da],b[k*db]);s=plus(s,subtract?negative(v):v);}
    *z=s;
}
inline void set_directed_rounding(){
    static_assert(std::numeric_limits<long double>::digits==64);
    static_assert(std::numeric_limits<long double>::radix==2);
    if(std::fesetround(FE_DOWNWARD)||std::fegetround()!=FE_DOWNWARD)throw std::runtime_error("directed rounding unavailable");
    volatile long double one=1.L,e=0x1p-65L;
    if(down_add(one,e)!=1.L||up_add(one,e)<=1.L||down_div(one,3)>=up_div(one,3))
        throw std::runtime_error("directed arithmetic fixture");
}
