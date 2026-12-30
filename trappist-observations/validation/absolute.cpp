// Numerical cross-check only. Integrate all eight bodies in inertial
// coordinates from a pairwise Hamiltonian, with no reduced field graph.
#include <algorithm>
#include <array>
#include <cmath>
#include <cfloat>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <set>
#include <stdexcept>
#include <string>
using R=long double;
static_assert(LDBL_MANT_DIG>=64, "Use extended precision");
#ifdef __FAST_MATH__
#error Unsafe floating point mode
#endif
constexpr int N=8;
R m[N],lambda,eta,az;
int first[N];
void require(bool b,const char *what){if(!b)throw std::runtime_error(what);}
R read(std::istream&in) {
    std::string s;require(bool(in>>s),"data");
    auto k=s.find('/');
    return std::stold(s.substr(0,k))/(k==std::string::npos ? 1.L:std::stold(s.substr(k+1)));
}
struct V {
    R x,y;
    V& operator+=(const V &z){x+=z.x;y+=z.y;return *this;}
    V& operator-=(const V &z){x-=z.x;y-=z.y;return *this;}
};
V operator+(V a,V b){a+=b;return a;}
V operator-(V a,V b){a-=b;return a;}
V operator*(V a,R s){return V{a.x*s,a.y*s};}
R dot(V a,V b){return a.x*b.x+a.y*b.y;}
struct State {
    // First 8 absolute positions, then 8 canonical momenta per unit mass.
    V z[2*N];
    State& add(const State &d,R w){
        for(int i=0;i<2*N;i++)z[i]+=d.z[i]*w;
        return *this;
    }
};
State operator+(State x,const State &y){return x.add(y,1);}
State operator-(State x,const State &y){return x.add(y,-1);}
struct Pair{V n;R ir,a,b;};
State field(const State &x){
    State d{};
    const V *w=x.z+N;
    R pot[N]{},s[N];
    Pair tab[N][N];
    for(int i=0;i<N;i++){
        s[i]=dot(w[i],w[i]);
        d.z[i]=w[i]*(1-lambda*s[i]/2);
        for(int j=0;j<i;j++){
            V r=x.z[i]-x.z[j];
            R l=1/std::sqrt(dot(r,r));
            V n=r*l;
            pot[i]+=m[j]*l;pot[j]+=m[i]*l;
            tab[i][j]={n,l,dot(n,w[i]),dot(n,w[j])};
        }
    }
    for(int i=1;i<N;i++)for(int j=0;j<i;j++){
        const auto &[n,l,a,b]=tab[i][j];
        R f=lambda*l/4;
        d.z[i]-=(w[i]*12-w[j]*14-n*(2*b))*(f*m[j]);
        d.z[j]-=(w[j]*12-w[i]*14-n*(2*a))*(f*m[i]);
        R h=(6*(s[i]+s[j])-14*dot(w[i],w[j])-6*a*b)/4-pot[i]-pot[j];
        V force=(n*(1+lambda*h)+(w[i]*b+w[j]*a)*(lambda/2))*(l*l);
        d.z[N+i]-=force*m[j];
        d.z[N+j]+=force*m[i];
    }
    return d;
}
constexpr int parts[]={2,4,6,8,12,16,24,32,48};
State advance(const State &x, R h, int levels){
    if(!h)return {};
    State D[9];
    const State f0=field(x);
    for(int i=0;i<levels;i++){
        int n=parts[i];
        R step=h/n;
        State a{},b{};
        b.add(f0,step);
        for(int j=1;j<n;j++){
            a.add(field(x+b),step*2);
            std::swap(a,b);
        }
        State v{};
        v.add(a,.5L).add(b,.5L).add(field(x+b),step/2);
        for(int k=1;k<=i;k++){
            R q=R(n)/parts[i-k];
            State diff=v-D[k-1];
            D[k-1]=v;
            v.add(diff,1/(q*q-1));
        }
        D[i]=v;
    }
    return D[levels-1];
}
struct Sight {
    V x,y;
    R nu;
    Sight(R angle,R tilt):x{std::cos(angle),std::sin(angle)},y{-x.y,x.x},nu(tilt){}
    R front(V r)const{return std::sqrt(1-nu*nu)*dot(x,r);}
    // q_z=0 exactly. Project onto two sky axes at nonzero inclination.
    R sky(V u,V v)const{return dot(y,u)*dot(y,v)+nu*nu*dot(x,u)*dot(x,v);}
};
struct Apparent{
    R g,front,rho,delay,dt,res;
};
Apparent event(const State &z,int i,const Sight &n){
    State a=field(z);
    R delay=-eta*n.front(z.z[i]);
    R ds=delay+eta*n.front(z.z[0]);
    State star;
    for(int j=0;j<4;j++){
        star=z+advance(z,ds,3);
        ds=delay+eta*n.front(star.z[0]);
    }
    star=z+advance(z,ds,3);
    State b=field(star);
    R u=1-eta*n.front(a.z[i]),v=1-eta*n.front(b.z[0]);
    V D=z.z[i]-star.z[0];
    V vel=a.z[i]*(1/u)-b.z[0]*(1/v);
    R f=n.front(D);
    return {n.sky(D,vel),f,std::sqrt(n.sky(D,D)),delay,ds,ds+eta*f};
}
void visit(const State &start,int i,int num,R t,R h,R y,R Y,int modes,std::ostream &out){
    Sight straight(az,0);
    R t0=h*y/(y-Y);
    auto at=[&](R dt){return start+advance(start,dt,8);};
    // Solve the simultaneous geometric meridian before comparing the
    // two emitted positions at a common arrival time.
    for(int k=0;k<6;k++){
        State x=at(t0),v=field(x);
        t0-=dot(straight.y,x.z[i]-x.z[0])/dot(straight.y,v.z[i]-v.z[0]);
    }
    require(0<t0/h && t0/h<1,"meridian time");
    State pass=at(t0);
    for(int mode=0;mode<modes;mode++){
        R angle=az+(mode==2?-.0004L:mode==3?.0004L:0.L);
        R nu=mode==0?0.L:(mode==1?.006L:.002L);
        Sight n(angle,nu);
        auto eval=[&](R dt){
            return event(pass+advance(pass,dt,4),i,n);
        };
        R root=0;
        constexpr R delta=1e-5L;
        R slope=0;
        for(int k=0;k<5;k++){
            auto mid=eval(root);
            R ds=(eval(root+delta).g-eval(root-delta).g)/(2*delta);
            slope=ds/(1-eta*n.front(field(pass+advance(pass,root,4)).z[i]));
            require(slope>.02L,"arrival slope");
            root-=mid.g/ds;
            if(std::abs(mid.g)<1.e-16L)break;
        }
        auto q=eval(root);
        require(std::abs(q.g)<1.e-14L && std::abs(q.res)<1.e-17L,"retarded root");
        require(std::abs(root)<.02L && q.dt<0 && q.front>.85L && q.rho<.048L,"geometry");
        require(eval(root-delta).g<0 && eval(root+delta).g>0,"two signs");
        out<<i-1<<' '<<num<<' '<<mode<<' '<<t+t0<<' '<<root<<' '<<q.delay<<' '<<q.dt<<' '
           <<q.front<<' '<<q.rho<<' '<<slope<<' '<<q.g<<' '<<q.res<<'\n';
    }
}
int main(int argc,char**argv){
    try{
        require(argc==4,"absolute input output step");
        std::ifstream in(argv[1]);
        std::ofstream out(argv[2]);
        require(in && out,"file open");
        std::string name;
        int back,fwd,modes;
        in>>name>>back>>fwd>>modes;
        lambda=read(in);eta=std::sqrt(lambda);
        az=2*std::acos(-1.L)*read(in);
        m[0]=1;
        R total=1;
        for(int i=1;i<N;i++){m[i]=read(in);total+=m[i];}
        for(int i=1;i<N;i++)in>>first[i];
        State x{};
        for(int j: {0,N}){
            V v{};
            for(int i=1;i<N;i++){
                x.z[i+j]={read(in),read(in)};
                v-=x.z[i+j]*m[i];
            }
            x.z[j]=v*(1/total);
            for(int i=1;i<N;i++)x.z[i+j]+=x.z[j];
        }
        std::set<std::pair<int,int>> events;
        int a,b;
        while(in>>a>>b)require(events.insert({a+1,b}).second,"repeated epoch");
        require(events.size()>0 && modes>=1 && modes<=4,"event list");
        R size=std::stold(argv[3]);
        require(size>0 && size<=.5L,"step");
        out<<std::setprecision(21);
        out<<"A1 "<<name<<' '<<size<<' '<<modes<<' '<<events.size()<<' '<<LDBL_MANT_DIG<<'\n';
        Sight sky(az,0);
        for(int side:{-1,1}){
            auto cur=x;
            State carry{};
            int k[N]{};
            for(int i=1;i<N;i++)k[i]=first[i]-(side==-1);
            R h=size*side;
            int count=int((side>0?fwd:back)/size);
            for(int l=0;l<count;l++){
                auto prev=cur;
                State d=advance(prev,h,8)+carry;
                cur=prev+d;
                carry=d-(cur-prev);
                for(int i=1;i<N;i++){
                    R y=dot(sky.y,prev.z[i]-prev.z[0]),Y=dot(sky.y,cur.z[i]-cur.z[0]);
                    if(side*y>=0 || side*Y<0)continue;
                    if(events.erase({i,k[i]})){
                        visit(prev,i,k[i],l*h,h,y,Y,modes,out);
                    }
                    k[i]+=side;
                }
                if((l+1)%10000==0)std::cout<<"at "<<(l+1)*h<<" remaining "<<events.size()<<std::endl;
            }
        }
        require(events.empty(),"incomplete time interval");
        out<<"complete\n";out.flush();
        require(bool(out),"output");
        std::cout<<name<<" independent absolute check complete"<<std::endl;
    }catch(const std::exception&e){
        std::cerr<<e.what()<<std::endl;
        return 1;
    }
}
