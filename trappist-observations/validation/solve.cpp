#include "green.hpp"
using namespace cert;
// A single pass gives the complete meridian chronology, including unused events.
// Initial data are exact binary64 rationals. The only rounding in reported x and
// y' predictors is covered by the separate 1e-11 coordinate tolerance.
struct Passage {
    Center&c;
    std::ofstream stream;
    int direction,zero[7]{},splits=0,depth=0;
    double time=0,minY=1.,margin=100.,entry[7][2]{},dist[7][7]{};
    static constexpr double small=1./8192;
    explicit Passage(Center&center,const char*path):c(center),stream(path){
        direction=c.h>0?1:-1;
        for(int i=0;i<7;i++){
            for(int j=0;j<2;j++){
                entry[i][j]=midpoint(c.state[3*i+j].x);
                Ball z;arb_set_d(z.x,entry[i][j]);
                need(arb_equal(z.x,c.state[3*i+j].x),"initial value not binary64");
            }
            for(int j=0;j<i;j++)dist[i][j]=distance(entry[i],entry[j]);
        }
        stream<<std::setprecision(17);
        need(bool(stream),"output open");
    }
    static double distance(const double*x,const double*y){
        return std::sqrt(sq(x[0]-y[0])+sq(x[1]-y[1]));
    }
    double evaluate(int i,double u){
        const auto&s=c.a[i];
        double v=s.p[c.n];
        for(int k=c.n-1;k>=0;k--)v=s.p[k]+u*v;
        return v;
    }
    // Exclude coincidence up to ANY rigid rotation. Test all interplanet
    // distances on the full time interval of each subbox. The point value
    // used for each comparison is enclosed with an explicit outward buffer.
    void separate(double l,double r,int lev){
        need(lev<=35 && l>=0 && r<=1 && l<r,"possible shape recurrence");
        const double u=.5*(l+r),span=std::abs(c.h)*.5*(r-l);
        double pt[7][2];
        for(int i=0;i<7;i++){
            for(int j=0;j<2;j++)pt[i][j]=evaluate(3*i+j,u);
            for(int j=0;j<i;j++){
                const double d=std::abs(distance(pt[i],pt[j])-dist[i][j]);
                // Cartesian tube <=1e-9, midpoint polynomial roundoff
                // <=1e-11 per coordinate. True speed <=1.26 for every body.
                const double slack=d-upper(2.52*span+1.e-8);
                if(slack>1.e-11){
                    margin=std::min(margin,lower(slack-1.e-12));
                    depth=std::max(depth,lev);return;
                }
            }
        }
        splits++;
        separate(l,u,lev+1);separate(u,r,lev+1);
    }
    double precise(int i,double t){
        Ball x,y;arb_set_d(x.x,t);
        for(int k=c.n;k>=0;k--){
            arb_mul(y.x,y.x,x.x,144);arb_add(y.x,y.x,c.g.at(i,0,k),144);
        }
        need(radius(y.x)<1.e-13,"wide point evaluation");
        double m=midpoint(y.x);
        need(std::abs(m)<6,"point magnitude");
        return m;
    }
    void process(int step){
        // All q polynomials are planar. This sharpens the global time coverage
        // without requiring the nominal period or a measured transit label.
        for(int i=0;i<21;i++){
            double s=0;for(int k=0;k<=c.n;k++)s+=radius(c.g.at(i,0,k));
            need(upper(s)<1e-12 && c.a[i].sum<10,"polynomial evaluation bound");
        }
        if(step==0){
            need(std::abs(c.h)>small && small/std::abs(c.h)*std::abs(c.h)==small,"initial gap");
            separate(small/std::abs(c.h),1.,0);
        }else separate(0.,1.,0);
        for(int j=0;j<7;j++){
            int i=3*j;
            double y=c.a[i+1].p[0],end=midpoint(c.state[i+1].x);
            minY=std::min({minY,std::abs(y),std::abs(end)});
            need(minY>4.e-10,"ambiguous endpoint sign");
            if((y>0)==(end>0))continue;
            double x=c.a[i].p[0],X=midpoint(c.state[i].x);
            need(std::abs(x)>.65 && std::abs(X)>.65 && x*X>0.,"ambiguous meridian");
            need((end>0)==(direction*x>0),"wrong crossing direction");
            if(x<0)continue;
            double l=0.,r=1.;
            for(int k=0;k<48;k++){
                double s=.5*(l+r);
                if((evaluate(i+1,s)>0)==(y>0))l=s;
                else r=s;
            }
            double t=.5*(l+r);
            double Y=precise(i+1,t);
            double q=precise(i,t),v=precise(i+22,t);
            need(std::abs(Y)<9.e-12 && q>.87 && v>.20,"invalid crossing");
            // Absolute clock proposal is dyadic. The verifier additionally
            // allows 1e-10 for the round-trip decimal formatting.
            stream<<"R "<<j<<" "<<zero[j]++<<" "<<step<<" "<<t<<" "<<q<<" "<<v;
            // Simultaneous q_x and raw v_y for every planet. The reader
            // reconstructs the stellar barycentre and proxy with exact masses.
            for(int k=0;k<7;k++)if(k!=j)
                stream<<" "<<precise(3*k,t)<<" "<<precise(3*k+22,t);
            stream<<"\n";
        }
    }
};
int main(int argc,char**argv){
    try{
        environment();
        need(argc==8,"usage: solve graph start degree variational step count chronology");
        Center c(argv[1],atoi(argv[3]),atoi(argv[4]),atof(argv[5]));
        need(std::abs(c.h)==.125 || std::abs(c.h)==.0625 || std::abs(c.h)==.03125,"non-dyadic step");
        int count=atoi(argv[6]);need(count>0 && count*std::abs(c.h)<=15000,"window");
        std::ifstream file(argv[2]);
        c.start(file);
        Deriv d(c);Green grid;
        Passage times(c,argv[7]);
        auto begin=std::chrono::steady_clock::now();
        times.stream<<"S2 "<<c.n<<" "<<c.m<<" "<<c.h<<" "<<count<<"\n";
        for(int k=0;k<count;k++){
            c.advance();
            d.advance();
            grid.push(c,d);
            times.process(k);
            if(k==0 || (k+1)%1000==0 || k+1==count){
                environment();
                double dt=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();
                std::cout<<std::setprecision(8)<<"at "<<k+1<<" ms "<<dt*1000/(k+1);
                grid.screen(std::cout);std::cout<<" y "<<times.minY<<" shape "<<times.margin<<std::endl;
                times.stream<<"G ";grid.log(times.stream);
                times.stream<<" "<<times.minY<<" "<<times.margin<<" "<<times.depth<<" "<<times.splits<<std::endl;
                need(bool(times.stream),"failed checkpoint write");
            }
        }
        times.stream<<"Z ";
        for(int i=0;i<7;i++)times.stream<<times.zero[i]<<" ";
        times.stream<<std::endl;
        need(bool(times.stream),"failed end of stream");
    }catch(const std::exception&e){std::cerr<<e.what()<<std::endl;return 1;}
    return 0;
}
