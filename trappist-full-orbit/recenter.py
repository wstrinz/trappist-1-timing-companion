"""Numerical multiple-shooting recentering, with fresh panel Jacobians.

These centers are proposals for subsequent interval verification.
"""
from endpoint import *
from time import monotonic
import os
for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):os.environ[key]="1"

def direction(j):
    return [A(int(i==j)) for i in range(28)]

class Shooting:
    def __init__(self,reference):
        self.flow=Probe(6)
        self.zero=direction(-1)
        self.target=invariants(reference[0],m)
        self.H=M(28,28)
        for j,i in enumerate(free):self.H[i,j]=1
        self.H[0,26]=1

    def measure(self,state,mm,derivatives=False):
        xx,t,theta=state
        c,s=theta.cos(),theta.sin()
        Ablocks=[];timecols=[];res=[]
        for k,x in enumerate(xx):
            y,tc=self.flow(k,x,mm,t,self.zero,dt=1)
            if k==71:y,tc=rot(y,c,s),rot(tc,c,s)
            res.append([v-w for v,w in zip(y,xx[(k+1)%72])])
            if derivatives:
                columns=[]
                for j in range(28):
                    col=self.flow(k,x,mm,t,direction(j))[1]
                    columns.append(rot(col,c,s) if k==71 else col)
                Ablocks.append(M(columns).transpose());timecols.append(tc)
        lev=[v-w for v,w in zip(invariants(xx[0],mm),self.target)]
        return res,lev,Ablocks,timecols,y

    def correction(self,state,mm):
        xx,t,theta=state
        residual,levels,ab,tc,y=self.measure(state,mm,True)
        ds=[self.H];gs=[M(28,1)]
        for k in range(72):
            d=ab[k]*ds[-1]
            for i in range(28):d[i,25]+=tc[k][i]
            if k==71:
                for i,v in enumerate(clockwise(y)):d[i,27]+=v
            # These are numerical proposals. Round between multiplications so
            # uncertainty in text-rendered probe output cannot wrap 72 times.
            ds.append(M([[v.mid() for v in row] for row in d.tolist()]))
            gs.append(vec([v.mid() for v in (ab[k]*gs[-1]+vec(residual[k])).entries()]))
        G=cut(gradients(xx[0],mm),range(2),range(28))
        C=M(cut(ds[-1]-self.H,rows,range(28)).tolist()+(G*self.H).tolist())
        rhs=vec([-gs[-1][i,0] for i in rows]+[-v for v in levels])
        p=C.solve(rhs)
        self.last_blocks=ab;self.last_basis=ds;self.last_reduced=C
        return ([[v.mid() for v in (d*p+g).entries()] for d,g in zip(ds[:-1],gs[:-1])],
                 p[25,0].mid(),p[27,0].mid()),self.norm(residual,levels)

    def planar_spectrum(self,state,mm):
        import numpy as np
        x=state[0][0]
        drift=[sum(mm[j+1]*x[14+2*j+i] for j in range(7))/sum(mm) for i in (0,1)]
        ff=f(x[:14]+[v-drift[i%2] for i,v in enumerate(x[14:])],mm,lam)
        st=[-sum(mm[j+1]*ff[14+2*j+i] for j in range(7))/mm[0] for i in (0,1)]
        N=M([[v,w] for v,w in zip(ff[:14]+[v-st[i%2] for i,v in enumerate(ff[14:])],clockwise(x))])
        I=M([[int(i==j) for j in range(28)] for i in range(28)])
        keep=[j for j in range(28) if j not in phase+omit]
        G=cut(gradients(x,mm),range(2),range(28))
        K=cut(I,range(28),keep)-cut(I,range(28),omit)*cut(G,range(2),omit).inv()*cut(G,range(2),keep)
        L=cut(I-N*cut(N,phase,range(2)).inv()*cut(I,phase,range(28)),keep,range(28))
        P=I
        for z in self.last_blocks:P=M([[v.mid() for v in r] for r in (z*P).tolist()])
        Q=L*P*K
        eig=np.linalg.eigvals(np.array([[float(v.mid()) for v in r] for r in Q.tolist()]))
        return dict(eigenvalues=[[float(v.real),float(v.imag)] for v in eig],
                    spectral_radius=float(max(abs(eig))),distance_to_one=float(min(abs(eig-1))))

    @staticmethod
    def norm(residual,levels):
        return max(float(vmax(residual)),max(float(abs(v))*10000 for v in levels))

def advance(state,d,scale):
    xx,T0,t0=state
    return ([[ (p+scale*q).mid() for p,q in zip(x,y)] for x,y in zip(xx,d[0])],
            (T0+scale*d[1]).mid(),(t0+scale*d[2]).mid())

def secant(state,prev,delta_mass):
    return ([[(v-w)/delta_mass for v,w in zip(r,s)] for r,s in zip(state[0],prev[0])],
            (state[1]-prev[1])/delta_mass,(state[2]-prev[2])/delta_mass)

def iterate(sh,state,mm):
    for i in range(12):
        try:dx,err=sh.correction(state,mm)
        except ZeroDivisionError:
            print("singular numerical shooting matrix",flush=True)
            return state,False
        size=max(float(vmax(dx[0])),float(abs(dx[1])),float(abs(dx[2])))
        if not (size<float("inf") and err<float("inf")):return state,False
        print("newton",i,"residual",err,"correction",size,flush=True)
        if err<3e-14 and size<2e-7:return state,True
        for back in range(9):
            candidate=advance(state,dx,A(1)/(2**back))
            res,lev,*_=sh.measure(candidate,mm)
            if sh.norm(res,lev)<err*(1-0.1/(2**back)):break
        else:return state,False
        state=candidate
    return state,False

def run_side(sign,start):
    from refine_nominal import first_center
    reference,period=first_center()
    sh=Shooting(reference)
    path=ROOT/f"centers-{sign:+}";path.mkdir(exist_ok=True)
    p=read(ROOT/"predictor.json")
    tangent=([[a(v) for v in row] for row in p["knot_slope"]],a(p["period_slope"]),a(p["angle_slope"]))
    prev=(reference,period,A(0));base=F(0);step=F(start)
    last_step=None;curvature=None;start_index=0
    for file in sorted(path.glob("[0-9][0-9][0-9].json")):
        saved=read(file);new_base=sign*F(saved["mass_offset"])
        assert base<new_base<=F("1e-8")
        state=([[a(v) for v in row] for row in saved["knots"]],a(saved["period"]),a(saved["angle"]))
        h=new_base-base;new_tangent=secant(state,prev,a(sign*h))
        if last_step:curvature=secant(new_tangent,tangent,a(sign*(last_step+h)))
        prev=state;tangent=new_tangent;base=new_base;last_step=h;step=2*h
        start_index=int(file.stem)+1
    for trial_index in range(start_index,start_index+120):
        step=min(step,F("1e-8")-base)
        if step<=0:break
        mass=sign*(base+step);mm=m[:];mm[3]+=a(mass)
        print("trial",str(mass),"step",str(step),flush=True)
        prediction=advance(prev,tangent,a(sign*step))
        if curvature is not None:prediction=advance(prediction,curvature,a(step*(step+last_step)))
        state,ok=iterate(sh,prediction,mm)
        if not ok:
            step/=4
            if step<F("1e-14"):break
            continue
        defect,level,*_=sh.measure(state,mm)
        measure=sh.norm(defect,level)
        out=dict(mass_offset=str(mass),knots=[[number(v) for v in r] for r in state[0]],
                 period=number(state[1]),angle=number(state[2]),residual=measure,
                 numerical_levels=[number(v) for v in sh.target],level_reference="first E36 signed point correction",
                 omitted=[number(defect[-1][j]) for j in omit],planar_screen=sh.planar_spectrum(state,mm))
        (path/f"{trial_index:03}.json").write_text(json.dumps(out))
        print("accepted numerical center",str(mass),measure,flush=True)
        new_tangent=secant(state,prev,a(sign*step))
        if last_step:curvature=secant(new_tangent,tangent,a(sign*(last_step+step)))
        tangent=new_tangent;last_step=step
        prev=state;base+=step;step*=2
    sh.flow.close()

if __name__=="__main__":run_side(int(sys.argv[1]),sys.argv[2])
