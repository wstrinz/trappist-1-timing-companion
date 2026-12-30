"""Exact binary64 input conversion and rational constants for the spatial IVP."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from common import *
HERE=BASE/'validation'
PIN.update({'adm-3.graph':'c338585b97fe73ee1c3875169c479c859153cd21772e813b026133dde77a135e',
'interval_flow.cpp':'6f7634a37a51bad7edb425b1913658c09a2cedf07d794ecf09f47e913cb2487d',
'field_graph.py':'59b1c080df48dec3376998e4ae901ac27cb53524d529a5ef0d781097d00d90af',
'ray-fixed.json':'03028702ba972eaafa4d3e29b1e197ca218586b517e9184386a525ce50f2fc25'})
PIN['jacobi.json']='f0b11d2661505493c74d8169fa505d34b07972ab15468982b50c942fe9e113ed'
PIN['orbits14.json']='e08c9deccb380612ed3a580275c721b04dbb315907509a0a854b28749c21f017'
SUBJECT={'ray':'ray-fixed','jac':'jacobi','compact':'orbits14'}
SOURCE={'ray':'initial','jac':'jacobi','compact':'compact'}
def input42(record=False,trial='ray'):
    for n in ('adm-3.graph','interval_flow.cpp','field_graph.py'):checked(FLOW/n)
    model=checked(BASE/'fit'/(SUBJECT[trial]+'.json'))['solution']
    if trial=='ray':assert list(map(float,MASSES))==model['masses']
    x=[v for i,q in enumerate(model['x']) for v in ([F(q)] if i%2==0 else [F(q),F(0)])]
    assert len(x)==42
    file=HERE/(SOURCE[trial]+'.txt')
    text=(' '.join(map(str,x))+'\n').encode()
    if record:file.write_bytes(text)
    assert file.read_bytes()==text
    return x,F(model['epoch']),F(model['scale'])/COE[0][-2]

def winding(x):
    # Initial phase unwrapped continuously from the earlier reflected labeling.
    arch=read_input('geometry.json')['reverse']
    az=a(arch['params'][2]);shifts=arch['shifts']
    first=[]
    for j in range(7):
        angle=-A.atan2(a(COE[0][2*j+1]),a(COE[0][2*j]))/(2*A.pi())-az
        nominal=A.atan2(a(x[3*j+1]),a(x[3*j]))/(2*A.pi())
        raw=nominal+round(float((angle-nominal).mid()))
        # The ball changes this by far less than 1e-10 turn.
        assert abs(raw-angle)<a('.1')
        epoch=int(raw.floor().unique_fmpz())+1
        assert raw+ball('1e-9')>epoch-1 and raw+ball('1e-9')<epoch
        first.append(epoch-shifts[j])
    return first

def caps(x):
    m=MASSES
    l=F('.87');u=F('5.8');p=F('.22');v=F('1.25')
    star=[l]*7;pairmat=[[p]*7]*7
    pn=rf.pn_caps(m,LAM,star,pairmat,[v]*7,F(0))
    acc,J,H,_=rf.newton_caps(m,star,pairmat,F(0))
    field=rf.norm([v]*7+[acc])+pn[0]
    L=J+pn[1]
    assert L<F('3.12') and H+pn[2]<13 and field<5 and pn[0]<F('5e-6')
    # True acceleration of each q includes D PN times the vector field.
    Amax=1/l**2+sum(m)/l**2+sum(m)/p**2+pn[0]+field*pn[1]
    Vmax=v+pn[0]
    assert Amax<F('1.34') and Vmax<F('1.26')
    assert a(L/8).exp()<a('1.5')
    assert F('1.5')*F('1.01')<F('1.52')
    assert F('1.5')*F(13,16)*F('1.52')**2<3
    # Rotation-invariant pair distance is strictly monotone near the anchor.
    # Its half squared derivative has a signed margin at zero. Bound changes
    # via |q'| and |q''|, including the velocity-vs-proxy conversion.
    d=[x[j]-x[j+3] for j in range(3)]
    dv=[x[j+21]-x[j+24] for j in range(3)]
    w=abs(sum(t*r for t,r in zip(d,dv)))
    k=F('1e-10')
    slack=w-2*k*2*Vmax-(2*pn[0]+2*k)*2*u-(4*Vmax**2+2*u*2*Amax)/8192
    assert slack>F('.1')
    return dict(field=up(field),first=up(L),second=up(H+pn[2]),accel=up(Amax),speed=up(Vmax),
        PN=pn,initial_pair_margin=down(slack))

def observer():
    # Same coordinate star convention as the repeating proof. Rounded cap
    # constants use the wider IVP domain of caps().
    mu=sum(MASSES);l=F('.87');z=F('1.26')
    w0=mu*F('1.25');w=z; a0=5*mu;B=F('5.01')
    assert w0+F('1.25')<w and 5+a0<B
    jump=LAM*(w0**3/2+mu*(12*w0+16*w)/(4*l))
    speed=w0+jump
    j=z/l
    accel=a0+LAM*(3*w0*w0*a0/2+mu*(j*(12*w0+16*w)+12*a0+16*B+4*j*w)/(4*l))
    pos=mu*F('5.8')+15000*(jump+mu*F('5e-6'))
    eta=F('.000278')
    assert LAM<eta**2 and speed<F('.00028') and accel<F('.0011') and pos<F('.002')
    tau=eta*F('5.8')/(1-eta*speed)
    sp=eta*(z+2*speed)/(1-eta*speed)
    spp=eta*(F('1.34')+accel+accel*(1+sp)**2)/(1-eta*speed)
    dz=speed*tau;vz=accel*tau+speed*sp
    B2=F('1.34')+accel+accel*(1+sp)**2+speed*spp
    lp=1-eta*(z+speed)
    assert tau<F('.0017') and lp>F('.9996') and B2<F('1.35')
    # The center is exactly planar. Every perturbed raw state lies within
    # 1e-9 of the polynomial. Use 1e-8 throughout for extra reserve.
    expected=F('1e-8')
    assert F('.63')-2*(F('5.8')+F('1.25'))*expected>F('.629')
    # Near either meridian use the raw proxy momentum and the PN correction.
    dx=(F('.629')-F('.062')*F('1.25'))/F('5.8')-F('5e-6')-vz
    dy=expected+F('5e-6')+vz
    dperp=expected+dz
    X=dperp*dy/dx
    band=F('.001')
    neg=F('1e-6')
    low=dx**2-(band+dz+dperp)*B2
    loss=(band+dz+dperp)*(z+vz)*eta*(F('1.34')+accel)/lp**3
    assert dx>F('.09') and neg>dz+X
    assert low/(2-lp)**2-loss>F('.006')
    assert dperp+X<F('1e-6') and l*l-F('.062')**2-expected**2>F('.86')**2
    return dict(speed=up(speed),accel=up(accel),position=up(pos),star_leg=up(tau),
        bary_drift=up(jump+mu*F('5e-6')),proxy_error=up(jump),
        derivative_error=up(vz),displacement=up(dz),xlim=up(X),perp_speed=down(dx),
        sky_slope=down(low/(2-lp)**2-loss),impact=up(dperp+X),front=down(F('.86')-dz),
        slope_root=down((dx**2-(X+dperp)*B2)/(2-lp)**2),arrival_lower=down(lp))
if __name__=='__main__':
    name='compact' if '--compact' in sys.argv else 'jac' if '--jacobi' in sys.argv else 'ray'
    x,t0,dt=input42('--record' in sys.argv,name)
    d=dict(caps=caps(x),observer=observer(),epoch=t0,unit=dt,first=winding(x))
    print('first positive epochs',d['first'])
    print('caps',d['caps']);print('geometry',d['observer'])
    save_or_check(HERE/('constants'+('' if name=='ray' else '-'+SOURCE[name])+'.json'),d,'--record' in sys.argv)
