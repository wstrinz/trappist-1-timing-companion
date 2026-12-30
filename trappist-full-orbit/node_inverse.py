"""Build a local bordered shooting inverse and replay the failing E36 column."""
from recenter import Shooting
from nominal_inverse import *

idx=range(28)
def node_state(node):
    path=ROOT/"family-nodes"/f"{node:02}.json"
    p=read(path);xx=[list(map(a,row)) for row in p["knots"]]
    for i in phase:xx[0][i]=X[0][i]
    mm=m[:];mm[3]+=a(p["mass_offset"])
    return (xx,a(p["period"]),a(p["angle"])),mm,path

def write_model(node):
    state,mm,path=node_state(node)
    sh=Shooting(X)
    _,_,aa,tt,last=sh.measure(state,mm,True);sh.flow.close()
    gg=cut(gradients(state[0][0],mm),range(2),idx)
    out=dict(node=node,node_sha=sha(path),normalized_mass=read(path)["normalized_mass"],
             matrix=[[[number(z) for z in row] for row in bl.tolist()] for bl in aa],
             time=[list(map(number,v)) for v in tt],angle=list(map(number,clockwise(last))),
             levels=[[number(z) for z in row] for row in gg.tolist()])
    dst=ROOT/"node-models";dst.mkdir(exist_ok=True)
    p=dst/f"{node:02}.json";tmp=p.with_suffix(".tmp");tmp.write_text(json.dumps(out));tmp.replace(p)

class NodeInverse:
    def __init__(self,node):
        ctx.prec=896
        self.path=ROOT/"node-models"/f"{node:02}.json";raw=read(self.path)
        assert raw["node_sha"]==sha(ROOT/"family-nodes"/f"{node:02}.json")
        mat=lambda b:M([list(map(a,row)) for row in b])
        self.A=[mat(b) for b in raw["matrix"]];self.time=[vec(list(map(a,t))) for t in raw["time"]]
        self.angle=vec(list(map(a,raw["angle"])));self.G=mat(raw["levels"])
        h=M(28,28)
        for j,i in enumerate(free):h[i,j]=1
        h[0,26]=1
        self.b=[h];self.prefix=[identity(28)]
        for k,block in enumerate(self.A):
            b=block*self.b[-1]
            for i in idx:
                b[i,25]+=self.time[k][i,0]
                if k==71:b[i,27]+=self.angle[i,0]
            self.b.append(b);self.prefix.append(block*self.prefix[-1])
        reduced=M(cut(self.b[-1]-h,rows,idx).tolist()+(self.G*h).tolist())
        self.ci=reduced.inv();assert all(v.is_finite() for v in self.ci.entries())
        self.pi=[t.inv() for t in self.prefix]
    def weights(self,k):
        w=-cut(self.ci,idx,range(26))*cut(self.prefix[-1]*self.pi[k+1],rows,idx)
        # Negative inverse columns in the 72 state blocks, then the two scalars.
        return [b*w+(self.prefix[j]*self.pi[k+1] if j>k else M(28,28))
                for j,b in enumerate(self.b[:-1])]+[cut(w,[25,27],idx)]

def replay(node):
    inv=NodeInverse(node);src=ROOT/f"corrected-J-{node:02}-00.json"
    tape=read(src);assert tape["node_sha"]==read(inv.path)["node_sha"] and tape["input_coordinate"]==0
    assert tape["input_knot"]==71 and tape["native"]==sha(ROOT/"native-controls.json")
    d=vec(list(map(A,tape["closing_column"])))
    error=d-cut(inv.A[71],idx,[0])
    result=[w*error for w in inv.weights(71)]
    upper=max(v.abs_upper() for block in result for v in block.entries())
    out=dict(node=node,model=sha(inv.path),column_source=sha(src),old_lower=tape["lower"],
             new_column_upper=box(upper),input_knot=71,input_coordinate=0,
             scope="One entire column of I-R DF at the corrected point, using the local inverse.")
    (ROOT/f"node-column-{node:02}.json").write_text(json.dumps(out,indent=2))
    print("node",node,"old lower",float(A(tape["lower"])),"new upper",float(upper),flush=True)

if __name__=="__main__":
    if sys.argv[1]=="models":
        for node in range(int(sys.argv[2]),int(sys.argv[3])):
            path=ROOT/"node-models"/f"{node:02}.json"
            if path.exists():
                assert read(path)["node_sha"]==sha(ROOT/"family-nodes"/f"{node:02}.json")
            else:write_model(node)
            print("local model",node,flush=True)
    else:
        node=int(sys.argv[1]);write_model(node);replay(node)
