"""Propose all fourteen odd-coordinate columns at each of the family nodes."""
from node_inverse import node_state
from endpoint import *

def run(first,stop):
    folder=ROOT/"normal-models";folder.mkdir(exist_ok=True)
    for node in range(first,stop):
        state,mm,ref=node_state(node);xx,t,_=state;dst=folder/f"{node:02}.json"
        if dst.exists():
            assert read(dst)["node_sha"]==sha(ref)
            continue
        proc=subprocess.Popen([str(ROOT/"probe-odd"),"6"],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True)
        blocks=[]
        for x in xx:
            cols=[]
            for j in range(14):
                values=[t/72,A(0)]
                for mass in mm:values.extend([mass,A(0)])
                for i in range(14):values.extend([x[2*i],A(0),x[2*i+1],A(0),A(0),A(int(i==j))])
                proc.stdin.write(" ".join(v.mid().str(25,radius=False) for v in values)+"\n");proc.stdin.flush()
                y=list(map(A,proc.stdout.readline().split()));assert len(y)==84 and all(v.is_zero() for v in y[4::6])
                cols.append(list(map(number,y[5::6])))
            blocks.append(list(map(list,zip(*cols))))
        proc.stdin.close();assert proc.wait()==0
        tmp=dst.with_suffix(".tmp");tmp.write_text(json.dumps(dict(node=node,node_sha=sha(ref),matrix=blocks)))
        tmp.replace(dst);print("full odd model",node,flush=True)
if __name__=="__main__":run(int(sys.argv[1]),int(sys.argv[2]))
