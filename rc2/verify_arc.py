from arc161 import *
def check():
 cfg,curves=build('joint')
 records=json.loads((ROOT/'arc161.json').read_bytes())
 assert len(records)==3
 summary=[]
 for row,m,lf,uf in zip(records,[0,1,3],['345.445014','341.983932','335.061768'],['346.678455','343.208391','336.268263']):
    B=F(lf);assert row['m']==m and F(row['gate'])==B
    t=Test(cfg['geometry'],curves,(m,B))
    remaining=t.run()['remaining']
    assert len(remaining)==3==len(row['sep'])
    proof=row['example']['brackets'];found=False
    for q,rec in zip(remaining,row['sep']):
        assert rec['id']==q['labels'] and F(rec['trial'])==B
        info,_=enclose(t,q)
        v=[0,0,0];cost=0
        for label,x in rec['weights'].items():
            a=F(x);assert a>0 and label[-1] in '+-'
            s=1 if label[-1]=='+' else -1
            r=info['coefficients'][label[:-1]]
            cost+=a*(r['tolerance'][1]+r['shi']-s*r['c'])
            v=[u+s*a*y for u,y in zip(v,[1,r['dt'],r['slope']])]
        assert v==[0]*3 and cost<0
        if q['labels']==[proof['b_index']]:
            t.tol=dates((m,F(400)))[1]
            z=verify(t,q,F(proof['epoch_s']),F(proof['unit_s']),F(proof['az_turns'])+proof['b_index'])
            t.tol=dates((m,B))[1]
            assert z and 400-z['margin']<=F(uf)
            assert len(z['dates'])==161 and digest_record(z)==proof['digest']
            assert {k:v for k,v in json.loads(json.dumps(z,default=str)).items() if k!='dates'}=={k:v for k,v in proof.items() if k!='digest'}
            found=True
    assert found
    summary.append([m,lf,uf])
 save('arc-verified.json',summary)
 print('PASS 9 chart separations and 483 event brackets')
if __name__=='__main__':check()
