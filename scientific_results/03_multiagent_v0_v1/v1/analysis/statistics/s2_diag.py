import pickle,random,json,statistics as st
d=pickle.load(open('data.pkl','rb'));y=d['y'];S=d['sets'];T=d['stats'];n=len(y)
R='/workspace/results/statistics/'
def auc(sc,lab):
    p=[s for s,l in zip(sc,lab) if l];q=[s for s,l in zip(sc,lab) if not l]
    return sum((a>b)+0.5*(a==b) for a in p for b in q)/(len(p)*len(q))
feat=dict(uniq_frac=[t['uniq']/t['n'] for t in T],n_unique=[t['uniq'] for t in T],meanlen=[t['meanlen'] for t in T],frac_CASS=[t['cassq'] for t in T])
for l in range(12,20): feat['len'+str(l)]=[t['lc'][l]/t['n'] for t in T]
rng=random.Random(1);out=dict()
perms=[rng.sample(y,n) for _ in range(1000)]
for k,v in feat.items():
    a=auc(v,y);null=[abs(auc(v,p)-.5) for p in perms]
    out[k]=dict(auc=a,p_perm=(1+sum(x>=abs(a-.5) for x in null))/1001,mean_pos=st.mean(x for x,l in zip(v,y) if l),mean_neg=st.mean(x for x,l in zip(v,y) if not l))
J=[[0]*n for _ in range(n)]
for i in range(n):
    for j in range(i+1,n):
        J[i][j]=J[j][i]=len(S[i]&S[j])
def ov(Ym):
    w=[];b=[]
    for i in range(n):
        for j in range(i+1,n):
            (w if Ym[i]==Ym[j] else b).append(J[i][j])
    return st.mean(w)-st.mean(b)
obs=ov(y);nul=[ov(p) for p in perms[:500]]
allov=[J[i][j] for i in range(n) for j in range(i+1,n)]
pairs=sorted(((J[i][j],i,j) for i in range(n) for j in range(i+1,n)),reverse=True)[:5]
res=dict(features=out,overlap=dict(obs_within_minus_between=obs,p_perm=(1+sum(abs(x)>=abs(obs) for x in nul))/501,
 mean_pair_overlap=st.mean(allov),median=st.median(allov),max=max(allov),top5=[(c,i,j,y[i],y[j]) for c,i,j in pairs],
 within_pos=st.mean(J[i][j] for i in range(n) for j in range(i+1,n) if y[i] and y[j]),
 within_neg=st.mean(J[i][j] for i in range(n) for j in range(i+1,n) if not y[i] and not y[j])),
 n_pos=sum(y),unique_range=[min(len(s) for s in S),max(len(s) for s in S)])
json.dump(res,open(R+'h3_diagnostics.json','w'),indent=1)
for k,v in out.items(): print(k,[round(b,4) for b in v.values()])
print(res['overlap'],res['unique_range'])
