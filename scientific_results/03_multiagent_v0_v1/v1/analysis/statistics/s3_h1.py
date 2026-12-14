import pickle,random,json,math,collections,sys,time
from functools import lru_cache
d=pickle.load(open('data.pkl','rb'));y=d['y'];S=d['sets'];n=len(y);inv=d['inv']
R='/workspace/results/statistics/'
cnt=collections.Counter(i for s in S for i in s)
cand=[i for i,c in cnt.items() if c>=3]
mask=dict()
for r,s in enumerate(S):
    for i in s:
        if cnt[i]>=3: mask[i]=mask.get(i,0)|(1<<r)
M=[mask[i] for i in cand]
print('candidates',len(cand),flush=True)
@lru_cache(None)
def lf(N,K,k,m): # log hypergeom pmf
    return math.lgamma(K+1)-math.lgamma(k+1)-math.lgamma(K-k+1)+math.lgamma(N-K+1)-math.lgamma(m-k+1)-math.lgamma(N-K-m+k+1)+0 if False else None
@lru_cache(None)
def pupper(a,b,P,Q): # P(X>=a): a in pos(P train pos), b in neg(Q); margin total t=a+b, draws P
    t=a+b;N=P+Q;den=math.lgamma(N+1)-math.lgamma(P+1)-math.lgamma(Q+1)  # log C(N,P)
    # P(X=x)=C(t,x)C(N-t,P-x)/C(N,P)
    tot=0.0
    for x in range(a,min(t,P)+1):
        if P-x>N-t or P-x<0: continue
        tot+=math.exp(math.lgamma(t+1)-math.lgamma(x+1)-math.lgamma(t-x+1)+math.lgamma(N-t+1)-math.lgamma(P-x+1)-math.lgamma(N-t-P+x+1)-(math.lgamma(N+1)-math.lgamma(P+1)-math.lgamma(N-P+1)))
    return min(1.0,tot)
def auc(sc,lab):
    p=[s for s,l in zip(sc,lab) if l];q=[s for s,l in zip(sc,lab) if not l]
    return sum((a>b)+0.5*(a==b) for a in p for b in q)/(len(p)*len(q))
def folds(lab,seed,k=5):
    r=random.Random(seed);pos=[i for i in range(n) if lab[i]];neg=[i for i in range(n) if not lab[i]]
    r.shuffle(pos);r.shuffle(neg)
    return [pos[f::k]+neg[f::k] for f in range(k)]
KS=(10,50,200)
def cv(lab,seed,detail=False):
    sc={K:[0]*n for K in KS};sel_info=[]
    for te in folds(lab,seed):
        tes=set(te);tr=[i for i in range(n) if i not in tes]
        Pm=sum(1<<i for i in tr if lab[i]);Nm=sum(1<<i for i in tr if not lab[i])
        P=Pm.bit_count();Q=Nm.bit_count()
        up=[];dn=[]
        for j,m in enumerate(M):
            a=(m&Pm).bit_count();b=(m&Nm).bit_count()
            if a+b<3: continue
            up.append((pupper(a,b,P,Q),j))
            dn.append((pupper(b,a,Q,P),j))
        up.sort();dn.sort()
        if detail: sel_info.append((up[0][0],dn[0][0]))
        for K in KS:
            um=[M[j] for _,j in up[:K]];dm=[M[j] for _,j in dn[:K]]
            for i in te:
                bit=1<<i
                sc[K][i]=sum(1 for m in um if m&bit)-sum(1 for m in dm if m&bit)
    return {K:auc(sc[K],lab) for K in KS},sel_info
if __name__=='__main__':
    t=time.time()
    obs=[cv(y,s,True) for s in (11,12,13)]
    print('obs',[o[0] for o in obs],'minp per fold',[o[1] for o in obs],time.time()-t,flush=True)
    NP=int(sys.argv[1]);rng=random.Random(7);null=[]
    for p in range(NP):
        yl=rng.sample(y,n);null.append(cv(yl,100+p)[0])
        if p==0: print('time/perm',time.time()-t,flush=True)
    oa={K:sum(o[0][K] for o in obs)/3 for K in KS}
    res=dict(obs_auc_per_repeat=[o[0] for o in obs],obs_mean=oa,n_cand=len(cand),NP=NP,
      p_perm={K:(1+sum(x[K]>=oa[K] for x in null))/(NP+1) for K in KS},
      null_mean={K:sum(x[K] for x in null)/NP for K in KS},
      null_q95={K:sorted(x[K] for x in null)[int(.95*NP)] for K in KS},
      null_sd={K:(sum((x[K]-sum(z[K] for z in null)/NP)**2 for x in null)/NP)**.5 for K in KS})
    json.dump(res,open(R+'h1_nested_cv.json','w'),indent=1);print(res)
