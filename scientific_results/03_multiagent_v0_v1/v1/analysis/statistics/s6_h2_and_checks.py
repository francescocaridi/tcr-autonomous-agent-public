# H2 minimal (AA 3-mer frequency burden, in-fold selection, matched 3-repeat perm null); size-normalised overlap; duplicate-pair-grouped H1 CV.
import pickle,random,json,math,time,os,statistics as st
import s3_h1 as s
from s4_h1_corrected import Pool
R='/workspace/results/statistics/';y=s.y;n=s.n;SEEDS=(11,12,13);K=20
t0=time.time()
# --- 3-mer frequency matrix (unique junctions per repertoire; no abundance)
import collections
inv=s.inv;vocab3={};X=[]
for S in s.S:
    c=collections.Counter()
    for i in S:
        q=inv[i]
        for a in range(len(q)-2): c[q[a:a+3]]+=1
    tot=sum(c.values());X.append({k:v/tot for k,v in c.items()})
    for k in c: vocab3.setdefault(k,len(vocab3))
F=len(vocab3);cols=[[0.0]*n for _ in range(F)]
for r,x in enumerate(X):
    for k,v in x.items(): cols[vocab3[k]][r]=v
print('features',F,time.time()-t0,flush=True)
def auc(sc,lab): return s.auc(sc,lab)
def cv3(lab,seed):
    sc=[0.0]*n
    for te in s.folds(lab,seed):
        tes=set(te);tr=[i for i in range(n) if i not in tes]
        pos=[i for i in tr if lab[i]];neg=[i for i in tr if not lab[i]]
        stats=[]
        for f in range(F):
            c=cols[f];a=[c[i] for i in pos];b=[c[i] for i in neg]
            ma=sum(a)/len(a);mb=sum(b)/len(b)
            va=sum((v-ma)**2 for v in a)/(len(a)-1);vb=sum((v-mb)**2 for v in b)/(len(b)-1)
            se=math.sqrt(va/len(a)+vb/len(b))+1e-12
            mu=(sum(a)+sum(b))/len(tr);sd=math.sqrt((sum((v-mu)**2 for v in a)+sum((v-mu)**2 for v in b))/(len(tr)-1))+1e-12
            stats.append(((ma-mb)/se,f,mu,sd))
        top=sorted(stats,key=lambda z:-abs(z[0]))[:K]
        for i in te: sc[i]=sum(math.copysign(1,t)*(cols[f][i]-mu)/sd for t,f,mu,sd in top)
    return auc(sc,lab)
def stat(lab):
    v=[cv3(lab,sd) for sd in SEEDS];return sum(v)/3,v
def nullw(p): return stat(random.Random(9000+p).sample(y,n))[0]
if __name__=='__main__':
    import sys;NP=int(sys.argv[1])
    t=time.time();om,per=stat(y);print('obs',om,per,time.time()-t,flush=True)
    with Pool(4) as P: null=P.map(nullw,range(NP))
    p=(1+sum(x>=om for x in null))/(NP+1)
    h2=dict(K=K,n_features=F,NP=NP,obs_mean_auc=om,obs_per_repeat=per,p_perm_matched=p,null_mean=st.mean(null),null_sd=st.pstdev(null),
            null_q95=sorted(null)[int(.95*NP)],runtime=time.time()-t0)
    # --- size-normalised overlap, 10000 perms
    sz=[len(x) for x in s.S];pairs=[(i,j) for i in range(n) for j in range(i+1,n)]
    nov=[len(s.S[i]&s.S[j])/math.sqrt(sz[i]*sz[j]) for i,j in pairs]
    def ovs(lab):
        w=[];b=[]
        for (i,j),o in zip(pairs,nov): (w if lab[i]==lab[j] else b).append(o)
        return sum(w)/len(w)-sum(b)/len(b)
    rng=random.Random(77);ob=ovs(y);nl=[ovs(rng.sample(y,n)) for _ in range(5000)]
    h3n=dict(obs=ob,p_two_sided=(1+sum(abs(x)>=abs(ob) for x in nl))/5001,null_sd=st.pstdev(nl),NP=5000)
    # --- grouped CV: keep near-duplicate pair (7,93) in same test fold
    orig=s.folds
    def gfolds(lab,seed,k=5):
        fs=[list(f) for f in orig(lab,seed,k)]
        f7=[f for f in fs if 7 in f][0];f93=[f for f in fs if 93 in f][0]
        if f7 is not f93:
            x=[i for i in f7 if i!=7 and lab[i]==lab[93]][0]
            f7[f7.index(x)]=93;f93[f93.index(93)]=x
        return fs
    s.folds=gfolds
    g=[s.cv(y,sd)[0] for sd in SEEDS];s.folds=orig
    gm={k:sum(r[k] for r in g)/3 for k in s.KS}
    json.dump(dict(H2_3mer=h2,overlap_size_normalised=h3n,grouped_cv_pair7_93=dict(per_repeat=g,mean=gm)),open(R+'h2_and_checks_corrected.json','w'),indent=1)
    print(open(R+'h2_and_checks_corrected.json').read())
