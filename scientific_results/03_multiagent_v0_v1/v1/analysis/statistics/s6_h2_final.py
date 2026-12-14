import os; os.chdir("/workspace/work/statistics")
# FINAL H2: AA 3-mer burden (K=20, in-fold Welch-t selection), matched 3-repeat permutation null with large NP,
# plus diagnosis of null mean < 0.5: pooled AUC vs mean within-fold AUC under permutation.
import sys,random,json,math,time,collections,statistics as st
import s3_h1 as s
from s4_h1_corrected import Pool
R='/workspace/results/statistics/';y=s.y;n=s.n;SEEDS=(11,12,13);K=20
t0=time.time()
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
def cv3(lab,seed):
    sc=[0.0]*n;fa=[];fold_ids=[]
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
        tl=[lab[i] for i in te]
        fa.append(s.auc([sc[i] for i in te],tl) if 0<sum(tl)<len(tl) else float('nan'))
    return s.auc(sc,lab),sum(fa)/len(fa)
def stat(lab):
    v=[cv3(lab,sd) for sd in SEEDS];return sum(a for a,_ in v)/3,sum(b for _,b in v)/3,[a for a,_ in v]
def nullw(p): return stat(random.Random(9000+p).sample(y,n))[:2]
if __name__=='__main__':
    NP=int(sys.argv[1]);t=time.time()
    om,omf,per=stat(y);print('obs',om,omf,per,time.time()-t,flush=True)
    with Pool(10) as P: null=P.map(nullw,range(NP))
    pooled=[a for a,_ in null];fold=[b for _,b in null]
    p=(1+sum(x>=om for x in pooled))/(NP+1)
    pf=(1+sum(x>=omf for x in fold))/(NP+1)
    mean=st.mean(pooled);sdv=st.stdev(pooled)
    res=dict(K=K,n_features=F,NP=NP,obs_pooled_auc_mean3=om,obs_per_repeat=per,obs_meanfold_auc=omf,
      p_perm_matched_pooled=p,p_perm_matched_meanfold=pf,
      null_pooled_mean=mean,null_pooled_sd=sdv,null_pooled_se_of_mean=sdv/math.sqrt(NP),
      null_pooled_q95=sorted(pooled)[int(.95*NP)],null_pooled_q05=sorted(pooled)[int(.05*NP)],
      null_meanfold_mean=st.mean(fold),null_meanfold_sd=st.stdev(fold),
      frac_null_pooled_lt_0p5=sum(x<.5 for x in pooled)/NP,
      corr_pooled_vs_meanfold=sum((a-mean)*(b-st.mean(fold)) for a,b in zip(pooled,fold))/((NP-1)*sdv*st.stdev(fold)),
      runtime=time.time()-t0,seeds_cv=SEEDS,perm_seeds='9000+p')
    json.dump(res,open(R+'h2_3mer_final.json','w'),indent=1);print(json.dumps(res,indent=1))
