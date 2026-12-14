# CORRECTED/extended H3: 10000 permutations, precomputed overlap matrix, high-overlap pair check, near-duplicate-grouped permutation.
import pickle,random,json,statistics as st
d=pickle.load(open('data.pkl','rb'));y=d['y'];S=d['sets'];n=len(y);R='/workspace/results/statistics/'
J=[[0]*n for _ in range(n)]
for i in range(n):
    for j in range(i+1,n): J[i][j]=J[j][i]=len(S[i]&S[j])
pairs=[(i,j) for i in range(n) for j in range(i+1,n)]
ov=[J[i][j] for i,j in pairs]
def stat(lab,excl=None):
    w=b=nw=nb=0
    for (i,j),o in zip(pairs,ov):
        if excl and (i,j) in excl: continue
        if lab[i]==lab[j]: w+=o;nw+=1
        else: b+=o;nb+=1
    return w/nw-b/nb
rng=random.Random(2024);NP=10000
obs=stat(y);null=[stat(rng.sample(y,n)) for _ in range(NP)]
p=(1+sum(abs(x)>=abs(obs) for x in null))/(NP+1)
mu=st.mean(ov);sd=st.pstdev(ov);med=st.median(ov)
top=sorted(zip(ov,pairs),reverse=True)[:10]
z=[(o-mu)/sd for o,_ in top]
# anomaly: pairs > median+ 5*MAD
mad=st.median(abs(o-med) for o in ov)
nout=sum(o>med+5*1.4826*mad for o in ov)
# drop top-10 pairs and re-test
ex={pr for _,pr in top}
obs2=stat(y,ex);null2=[stat(rng.sample(y,n),ex) for _ in range(2000)]
p2=(1+sum(abs(x)>=abs(obs2) for x in null2))/2001
# per-repertoire max overlap, cluster near-duplicates (overlap > med+5MAD): connected components
thr=med+5*1.4826*mad
par=list(range(n))
def f(a):
    while par[a]!=a: par[a]=par[par[a]];a=par[a]
    return a
for o,(i,j) in zip(ov,pairs):
    if o>thr: par[f(i)]=f(j)
ncomp=len({f(i) for i in range(n)})
res=dict(NP=NP,seed=2024,obs_within_minus_between=obs,null_sd=st.pstdev(null),p_perm_two_sided=p,
 overlap_mean=mu,overlap_sd=sd,overlap_median=med,overlap_max=max(ov),top10=[(o,i,j,y[i],y[j],round(zz,2)) for (o,(i,j)),zz in zip(top,z)],
 n_pairs_gt_median_plus_5MAD=nout,n_clusters_at_that_threshold=ncomp,
 excl_top10_obs=obs2,excl_top10_p=p2,min_detectable_abs_diff_95=sorted(abs(x) for x in null)[int(.95*NP)])
json.dump(res,open(R+'h3_overlap_corrected.json','w'),indent=1);print(json.dumps(res,indent=1))
