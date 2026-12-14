import os; os.chdir("/workspace/work/statistics")
# CORRECTED H1: matched statistic (3-repeat mean AUC per permutation, same CV seeds 11-13), + power spike-in, + per-fold min p, vocab freq.
import sys,random,json,time,collections,statistics as st
import os,pickle
class Pool:
    def __init__(s,n): s.n=n
    def __enter__(s): return s
    def __exit__(s,*a): pass
    def map(s,f,items,chunksize=1):
        items=list(items);d=os.environ.get('TMPDIR','/tmp');pids=[]
        for w in range(s.n):
            pid=os.fork()
            if pid==0:
                out=[f(x) for x in items[w::s.n]]
                pickle.dump(out,open(f'{d}/w{os.getpid()}.pkl','wb'));os._exit(0)
            pids.append(pid)
        res=[None]*len(items)
        for w,pid in enumerate(pids):
            os.waitpid(pid,0);o=pickle.load(open(f'{d}/w{pid}.pkl','rb'));os.remove(f'{d}/w{pid}.pkl')
            for k,v in enumerate(o): res[w+k*s.n]=v
        return res
import s3_h1 as s
R='/workspace/results/statistics/';KS=s.KS;SEEDS=(11,12,13)
def stat(lab,detail=False):
    rs=[s.cv(lab,sd,detail) for sd in SEEDS]
    return {K:sum(r[0][K] for r in rs)/3 for K in KS},rs
def nullw(p):
    yl=random.Random(1000+p).sample(s.y,s.n)  # perm p independent of obs
    m,rs=stat(yl,True)
    return m,min(min(a,b) for r in rs for a,b in r[1])
NM=len(s.M)
def spike(args):
    nsp,q,rep=args;r=random.Random(5000+rep*131+nsp*7+int(q*1000))
    pos=[i for i in range(s.n) if s.y[i]]
    del s.M[NM:]
    for _ in range(nsp):
        s.M.append(sum(1<<i for i in pos if r.random()<q))
    m,_=stat(s.y);del s.M[NM:];return args,m
if __name__=='__main__':
    NP=int(sys.argv[1]);NR=int(sys.argv[2]);t=time.time()
    om,ors=stat(s.y,True)
    per=[{K:r[0][K] for K in KS} for r in ors]
    minp=[[list(f) for f in r[1]] for r in ors]
    with Pool(int(8)) as P:
        nl=P.map(nullw,range(NP),chunksize=10);print('null done',time.time()-t,flush=True)
        cfg=[(ns,q,rep) for ns in (10,50) for q in (0.05,0.1,0.2,0.4) for rep in range(NR)]
        sp=P.map(spike,cfg,chunksize=4)
    null=[a for a,_ in nl];nminp=[b for _,b in nl]
    p={K:(1+sum(x[K]>=om[K] for x in null))/(NP+1) for K in KS}
    order=sorted(KS,key=lambda K:p[K]);holm={}
    run=0
    for i,K in enumerate(order):
        run=max(run,min(1,(3-i)*p[K]));holm[K]=run
    nsd={K:st.pstdev(x[K] for x in null) for K in KS}
    q95={K:sorted(x[K] for x in null)[int(.95*NP)] for K in KS}
    q99b={K:sorted(x[K] for x in null)[int((1-.05/3)*NP)] for K in KS}
    pw={}
    for (ns,q,rep),m in sp:
        pw.setdefault(f'nspike={ns},prev_pos={q}',[]).append(m)
    power={k:dict(mean_auc_K10=st.mean(m[10] for m in v),mean_auc_K50=st.mean(m[50] for m in v),
       power_K10_a05=sum(m[10]>q95[10] for m in v)/len(v),
       power_K10_bonf=sum(m[10]>q99b[10] for m in v)/len(v),n_rep=len(v)) for k,v in pw.items()}
    # min p per fold observed vs null (min over 15 folds)
    omin=min(min(f) for r in minp for f in r)
    res=dict(NP=NP,spike_reps=NR,obs_mean=om,obs_per_repeat=per,obs_per_repeat_sd={K:st.stdev(x[K] for x in per) for K in KS},
      obs_per_repeat_range={K:[min(x[K] for x in per),max(x[K] for x in per)] for K in KS},
      p_perm_matched=p,holm_adj_p=holm,primary_K10_p=p[10],null_mean={K:st.mean(x[K] for x in null) for K in KS},null_sd=nsd,
      null_q95=q95,null_q_bonf=q99b,
      min_detectable_auc_null_based={K:q95[K] for K in KS},
      perfold_min_p_up_dn_obs_per_repeat=minp,
      min_p_over_all_folds_obs=omin,null_min_p_over_folds_quantiles={q:sorted(nminp)[int(q*NP)] for q in (.05,.25,.5,.75,.95)},
      frac_null_with_minp_le_obs=sum(x<=omin for x in nminp)/NP,power=power,runtime=time.time()-t)
    json.dump(res,open(R+(sys.argv[3] if len(sys.argv)>3 else 'h1_matched_corrected_final.json'),'w'),indent=1);print(json.dumps(res,indent=1))
