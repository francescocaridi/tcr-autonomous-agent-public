import gzip,csv,pickle,collections
D='/workspace/data/experiment_0_2_input/'
meta=list(csv.DictReader(gzip.open(D+'metadata.csv.gz','rt')))
ids=[m['repertoire_id'] for m in meta]; y=[m['label_positive']=='True' for m in meta]
vocab={};sets=[];stats=[]
for m in meta:
    seqs=[l.rstrip('\n') for l in gzip.open(D+m['filename'],'rt')][1:]
    u=set(seqs); s=set()
    for q in u: s.add(vocab.setdefault(q,len(vocab)))
    sets.append(frozenset(s))
    L=[len(q) for q in seqs]
    stats.append(dict(n=len(seqs),uniq=len(u),meanlen=sum(L)/len(L),lc=collections.Counter(L),
      cassq=sum(q.startswith('CASS') for q in seqs)/len(seqs)))
inv=[None]*len(vocab)
for k,v in vocab.items(): inv[v]=k
pickle.dump(dict(ids=ids,y=y,sets=sets,stats=stats,inv=inv),open('/workspace/work/statistics/data.pkl','wb'))
cnt=collections.Counter(i for s in sets for i in s)
print(len(vocab),sorted(collections.Counter(min(c,10) for c in cnt.values()).items()))
