"""D13 design aid: summarise the saved D11 planted (A*02:01-anchored, T1D-margin) runs by omega for every score key.
Reads only d11_out/planted_A0201.jsonl (planted pseudo-labels; no real-T1D readout). Read-only."""
import json, numpy as np
recs = [json.loads(l) for l in open('/workspace/work/statistics/d11_out/planted_A0201.jsonl') if l.strip()]
nul = [json.loads(l) for l in open('/workspace/work/statistics/d05_out/null_within.jsonl') if l.strip()]
print('n planted', len(recs), 'n null', len(nul))
print('null record keys', list(nul[0].keys()))
print('null metrics keys sample', list(nul[0]['metrics'].keys())[:20])
k0 = list(nul[0]['metrics'].keys())[0]
print('null metric fields', nul[0]['metrics'][k0] if not isinstance(nul[0]['metrics'][k0], dict) else list(nul[0]['metrics'][k0].keys()))
keys = sorted(recs[0]['metrics'].keys())
for key in keys:
    nv = []
    for r in nul:
        m = r['metrics'].get(key)
        if isinstance(m, dict):
            nv.append(m.get('sauc_all', np.nan))
    nv = np.array(nv, float)
    line = key + ' null %.3f(%.3f) q95 %.3f |' % (np.nanmean(nv), np.nanstd(nv), np.nanquantile(nv, .95)) if nv.size else key + ' |'
    for om in ['1.0', '2.0', '4.0', '8.0', 'inf']:
        v = np.array([r['metrics'][key]['sauc_all'] for r in recs if r['omega'] == om])
        pw = np.mean(v > np.nanquantile(nv, .95)) if nv.size else np.nan
        line += ' w%s %.3f(%.3f) pw%.2f' % (om, v.mean(), v.std(), pw)
    print(line)
for om in ['1.0', '2.0', '4.0', '8.0', 'inf']:
    rr = [r for r in recs if r['omega'] == om]
    print(om, 'sec', np.mean([r['sec'] for r in rr]), 'mh', np.median([r['mh']['mh_or'] for r in rr]),
          'cf', np.mean([r['mh']['carrier_frac_pos'] for r in rr]), np.mean([r['mh']['carrier_frac_neg'] for r in rr]))
print('example C|0.0001|oe by j at w=2:', [round(r['metrics']['C|0.0001|oe']['sauc_all'], 3) for r in recs if r['omega'] == '2.0'])
