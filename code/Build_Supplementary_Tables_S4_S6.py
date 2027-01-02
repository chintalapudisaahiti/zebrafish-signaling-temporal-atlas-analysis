"""Build Tables S4-S6 for the manuscript.

S4  KEGG pathway-instance pairs: map, kinase families, shortest path length,
    testable contexts, and screen-positive contexts by sign.
S5  Literature results per pair, after the 2027-01 quote-level audit.
S6  The audit itself: per pair, the verdict and the PMIDs retained and discarded.
"""
import csv, collections, sys, pathlib
REPO=pathlib.Path(sys.argv[1]); OUT=pathlib.Path(sys.argv[2]); OUT.mkdir(parents=True, exist_ok=True)
LIT=pathlib.Path(sys.argv[3]) if len(sys.argv)>3 else REPO/'data'

# ---- S4 ----
rows=list(csv.DictReader(open(REPO/'data/rtk_nrtk_kegg_flow_pairs_causal_strength/kegg_flow_pairs_causal_strength.csv')))
inst=collections.defaultdict(lambda: {'tested':0,'pos':0,'neg':0,'len':[]})
for r in rows:
    k=(r['pathway_id'],r['pathway_title'],r['rtk_family'],r['nrtk_family'],r['receptor'],r['target'])
    d=inst[k]; d['tested']+=1; d['len'].append(int(r['path_length']))
    try: p=float(r['decision_p_value'])
    except ValueError: p=1.0
    if p<0.05:
        if r['relation']=='P': d['pos']+=1
        elif r['relation']=='N': d['neg']+=1
with open(OUT/'Table_S4_KEGG_positive_controls.csv','w',newline='') as fh:
    w=csv.writer(fh); w.writerow(['pathway_id','pathway_title','rtk_family','nrtk_family','receptor','target',
                                  'shortest_path_length','testable_contexts','screen_positive_P','screen_positive_N'])
    for k,d in sorted(inst.items()):
        w.writerow([*k,min(d['len']),d['tested'],d['pos'],d['neg']])
print('S4 pathway-instance pairs:', len(inst))

# ---- S5 ----
res=list(csv.DictReader(open(LIT/'literature_results.csv')))
with open(OUT/'Table_S5_literature_results.csv','w',newline='') as fh:
    w=csv.DictWriter(fh,fieldnames=list(res[0].keys())); w.writeheader(); w.writerows(res)
c=collections.Counter(r['novelty'] for r in res)
print('S5 pairs:', len(res), dict(c))

# ---- S6 ----
import shutil
shutil.copyfile(sys.argv[4], OUT/'Table_S6_literature_audit.csv')
print('S6 rows:', sum(1 for _ in open(OUT/'Table_S6_literature_audit.csv'))-1)
