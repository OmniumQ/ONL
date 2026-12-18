from run import *
from sklearn.tree import DecisionTreeClassifier,export_text
profiles=['uniform','grouped','focused','alternating','mixed','uncorrelated'];train=[];test=[];rows=[];features=[f'f{i}' for i in range(6)]
for pr in profiles:
 for seed in range(4):train+=sim(pr,seed,'adaptive')[2]
a=pd.DataFrame(train);a.to_csv(D/'pattern_train.csv',index=False);tree=DecisionTreeClassifier(max_depth=4,min_samples_leaf=20,random_state=123).fit(a[features].values,a['mode']);(D/'pattern_tree.txt').write_text(export_text(tree,feature_names=features))
for pr in profiles:
 for seed in range(100,104):
  for st in ['adaptive','pattern']:
   r,p,e=sim(pr,seed,st,pattern=tree);rows.append(dict(**r,candidates=sum(x['candidates'] for x in e)));test+=e
b=pd.DataFrame(test);b.to_csv(D/'pattern_test_events.csv',index=False);pd.DataFrame(rows).to_csv(D/'pattern_test.csv',index=False);v=b[b.strategy=='adaptive'];print('heldout classifier agreement (full-policy states)',np.mean(tree.predict(v[features].values)==v['mode']));print(pd.DataFrame(rows).groupby(['profile','strategy'])[['Fe','candidates','switches']].mean());print((D/'pattern_tree.txt').read_text())
