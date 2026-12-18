from pathlib import Path
import pandas as p,json
D=Path(__file__).parent
new=p.concat([p.read_csv(D/f) for f in ['tests.csv','graph_tests.csv','dynamic_dimension_tests.csv']],ignore_index=True);new.to_csv(D/'all_tests.csv',index=False)
old=p.read_csv(D/'R2_recheck/tests.csv');old['revision']='R2_recheck';new['revision']='R3';p.concat([old,new],ignore_index=True).to_csv(D/'combined_tests.csv',index=False)
inv=p.read_csv(D/'inventory500.csv');extra=p.read_csv(D/'dynamic_dimension_tests.csv').id.tolist();graph=p.read_csv(D/'graph_tests.csv').id.tolist()
for i,row in inv.iterrows():
 key=(row.domain,row.no); ids=[] if p.isna(row.R3_test_ids) else str(row.R3_test_ids).split(';')
 if key in [('MAT',41),('MAT',87),('QFT',194)]: ids+=extra
 if key in [('MAT',41),('MAT',51),('MAT',52),('MAT',55),('MAT',87),('MAT',97),('QFT',11),('QFT',12),('QFT',173),('QFT',174),('QFT',187)]:ids+=graph
 inv.at[i,'R3_test_ids']=';'.join(dict.fromkeys(ids));inv.at[i,'R3_status']='REPRESENTATIVE_TEST' if ids else 'NOT_TESTED_R3'
inv['R2_or_R3_status']=['REPRESENTATIVE_TEST' if a=='REPRESENTATIVE_TEST' or b=='REPRESENTATIVE_TEST' else 'NOT_TESTED' for a,b in zip(inv.R2_status,inv.R3_status)]
reg=p.read_csv(D/'legacy_recheck/regression500.csv');inv=inv.drop(columns=['same_record','regression_status'],errors='ignore').merge(reg,on=['domain','no'],validate='one_to_one');inv.to_csv(D/'inventory500.csv',index=False,encoding='utf-8-sig')
s={'R3_new':len(new),'R3_passed':int(new.passed.sum()),'R2_recheck':len(old),'R2_passed':int(old.passed.sum()),'combined':len(old)+len(new),'combined_passed':int(old.passed.sum()+new.passed.sum()),'legacy_records':len(reg),'legacy_matching':int(reg.same_record.sum()),'R3_families':new.groupby('family').passed.agg(['count','sum']).to_dict('index'),'R3_coverage':inv.groupby(['domain','R3_status']).size().unstack(fill_value=0).to_dict('index'),'cumulative_coverage':inv.groupby(['domain','R2_or_R3_status']).size().unstack(fill_value=0).to_dict('index')};(D/'summary_all.json').write_text(json.dumps(s,indent=2));print(json.dumps(s,indent=2))
