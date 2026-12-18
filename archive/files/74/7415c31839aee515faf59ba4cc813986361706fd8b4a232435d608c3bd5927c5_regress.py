from pathlib import Path
import os, subprocess, sys
import pandas as pd
D=Path(__file__).resolve().parent
res=[]
for domain,base,folder,scripts,output in [('MAT','onl_100/results.csv','math',['check.py'],'results.csv'),('GR','onl_gr_200/GR200.csv','gr',['compute.py','audit.py'],'GR200.csv'),('QFT','onl_qft_200/QFT200.csv','qft',['calculate.py'],'QFT200.csv')]:
    path=D/'regression'/folder
    with (D/'regression'/f'{folder}.log').open('w') as log:
        for script in scripts: subprocess.run([sys.executable,script],cwd=path,env={**os.environ,'OPENBLAS_NUM_THREADS':'1'},stdout=log,stderr=subprocess.STDOUT,check=True)
    a=pd.read_csv(D/'baseline'/base).fillna(''); b=pd.read_csv(path/output).fillna('')
    for i in range(len(a)):
        equal=all(str(a.iloc[i][c])==str(b.iloc[i][c]) for c in a.columns)
        res.append(dict(domain=domain,no=i+1,regression_status=b.iloc[i].get('sinif',b.iloc[i].get('durum','referans eşleşti')),same_record=equal))
r=pd.DataFrame(res);r.to_csv(D/'regression500.csv',index=False)
inv=pd.read_csv(D/'inventory500.csv').drop(columns=['regression_status','same_record'],errors='ignore').merge(r,on=['domain','no'])
inv.to_csv(D/'inventory500.csv',index=False,encoding='utf-8-sig');print(r.groupby('domain').same_record.agg(['count','sum']))
