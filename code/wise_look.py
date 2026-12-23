import pandas as pd,numpy as np
W=pd.read_csv('CEN_wise.csv').sort_values('mjd'); print(W.columns.tolist())
pd.set_option('display.width',250)
q=W[W.mjd.between(58490,58530)]; print(q.to_string())
w=W[(W.mjd-58510.9).abs()>3]; print('all others: W1 scatter',w.w1mpro.std(),'W2',w.w2mpro.std(),'n',len(w)); print(w[(w.w1mpro-w.w1mpro.median()).abs()>.1].to_string())
g=W.groupby((W.mjd.diff()>3).cumsum()).agg(t=('mjd','median'),n=('mjd','size'),w1=('w1mpro','median'),s1=('w1mpro','std'),w2=('w2mpro','median'),s2=('w2mpro','std')); g['w1']-=W.w1mpro.median(); g['w2']-=W.w2mpro.median(); print(g.round(3).to_string())
