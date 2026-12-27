"""Repeat the temporal comparisons from the supplied relative PageRank series."""
from pathlib import Path
import pandas as pd
import numpy as np
from analysis import paired, segment_audit, extra_checks
from network import DAY, THRESHOLDS
from reporting import summary_network, summary_tests

HERE = Path(__file__).resolve().parent

def check(src, out):
    src, out = Path(src), Path(out)
    out.mkdir(exist_ok=True,parents=True)
    df=pd.read_csv(src/'relative_pr.csv.gz',float_precision='round_trip')
    assert set(df.columns)=={'window','hub','offset_sec','N','pr'}
    w=pd.read_csv(src/'window_keys.csv')
    assert len(w)==36 and set(w.threshold)==set(THRESHOLDS)
    assert w.groupby('hub').target.nunique().eq(1).all()
    for q,changed in [(6.0,[7]),(6.5,[8,11])]:
        wide=w.pivot(index='hub',columns='threshold',values='control')
        assert wide.index[wide[q]!=wide[6.1]].tolist()==changed
    data={}
    for (hub, label), x in df.groupby(['hub','window']):
        dt=x.offset_sec.to_numpy()
        assert (dt>=-90*DAY).all() and (dt<0).all() and (np.diff(dt)>=0).all()
        assert np.isfinite(x.to_numpy()).all() and x.pr.between(0,1).all()
        data[hub,label]=(dt,x.pr.to_numpy(),x.N.to_numpy())
    assert len(data)==27 and set(data)=={(r.hub, k) for r in w.itertuples() for k in (r.target,r.control)}
    paired(data,None,None,w,out)
    segment_audit(data,None,None,w,out)
    extra_checks(data,None,None,w,out)
    summary_tests(out)
    for name in ['sensitivity','table_s3']:
        a=pd.read_csv(out/(name+'.csv'))
        b=pd.read_csv(src/(name+'.csv'))
        pd.testing.assert_frame_equal(a,b,check_exact=False,atol=1.e-8,rtol=1.e-10)
    print("All quick checks passed. Graph construction and control selection require the full catalog.")


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Run without -O to keep checks enabled.')
    check(HERE,HERE/'quick_results')
