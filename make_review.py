"""Export only the relative windows required for the Python quick verification."""
from pathlib import Path
import numpy as np
import pandas as pd
from network import DAY, ORIGIN


def export(src, dest):
    src, dest = Path(src), Path(dest)
    w = pd.read_csv(src/'controls.csv')
    traces = pd.read_csv(src/'traces.csv.gz',float_precision='round_trip')
    series, pairs = [], []
    labels={}
    for r in w.sort_values(['hub','threshold']).itertuples():
        row=dict(hub=r.hub,threshold=r.threshold)
        for col in ('target','control'):
            idx = getattr(r,col+'_index0')
            key=(r.hub,idx)
            if key not in labels:
                labels[key]=len(labels)+1
                end=round((pd.Timestamp(getattr(r,col+'_utc'))-ORIGIN).total_seconds(),1)
                a=traces[(traces.seconds>=end-90*DAY)&(traces.index0<idx)]
                np.testing.assert_array_equal(a.index0.to_numpy(),np.arange(idx-len(a),idx))
                series.append(pd.DataFrame(dict(hub=r.hub,window=labels[key],
                    offset_sec=a.seconds-end,N=a.N,pr=a[f'H{r.hub}'])))
            row[col]=labels[key]
        pairs.append(row)
    dest.mkdir(exist_ok=True,parents=True)
    pd.DataFrame(pairs).to_csv(dest/'window_keys.csv',index=False)
    pd.concat(series,ignore_index=True).to_csv(dest/'relative_pr.csv.gz',index=False,
               compression={'method':'gzip','mtime':0})


if __name__=='__main__':
    import sys
    if len(sys.argv)!=3: raise SystemExit('Usage: python make_review.py rerun export_dir')
    export(*sys.argv[1:])
