"""Network vs. event-count comparison; ranks refer to occupied cells only."""
from pathlib import Path
import numpy as np
import pandas as pd
from network import centers
from scipy.stats import rankdata

def compare(px,hubs,out):
    ids, counts=np.unique(px,return_counts=True)
    order=np.lexsort((ids,-counts))
    assert counts[order[11]]>counts[order[12]]
    cells=pd.DataFrame({'pixel_ring_1based':ids,'events':counts,
                        'count_rank':rankdata(-counts,method='min').astype(int)})
    cells=cells.merge(hubs[['hub_rank','pixel_ring_1based']],how='left')
    cells['top12_by_count']=cells.count_rank<=12
    cells['hub_rank']=cells.hub_rank.astype('Int64')
    keep=cells[cells.top12_by_count|cells.hub_rank.notna()].sort_values('count_rank')
    keep.to_csv(out/'count_comparison.csv',index=False)
    print('Overlap with 12 most populous cells:',int((cells.top12_by_count & cells.hub_rank.notna()).sum()))
    assert int(keep.top12_by_count.sum())==12 and len(keep)==15

if __name__=='__main__':
    from run import HERE,CATALOG
    import sys
    d = np.loadtxt(sys.argv[1] if len(sys.argv)>1 else HERE/CATALOG)
    folder=HERE/'counts_check'
    folder.mkdir(exist_ok=True)
    compare(centers(d[:,1],d[:,2]),pd.read_csv(HERE/'results'/'hubs.csv'),folder)
