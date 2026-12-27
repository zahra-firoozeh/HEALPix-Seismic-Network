"""Reconstruct cumulative PageRank, matched endpoints and exact paired label tests."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix
from itertools import product
import sys
DAY = 86400.
ORIGIN = pd.Timestamp('2004-11-01')
THRESHOLDS = (6.0,6.1,6.5)
def ring_vectors(n=16):
    """Cartesian unit vectors for the HEALPix RING centers, in index order."""
    rows=[]
    for r in range(1,4*n):
        if r<n: z,k,offset=1-r*r/(3*n*n),4*r,.5
        elif r<=3*n: z,k,offset=(2*n-r)*2/(3*n),4*n,.5 if (r+n)%2==0 else 0
        else:
            s=4*n-r
            z,k,offset=-1+s*s/(3*n*n),4*s,.5
        a=np.arcsin(z)
        b=(np.arange(k)+offset)*2*np.pi/k
        rows.extend(zip(np.full(k,a),b))
    def xyz(a,b):
        return np.column_stack([np.cos(a)*np.cos(b),np.cos(a)*np.sin(b),np.sin(a)])
    return xyz(*np.array(rows).T)

def centers(lat,lon,n=16):
    """Assign the closest RING center, not the containing polygon. One-based."""
    a,b=np.deg2rad(lat),np.deg2rad(lon)
    v=np.column_stack([np.cos(a)*np.cos(b),np.cos(a)*np.sin(b),np.sin(a)])
    return cKDTree(ring_vectors(n)).query(v)[1]+1

def schedule(d,px,hubs):
    t=d[:,0]
    rows=[]
    for h in hubs.itertuples():
        target = (pd.Timestamp(h.target_UTC)-ORIGIN).total_seconds()
        i=int(np.argmin(abs(t-target)))
        p=h.pixel_ring_1based
        assert abs(t[i]-target)<.01 and px[i]==p and abs(d[i,4]-h.target_Mw)<.0001
        assert (px==p).sum()==h.event_count and d[px==p,4].max()==d[i,4]
        for q in THRESHOLDS:
            large=t[(px==p)&(d[:,4]>q)]
            clear=np.searchsorted(large,t-90*DAY,'left')==np.searchsorted(large,t+90*DAY,'right')
            ok=np.flatnonzero(clear & (t<=target-90*DAY) & (t>=90*DAY))
            k=ok[np.argmin(np.abs(t[ok]-(target-180*DAY)))]
            rows.append(dict(hub=h.hub_rank,pixel=p,threshold=q,target=i,control=k,
                       lag=(target-t[k])/DAY, target_utc=h.target_UTC,
                       control_utc=str(ORIGIN+pd.to_timedelta(round(t[k]*10)*100,unit='ms'))))
    return pd.DataFrame(rows)

def visibility(t,m,c,K):
    """Earliest event index when each distinct cell pair is linked.
    For a fixed left endpoint, each strict record slope creates a visibility edge.
    The first possible activation of a cell pair cannot depend on later events.
    """
    t=t.copy()
    for i in range(1,len(t)):
        if t[i]<=t[i-1]: t[i]=t[i-1]+0.001
    born=np.full((K,K),len(t),np.int32)
    for i in range(len(t)-1):
        slopes=(m[i+1:]-m[i])/(t[i+1:]-t[i])
        j=np.r_[i+1, np.flatnonzero(slopes[1:]>np.maximum.accumulate(slopes[:-1]))+i+2]
        np.minimum.at(born[c[i]],c[j],j)
    born=np.minimum(born,born.T)
    left,right=np.where(np.triu(born<len(t),k=1))
    first=born[left,right]
    s=first.argsort(kind='stable')
    return first[s],left[s],right[s]

def solve(a,init):
    n=a.shape[0]
    mult=.85/np.asarray(a.sum(axis=1)).ravel()
    x=init
    for _ in range(300):
        y=a@(x*mult)+.15/n
        if np.abs(y-x).sum() < 1.e-13: return y
        x=y
    raise RuntimeError("no convergence")

def build(t,px,mag):
    ids,first,c=np.unique(px,return_index=True,return_inverse=True)
    order=np.argsort(first)
    ids=ids[order]
    c=np.argsort(order)[c]
    first=np.sort(first)
    born,u,v=visibility(t,mag,c,len(ids))
    print("cells & edges:",len(ids),len(u),flush=True)
    return ids, first, born, u, v

def snapshots(t,graph,hubids,requested):
    ids, first, born, u, v=graph
    prev=-1
    x=np.array([])
    prs=np.full((len(t),len(hubids)),np.nan)
    active=first.searchsorted(np.arange(len(t)),side='right')
    nodes=np.array([np.flatnonzero(ids==j)[0] for j in hubids])
    for j in np.flatnonzero(requested):
        size=active[j]
        if size<=max(nodes):
            raise ValueError('Selected cell unoccupied at requested snapshot')
        edges=born.searchsorted(j,side="right")
        if edges!=prev or size!=len(x):
            r=np.r_[u[:edges],v[:edges]]
            a=csr_matrix((np.ones(2*edges),(r,np.r_[v[:edges],u[:edges]])),shape=(size,size))
            start=x if len(x)==size else np.ones(size)/size
            x=solve(a,start)
            prev=edges
        prs[j]=x[nodes]
    print('final PageRank:',prs[-1],flush=True)
    return prs,active


from scipy.sparse.csgraph import shortest_path
from scipy.stats import rankdata

def rank_hubs(graph, px, t, mag, out):
    """Undirected, unweighted graph. Accumulate shortest-path dependencies by layer."""
    ids, _, _, u, v = graph
    n = len(ids)
    i, j = np.r_[u,v], np.r_[v,u]
    a = csr_matrix((np.ones(len(i)), (i,j)),shape=(n,n))
    distance = shortest_path(a,method='D',directed=False,unweighted=True)
    assert np.isfinite(distance).all()
    degree = np.bincount(i,minlength=n)
    closeness = (n-1)/distance.sum(axis=1)
    betw = np.zeros(n)
    for s, d in enumerate(distance.astype(int)):
        forward = d[i]+1==d[j]
        b, c = i[forward], j[forward]
        levels = []
        sigma = np.zeros(n)
        sigma[s] = 1
        for ell in range(1,d.max()+1):
            take = d[c]==ell
            x, y = b[take], c[take]
            levels.append((x,y))
            sigma += np.bincount(y,weights=sigma[x],minlength=n)
        dep = np.zeros(n)
        for x,y in reversed(levels):
            w = sigma[x]*(1+dep[y])/sigma[y]
            dep += np.bincount(x,weights=w,minlength=n)
        dep[s] = 0
        betw += dep/2
    pr = solve(a,np.ones(n)/n)
    metrics = np.array([degree,pr,closeness,betw])
    ranks = np.array([rankdata(-z,method='average') for z in metrics])
    avg = ranks.mean(axis=0)
    idx, checks = select_hubs(ids, ranks)
    checks.to_csv(out/'eligibility.csv',index=False)
    np.testing.assert_array_equal(checks.eligible,[91,221,378])
    if not checks.same_order.all():
        raise ValueError('Principal hub order changed under alternative eligibility rules')
    stats = pd.DataFrame(dict(pixel_ring_1based=ids,degree=degree,pagerank=pr,
                              closeness=closeness,betweenness=betw,mean_rank=avg))
    stats['events']=np.bincount(px)[ids]
    stats['max_Mw']=[mag[px==i].max() for i in ids]
    stats.to_csv(out/'cell_metrics.csv', index=False)
    corr=stats[['degree','pagerank','closeness','betweenness','events','max_Mw']].corr(method='spearman')
    corr.to_csv(out/'spearman.csv')
    np.testing.assert_array_equal(corr.loc['pagerank',['events','max_Mw']].round(3),[.975,.853])
    # Each edge is counted once. Do not turn the angle into a visibility filter.
    unit=ring_vectors(16)[ids-1]
    between=np.einsum('ij,ij->i',unit[u],unit[v])
    remote=int((between < -1e-10).sum())
    assert (remote,len(u))==(23992,49522)
    pd.DataFrame([dict(edges=len(u),angle_gt90=remote,percent_gt90=100*remote/len(u))]).to_csv(
        out/'linked_cells.csv',index=False)
    print(checks[['percent','max_rank','eligible','same_order']].to_string(index=False),flush=True)
    print('Edges between centers over 90 degrees apart:',remote,'of',len(u),flush=True)
    hubs = []
    for r, k in enumerate(idx,1):
        inside=np.flatnonzero(px==ids[k])
        target=inside[mag[inside].argmax()]
        hubs.append(dict(hub_rank=r,pixel_ring_1based=ids[k],degree=degree[k],
                         pagerank=pr[k],closeness=closeness[k],betweenness=betw[k],
                         mean_rank=avg[k],event_count=len(inside),
                         target_UTC=(ORIGIN+pd.to_timedelta(round(t[target]*10)*100,unit='ms')).isoformat(),
                         target_Mw=mag[target]))
    frame = pd.DataFrame(hubs)
    frame.to_csv(out/'hubs.csv',index=False)
    return frame


def select_hubs(ids, ranks):
    '''Top 10% on every metric. The 25% and 40% cutoffs are sensitivity tests.'''
    order = np.lexsort((ids, ranks.mean(axis=0)))
    selected = None
    rows = []
    for percent in (10, 25, 40):
        limit = (len(ids)*percent)//100
        allowed = np.all(ranks <= limit, axis=0)
        choice = order[allowed[order]][:12]
        if len(choice) != 12:
            raise ValueError('Fewer than 12 cells are eligible')
        if selected is None:
            selected = choice.copy()
        rows.append(dict(percent=percent, max_rank=limit, eligible=int(allowed.sum()),
                         same_order=np.array_equal(selected,choice),
                         ordered_ids=';'.join(str(k) for k in ids[choice])))
    return selected, pd.DataFrame(rows)
