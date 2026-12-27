"""Whole-window tests and separate audit of descriptive R1 fits."""
from pathlib import Path
from itertools import product
import numpy as np
import pandas as pd
from network import DAY, THRESHOLDS
HERE = Path(__file__).resolve().parent

def window(t, pr, N, i, hub, days):
    """Cumulative snapshots at all global events in [endpoint - days, endpoint)."""
    if isinstance(t, dict):
        # Quick run uses relative times & derived outputs for this hub only.
        dt, y, n = t[(hub, i)]
        keep = dt >= -days * DAY
        x = dt[keep]/DAY + days + .5
        assert len(x)>1 and np.all(y[keep]>0) and np.all(n[keep]>0)
        return x, np.log10(y[keep]), np.log10(n[keep]*y[keep])
    sl = slice(t.searchsorted(t[i] - days*DAY, side='left'), i)
    x = (t[sl]-t[i])/DAY + days + .5  # day coordinate in Table 6
    y = pr[sl, hub-1]
    assert len(x)>1 and np.all(np.isfinite(y)) and np.all(y>0)
    return x, np.log10(y), np.log10(N[sl]*y)

def beta(x,y):
    b = x-x.mean()
    return (b@(y-y.mean()))/(b@b)*1e5

def paired(t,pr,N,windows,out):
    summary, pairs = [], []
    for q in THRESHOLDS:
        block = windows[windows.threshold==q].sort_values('hub')
        for days in (30,90):
            for r in block.itertuples():
                xt,yt,zt = window(t,pr,N,r.target,r.hub,days)
                xc,yc,zc = window(t,pr,N,r.control,r.hub,days)
                for name,yt0,yc0 in [('raw',yt,yc),('scaled',zt,zc)]:
                    a,b = beta(xt,yt0), beta(xc,yc0)
                    pairs.append(dict(threshold=q,days=days,hub=r.hub,metric=name,
                                      n_target=len(xt),n_control=len(xc),target=a,control=b,
                                      paired_difference=a-b))
    frame = pd.DataFrame(pairs)
    frame.to_csv(out/'paired_slopes.csv',index=False)
    for (q,days,name),g in frame.groupby(['threshold','days','metric'],sort=False):
        delta = g.paired_difference.to_numpy()
        assert len(delta)==g.hub.nunique()==12
        flips = np.array(list(product((-1,1),repeat=len(delta))))
        observed = abs(delta.mean())
        null = abs((flips*delta).mean(axis=1))
        count = np.count_nonzero(null >= observed-1.e-12)
        summary.append(dict(threshold=q,days=days,metric=name,
                            target_median=g.target.median(),control_median=g.control.median(),
                            negative_target=(g.target<0).sum(),negative_control=(g.control<0).sum(),
                            mean_difference=delta.mean(),extreme=count,permutations=len(null),
                            p=count/len(null)))
    result = pd.DataFrame(summary)
    result.to_csv(out/'sensitivity.csv',index=False)
    ref = pd.read_csv(HERE/'test_R1.csv')
    primary = result[result.threshold==6.1].reset_index(drop=True)
    for key,digits in [('target_median',2),('control_median',2),('p',3)]:
        np.testing.assert_array_equal(primary[key].round(digits),ref[key])
    print(result.round(5).to_string(index=False),flush=True)

def hac(x,y):
    """Intercept and slope. Bartlett HAC for slope; no small-sample multiplier."""
    b = x-x.mean()
    slope = (b@(y-y.mean()))/(b@b)
    u = b*(y-y.mean()-b*slope)
    L = max(1,min(10,int(len(x)**.25)))
    meat = u@u + 2*sum((1-h/(L+1))*(u[h:]@u[:-h]) for h in range(1,L+1))
    return slope*1.e5, np.sqrt(meat)/(b@b)*1.e5, L

def candidates(y):
    step = np.diff(y)
    mad = np.median(np.abs(step-np.median(step)))
    threshold = max(.28*np.ptp(np.percentile(y,[5,95])),20*1.4826*mad,1.e-8)
    jump = np.flatnonzero(np.abs(step)>threshold)+1
    clusters = np.split(jump,np.flatnonzero(np.diff(jump)>5)+1) if len(jump) else []
    kept = [int(g[np.argmax(np.abs(step[g-1]))]) for g in clusters]
    return threshold,jump,kept

def segment_audit(t,pr,N,windows,out):
    # start0,n reconstruct the displayed fits, not the original visual decisions.
    ref = pd.read_csv(HERE/'intervals_R1.csv')
    fits, gaps, breaks, panels = [], [], [], []
    for days in (30,90):
        for r in windows[windows.threshold==6.1].itertuples():
            hub = r.hub
            x,y,z = window(t,pr,N,r.target,hub,days)
            cut,jump,kept = candidates(y)
            listed = ref[(ref.days==days)&(ref.hub==hub)]
            used = np.zeros(len(x),bool)
            for w in listed.itertuples():
                a,b = w.start0,w.start0+w.n
                assert not used[a:b].any() and b<=len(x)
                used[a:b]=True
                slope,se,lag = hac(x[a:b],y[a:b])
                for calc,reported in [(x[a],w.start_day),(x[b-1],w.end_day),
                                      (slope,w.slope),(se,w.se)]:
                    assert round(float(calc),2)==reported,(days,hub,w.fit,calc,reported)
                fits.append(dict(days=days,hub=hub,fit=w.fit,start0=a,stop0=b,n=w.n,
                                 start_day=x[a],end_day=x[b-1],slope=slope,se=se,lag=lag,
                                 scaled_slope=beta(x[a:b],z[a:b]),minima_met=(
                                     w.n>=10 and x[b-1]-x[a]>=.5)))
            limits = sorted({0,len(x)}|set(listed.start0)|set(listed.start0+listed.n))
            for a,b in zip(limits,limits[1:]):
                if not used[a:b].any():
                    gaps.append(dict(days=days,hub=hub,start0=a,stop0=b,n=b-a,
                        start_day=x[a],end_day=x[b-1],span_days=x[b-1]-x[a],
                        minima_met=(b-a>=10 and x[b-1]-x[a]>=.5),
                        diagnostic_slope=beta(x[a:b],y[a:b]) if b-a>1 else np.nan))
            for k in sorted(set(jump)|set(limits[1:-1])):
                breaks.append(dict(days=days,hub=hub,split0=k,day=x[k],jump=y[k]-y[k-1],
                        threshold=cut,exceeds=bool(k in jump),cluster_winner=k in kept,
                        displayed_boundary=k in limits[1:-1]))
            panels.append(dict(days=days,hub=hub,n=len(x),threshold=cut,
                               raw_candidates=len(jump),grouped_candidates=len(kept),
                               listed_fits=len(listed),not_listed=int((~used).sum())))
    assert len(fits)==len(ref)==67
    for name,records in [('fits',fits),('unlisted',gaps),('breaks',breaks),('panels',panels)]:
        pd.DataFrame(records).to_csv(out/(name+'.csv'),index=False)
    print("Gaps in displayed R1 fits (not used by the paired test):")
    print(pd.DataFrame(gaps).to_string(index=False))


def extra_checks(t,pr,N,windows,out):
    """Alternative descriptive fits. Never alter R1, endpoints or paired tests."""
    alt, details = [], []
    for days in (30,90):
        for r in windows[windows.threshold==6.1].itertuples():
            x,y,z = window(t,pr,N,r.target,r.hub,days)
            cut,jump,kept = candidates(y)
            boundaries = [0]+kept+[len(x)]
            for a,b in zip(boundaries,boundaries[1:]):
                valid = b-a>=10 and x[b-1]-x[a]>=.5
                alt.append(dict(days=days,hub=r.hub,start0=a,stop0=b,n=b-a,
                        start_day=x[a],end_day=x[b-1],included=valid,
                        slope=hac(x[a:b],y[a:b])[0] if valid else np.nan))
            if r.hub==9 and days==90:
                assert kept[0]==36
                for name, end in [('boundary_inferred_from_R1',36),('last_observation_removed',35)]:
                    a,b,L = hac(x[:end],y[:end])
                    details.append(dict(diagnostic=name,n=end,start_day=x[0],end_day=x[end-1],
                        slope=a,hac_se=b,lag=L,added_to_R1=False))
    pd.DataFrame(alt).to_csv(out/'automatic_only.csv',index=False)
    pd.DataFrame(details).to_csv(out/'H9_diagnostic.csv',index=False)
