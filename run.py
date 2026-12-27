"""Run from the processed study catalog; see README.md for assumptions and input schema."""
from pathlib import Path
import sys
import hashlib
import pandas as pd
import numpy as np
from network import centers, build, snapshots, rank_hubs, schedule, DAY, THRESHOLDS


HERE = Path(__file__).resolve().parent
CATALOG = 'GCMT_2004-11-01_2024-02-09_final.dat'
EXPECTED = 'fa79d76d5a5b03d934a9bd7b61a8b02e2d27a33f8980ff84680fd0791cf40ab3'

def run(source, out):
    if source.is_dir():
        source = source / CATALOG
    if not source.is_file():
        raise FileNotFoundError(f"Supply the exact processed study catalog: {source}")
    if out.resolve()==HERE or out.resolve()==source.parent.resolve():
        raise ValueError('Choose a separate output directory, not the code or input folder.')
    out.mkdir(exist_ok=True, parents=True)
    checksum = hashlib.sha256(source.read_bytes()).hexdigest()
    d = np.loadtxt(source, dtype=float, ndmin=2)
    d = d[np.argsort(d[:,0], kind='stable')]
    if (checksum!=EXPECTED and (d.shape!=(43023,5) or
            not np.array_equal(d, np.loadtxt(source, dtype=float, ndmin=2)))):
        raise ValueError("This audit expects the sorted 43,023-row study file.")
    if checksum!=EXPECTED:
        print("Different file hash. Checking numeric results; inspect input provenance.")
    assert d.shape==(43023,5) and np.isfinite(d).all()
    t, lat, lon, _, mag = d.T
    px = centers(lat,lon)
    graph = build(t,px,mag)
    assert (len(graph[0]),len(graph[2]))==(1008,49522)
    hubs = rank_hubs(graph,px,t,mag,out)
    ref = pd.read_csv(HERE/'hubs_R1.csv')
    for key in ref.columns:
        if key=='target_Mw':
            np.testing.assert_array_equal(hubs[key],ref[key].round(4))
        elif key!='target_UTC':
            np.testing.assert_allclose(hubs[key],ref[key],atol=1.e-9,rtol=1.e-10)
    windows = schedule(d,px,hubs)
    ref_indices = pd.read_csv(HERE/'endpoints_reference.csv')
    for q in THRESHOLDS:
        block = windows[windows.threshold==q]
        np.testing.assert_array_equal(block.control.to_numpy()+1,ref_indices[f'index_{q}'])
    audit = windows.rename(columns={'target':'target_index0','control':'control_index0','lag':'lag_days'})
    audit.to_csv(out/"controls.csv",index=False)
    requested = np.zeros(len(d),bool)
    for i in np.unique(windows[['target','control']].values):
        requested[t.searchsorted(t[i]-90*DAY):i] = True
    requested[-1]=True
    print('Requested snapshots including final check:',requested.sum(),flush=True)
    pr,N=snapshots(t,graph,hubs.pixel_ring_1based.to_numpy(),requested)
    np.testing.assert_allclose(pr[-1],ref.pagerank,rtol=0,atol=1.e-11)
    idx = np.flatnonzero(requested)
    traj = pd.DataFrame({'index0':idx,'seconds':t[idx],'pixel_ring_1based':px[idx],'N':N[idx]})
    for k in range(12):
        traj[f'H{k+1}'] = pr[idx,k]
    traj.to_csv(out/'traces.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    from analysis import paired, segment_audit, extra_checks
    from counts import compare
    compare(px,hubs,out)
    from reporting import summary_network, summary_tests
    summary_network(out)
    paired(t,pr,N,windows,out)
    segment_audit(t,pr,N,windows,out)
    extra_checks(t,pr,N,windows,out)
    summary_tests(out)
    from verify import compare_benchmarks
    compare_benchmarks(out, HERE)
    print("All checks passed. Catalog SHA-256:",checksum,flush=True)
    (out/'checks.txt').write_text(
        f'Input SHA-256: {checksum}\nExact study file: {checksum==EXPECTED}\n'
        '43023 global events; 1008 occupied cells; 49522 distinct edges.\n'
        'Top 10% on all four measures; 91 eligible. Top 25% / 40%: 221 / 378; same first 12.\n'
        '23992 of 49522 distinct edges have cell centers over 90 degrees apart.\n'
        '12 hub rankings and targets checked, 36 control endpoints matched.\n'
        'R1 Table 7: all eight medians and four p-values matched at printed precision.\n'
        'R1 Table 6: all 67 DISPLAYED slopes and HAC SEs matched at printed precision.\n'
        'See unlisted.csv for gaps, especially H9. Selection was retrospective.\n',
        encoding='utf-8')

if __name__ == '__main__':
    if len(sys.argv)>3:
        raise SystemExit('Usage: python run.py [catalog.dat] [output_folder]')
    if not __debug__: raise RuntimeError('Run without -O to keep checks enabled.')
    run(Path(sys.argv[1]) if len(sys.argv)>1 else HERE/CATALOG,
        Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'rerun')
