"""Compare a catalog reconstruction with the saved aggregate benchmarks."""
import pandas as pd
import numpy as np


def compare_benchmarks(out, src):
    for file in ('eligibility.csv','linked_cells.csv','sensitivity.csv','table_s2.csv','table_s3.csv'):
        new, ref = [pd.read_csv(x/file) for x in (out, src)]
        pd.testing.assert_frame_equal(new,ref,check_exact=False,atol=1.e-8,rtol=1.e-10)
    p=pd.read_csv(out/'sensitivity.csv')
    v=pd.read_csv(out/'controls.csv').pivot(index='hub',columns='threshold',values='control_index0')
    assert v.index[v[6.1]!=v[6.0]].tolist()==[7]
    assert v.index[v[6.1]!=v[6.5]].tolist()==[8,11]
    assert (p.permutations==4096).all()
    np.testing.assert_array_equal(p[p.threshold!=6.1].p.agg(['min','max']).round(3), [.408,.638])
    print("Network summaries, all supplementary tables and cutoff changes verified.")
