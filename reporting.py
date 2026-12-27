"""Generate and validate the supplementary tables from the calculated outputs."""
from pathlib import Path
import pandas as pd
import numpy as np


def summary_network(out):
    counts = pd.read_csv(out/'count_comparison.csv')
    cells = pd.read_csv(out/'cell_metrics.csv')
    result = counts.merge(cells[['pixel_ring_1based','degree','betweenness']], on='pixel_ring_1based',
                          how='left', validate='one_to_one').sort_values('count_rank')
    result['hub_rank']=result.hub_rank.astype('Int64')
    result['membership'] = np.where(result.hub_rank.isna(), 'Counts only',
                                    np.where(result.top12_by_count, 'Both lists', 'Hubs only'))
    assert len(result)==15 and (result.membership=='Both lists').sum()==9
    np.testing.assert_array_equal(result.loc[result.membership=='Hubs only','count_rank'], [13,15,30])
    result.to_csv(out/'table_s2.csv',index=False)


def summary_tests(out):
    sens = pd.read_csv(out/'sensitivity.csv')
    assert len(sens)==12 and (sens.permutations==4096).all()
    np.testing.assert_allclose(sens.p, sens.extreme/sens.permutations, atol=1e-12)
    fits = pd.read_csv(out/'fits.csv')
    panels = pd.read_csv(out/'panels.csv')
    auto = pd.read_csv(out/'automatic_only.csv')
    displayed=[]
    for hub in range(1,13):
        row={'hub':f'H{hub}'}
        for days in (30,90):
            one=panels[(panels.days==days)&(panels.hub==hub)]
            subset=fits[(fits.days==days)&(fits.hub==hub)].sort_values('fit')
            row[f'n_{days}d']=int(one.n.item())
            row[f'fits_{days}d']='; '.join(f'{r.fit}: {r.start0+1}–{r.stop0}' for r in subset.itertuples())
        displayed.append(row)
    pd.DataFrame(displayed).to_csv(out/'table_s3.csv',index=False)
    for days, printed, automatic in ((30,(23,23),(23,23)),(90,(41,44),(27,31))):
        for x,expected in [(fits[fits.days==days], printed),
                           (auto[(auto.days==days)&auto.included],automatic)]:
            observed = (int((x.slope<0).sum()),len(x))
            if observed!=expected:
                raise ValueError((days,observed,expected))
    print('Supplement checks passed: 12 sensitivity tests, 67 displayed fits, automatic comparison.')
