"""Section 4--6. Recompute medians from raw rows and check published bounds."""
import csv
from fractions import Fraction
from pathlib import Path
import json, math, statistics, subprocess, sys
from paths import EVIDENCE, ROOT
from controls import summarize, MATCHED

def rows(path):
    with Path(path).open() as src:
        return list(csv.DictReader(src))

def ablation(folder, step):
    raw = rows(folder/'ablation_6arm.csv')
    data = {(int(v['key']),int(v['trial']),v['arm'],v['stage']):v for v in raw}
    assert len(data)==len(raw)==2*9*6*9
    for (k,t,a,stage),row in data.items():
        assert row['scenario'].startswith('consumed') == (t in (7,8))
        for metric,reported in [('rmse','ratio_rmse_vs_R1stock'),('max_err','ratio_max_vs_R1stock')]:
            base=float(data[k,t,'R1_stock',stage][metric])
            if base:
                assert math.isclose(float(row[metric])/base,float(row[reported]),abs_tol=5.1e-9,rel_tol=1e-12)
    arms=['R1_stock','R1_lateT','W_naive_earlyT','W_naive_lateT','W_toep_earlyT','W_toep_lateT']
    valid=[(k,t) for k in (1,2) for t in range(7)]
    def values(a,stage,metric='rmse'):
        return [float(data[k,t,a,stage][metric]) for k,t in valid]
    def ratios(a,stage,metric='rmse',ref=arms[0]):
        return [x/y for x,y in zip(values(a,stage,metric),values(ref,stage,metric))]
    print('step',step,'medians for 14 pairs, followed by maximum chain peak ratio')
    for a in arms:
        for k,t in valid:
            assert not data[k,t,a,'refresh']['scenario'].startswith('consumed')
        metrics=[statistics.median(ratios(a,s)) for s in ['table','execution','cts','refresh']]
        peak=ratios(a,'chain','max_err')
        print(a,*[f'{x:.6f}' for x in metrics+[statistics.median(peak),max(peak)]])
    v=ratios(arms[-1],'cts',ref=arms[1])
    print('CtS wins over repack-first reference',sum(x<1 for x in v),'of',len(v))
    for stage in ('cts','refresh'):
        v = ratios(arms[-1], stage, ref=arms[1])
        print('Matched repack-first', stage, 'range and median', min(v), max(v), statistics.median(v))
    print('CtS RMSEs:',*[statistics.median(values(a,'cts')) for a in (arms[0],arms[-1])])
    for k in (1,2):
        print('scale stress and control',k,*[float(data[k,t,a,'refresh']['rmse']) for t in (7,8) for a in (arms[0],arms[-1])])

def tables():
    d=EVIDENCE/'main'
    p=rows(d/'pairs.csv')
    assert len(p)==96
    for metric in ('cts','refresh','chain'):
        subset=[v for v in p if v['metric']==metric and int(v['trial'])<7]
        assert len(subset)==14
        print('initial',metric,statistics.median(float(v['ratio_rmse']) for v in subset),max(float(v['ratio_max']) for v in subset))
    code=ROOT/'certificates'/'tables'/'main'/'verify.py'
    for folder in (d, d / 'tuned'):
        subprocess.run([sys.executable, '-B', code, folder], check=True)
        block_bounds(folder)
    archived_affine()

def block_bounds(d):
    b = {(int(v['stride']),int(v['block'])):v for v in rows(d/'blocks.csv')}
    assert max(int(b[1,j]['c']) for j in range(64))<=882
    assert int(b[64,47]['lower_c'])>=1418
    assert 1418*10**8 > 1000*11907**2

def archived_affine():
    w=EVIDENCE/'affine'/'revision'
    windows=rows(w/'window128-64.csv')
    assert [(int(v['start']),int(v['length'])) for v in windows]==[(64*j,128) for j in range(64)]
    assert max(int(v['squared_milli']) for v in windows)<=936
    witness=json.loads((w/'witness.json').read_text())
    assert Fraction(witness['peak']['lo']) > Fraction(173228,100000)
    print('Checked archived block bounds, windows and witnesses.')

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Run with assertions enabled')
    d=Path(sys.argv[1]) if len(sys.argv)>1 else EVIDENCE/'measurements'
    if len(sys.argv)==1: tables()
    ablation(d,'(8,8)')
    ablation(d/'schedule16','(8,16)')
    ablation(d/'matched16','(16,16)')
    summarize(d/'controls')
    summarize(d/'matched',MATCHED)
