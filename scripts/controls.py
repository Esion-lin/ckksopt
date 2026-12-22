"""Run the reference layouts and the latency-optimized layout in fresh processes."""
import csv, json, os, platform, statistics, subprocess, sys
from math import isfinite
from pathlib import Path
from paths import ROOT, OUTPUT

ARMS = ['R1_lateT', 'std66_16_16', 'std75_16_8', 'std75_16_16', 'W_keyopt']
MATCHED = ['std66_16_16','std75_16_16','dual16_16']
def summarize(path,arms=ARMS):
    with (path/'controls.csv').open() as f:
        rows = list(csv.DictReader(f))
    r = {(v['arm'],int(v['key']),int(v['trial'])):v for v in rows}
    assert len(r)==len(rows)==8*len(arms)
    def pairs(a, x):
        return [float(r[a,k,t][x]) for k in (1,2) for t in range(4)]
    for a in arms:
        assert all(isfinite(x) and x > 0 for field in ('cts_ms', 'total_ms', 'refresh_rmse') for x in pairs(a,field))
        if max(pairs(a,'refresh_rmse')) >= 2e-5:
            raise ValueError(f'Check the refresh errors for {a} before using timings.')
        counts = set()
        for k in (1,2):
            meta=json.loads((path/f'{a}-{k}.json').read_text())
            assert (meta['arm'],meta['key'],meta['procs']) == (a,k,4)
            assert meta['mults']==(128 if a==arms[-1] else 191)
            counts.add(tuple(meta[x] for x in ('high_keys','total_keys','key_bytes','table_bytes','body_autos','decomps_with_T')))
        assert len(counts) == 1
        print(a,'high keys, total keys, key bytes, table bytes:', *next(iter(counts))[:4])
        print(a,meta['body_autos'],meta['decomps_with_T'],end=' ')
        for field in ('cts_ms','total_ms','refresh_rmse'):
            raw=pairs(a,field)
            ratios=[y/x for x,y in zip(raw,pairs(arms[-1],field))]
            print(field,format(statistics.median(raw),'.6g'),format(statistics.median(ratios),'.6f'),sum(z<1 for z in ratios),end=' ')
        print()
        if arms == MATCHED and a != arms[-1]:
            for field in ('cts_ms', 'total_ms'):
                ratios = [y/x for x,y in zip(pairs(a,field),pairs(arms[-1],field))]
                print('Trial ratios',field,*(format(x,'.5f') for x in ratios))
                print('Batch medians', statistics.median(ratios[:4]), statistics.median(ratios[4:]))

if __name__=='__main__':
    assert sys.argv[1:] in ([],['matched'])
    plans = MATCHED if sys.argv[1:] else ARMS
    path=OUTPUT/('matched' if sys.argv[1:] else 'controls')
    path.mkdir(parents=True,exist_ok=False)
    (path/'platform.json').write_text(json.dumps(dict(os=platform.system(),arch=platform.machine(),go=subprocess.check_output(['go','version'],text=True).strip(),workers=4),indent=2)+'\n')
    for k,arms in enumerate([plans,plans[::-1]],1):
        for arm in arms:
            print(k,arm,flush=True)
            subprocess.run([os.environ.get('CKKSOPT_EXE',ROOT/'build/bootexp'),'-mode=isolated',f'-arm={arm}',f'-seed={k}','-warmup=1','-trials=4',f'-out={path}/controls.csv',f'-meta={path}/{arm}-{k}.json'],env=dict(os.environ,GOMAXPROCS='4'),check=True)
    summarize(path,plans)
