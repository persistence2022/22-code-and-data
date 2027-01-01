from pathlib import Path
import argparse
import csv
import json
import shutil
import sys
from fractions import Fraction

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT / 'calculations'))
import check_angles as rational

def run():
    if not __debug__:
        raise RuntimeError('Enable numerical assertions.')
    parser = argparse.ArgumentParser()
    parser.add_argument('--out', required=True, type=Path)
    parser.add_argument('--mode', choices=['unit','sample','all'],default='all')
    opt = parser.parse_args()
    path = opt.out.resolve()
    if path.is_relative_to(ROOT):
        raise ValueError('Choose a separate output directory.')
    path.mkdir(parents=True,exist_ok=False)
    if opt.mode == 'unit':
        report=rational.unit()
        assert report == {'tests':48,'solutions':2164}
        (path / 'Unit.json').write_text(json.dumps(report,indent=2),encoding='utf8')
        print(report)
        return
    work=path/'calculations'
    files=['angles/'+key+'.csv' for key in ['arcs','designs','full_eleven','full_twelve',
                                            'remaining','obstructions','stages_10','stages_11']]
    files+=['enclosure/bounds.csv']
    for key in files:
        copied=work/key
        copied.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(ROOT/'results/calculations'/key,copied)
    rational.main(path,opt.mode=='sample')
    output=json.loads((work/'angles/independent.json').read_text(encoding='utf8'))
    rows=rational.read(work/'angles/designs.csv')
    if opt.mode=='all':
        assert [x['words'] for x in output['patterns']]==[262144,1048576]
        assert [x['direct'] for x in output['patterns']]==[0,87]
    assert output['signs']['verified']==174
    assert Fraction(output['signs']['minimum_response'])>9
    assert Fraction(output['signs']['record_bound'])<=1
    with (path/'Schedules.csv').open('w',newline='',encoding='utf8')as stream:
        writer=csv.writer(stream)
        writer.writerow(['readings','grid_ms','ticks_from_zero','signed_bases','feasible','gain_upper',
                         'tolerance_kNm','diameter_upper_Nm','strict_clearance_Nm'])
        for r,t in zip(rows,output['positive']):
            G=Fraction(t['upper_rounded'])
            D=2*5000*(1+G)
            assert t['name']==r['name'] and D<100000
            assert [float(x) for x in r['times_s'].split()]==[
                int(k)*int(r['step_ms'])/1000 for k in r['ticks'].split()]
            writer.writerow([r['n'],r['step_ms'],r['ticks'],t['signed_bases'],t['kept'],float(G),
                             5,float(D),float(100000-D)])
            print(r['name'],float(G),float(100000-D))
if __name__=='__main__':
    run()
