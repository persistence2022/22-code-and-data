import csv
from collections import Counter
import numpy as np
from effects import RESULT, COLORS, SYMBOLS, fields, group, col, key, page, save
from style import Line2D, INK, GREY, BLUE, RED, TEAL, PLUM, PALE, WHITE, LIGHT, hue


DESIGNS = ('20_4+20_5', '20_4+22_4', '20_4+22_5', '20_5+22_4', '20_5+22_5',
           '22_4+22_5', 'all4')
LABELS = ('AB', 'AC', 'AD', 'BC', 'BD', 'CD', 'All')
METHODS = ('spectrum', 'finite')
COHORTS = ('J', 'Y', 'Z')


def read(name, directory='interactions'):
    with (RESULT / directory / (name + '.csv')).open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def ordered(rows, key_name, keys):
    index = {r[key_name]:r for r in rows}
    assert len(index) == len(rows) and set(keys) == set(index)
    return [index[v] for v in keys]


def calibrated():
    raw = read('Calibration')
    assert all(int(r['n_cal']) == 16 for r in raw)
    return [ordered(group(raw, k), 'design', DESIGNS) for k in range(2)]


def matched():
    records = sorted(read('Coverage'), key=lambda r:int(r['answers']))
    x = col(records, 'answers')
    assert np.all(np.diff(x) == 1) and not col(records, 'opposite').any()
    return records, x


def common_axis(ax):
    ax.set(xlim=(402,458), xticks=[404,417,430,443,456], xlabel='Answers per predictor out of 512')


def design_axis(ax):
    ax.set(xticks=np.arange(7), xticklabels=LABELS, xlim=(-.53,6.53),
           xlabel='Wind and wave cells used for calibration')


def dots(ax, sets, field):
    x = np.arange(7)
    ax.axvspan(5.51,6.53, color=LIGHT, zorder=0)
    for k, data in enumerate(sets):
        ax.plot(x+(k-.5)*.25, col(data, field), marker=SYMBOLS[k], ms=4.6, ls='none',
                color=COLORS[k], mew=.5, mec=WHITE)
    key(ax)
    design_axis(ax)


def interaction():
    fig, (a,b,c,d) = page('17', h=290)
    cells = [r for r in read('Cells') if r['cohort']=='Z' and int(r['threshold'])==230]
    assert len(cells) == 8 and all(r['answers']==r['requests']=='512' for r in cells)
    a.axvspan(1.54,3.57, color=LIGHT, zorder=0)
    for k in range(2):
        for s in range(2):
            rr = [r for r in group(cells,k) if int(r['search'])==s]
            pair = ordered(rr,'feedback',('0','1'))
            x = np.arange(2) + 2*s + (k-.5)*.32
            y = col(pair,'failed_paths')
            a.plot(x,y,ls=['-','--'][k],lw=1.16,marker=SYMBOLS[k],ms=4.7,
                   color=COLORS[k],mec=WHITE,mew=.48)
            for index,(i,j) in enumerate(zip(x,y)):
                dx = (k-.5)*.19 if s and index==k else 0
                a.text(i+dx,j+[-3.3,3.3][k],str(int(j)),color=COLORS[k],ha='center',
                       va=['top','bottom'][k],fontsize=8.3)
    a.set(xlim=(-.57,3.57),xticks=range(4),xticklabels=('Fixed off','Fixed on','Search off','Search on'),
          ylim=(7,76),yticks=range(10,71,10),xlabel='Peak selection and feedback',ylabel='Failed paths')
    key(a)
    gains = [r for r in read('Contrasts') if int(r['threshold'])==230]
    for k in range(2):
        rr = ordered(group(gains,k),'cohort',COHORTS)
        x = np.arange(3)+(k-.5)*.22
        y = col(rr,'interaction_MNm')
        assert np.allclose(y,col(rr,'searched_gain_MNm')-col(rr,'fixed_gain_MNm'))
        b.errorbar(x,y,yerr=[y-col(rr,'low_MNm'),col(rr,'high_MNm')-y],fmt=SYMBOLS[k],
                   ms=4.6,capsize=2.5,elinewidth=1.15,color=COLORS[k])
    b.set(xlim=(-.5,2.5),xticks=range(3),xticklabels=['J (100)','Y (80)','Z (128)'],
          ylim=(4,9),yticks=np.arange(4,10),xlabel='Cohort (paths)',ylabel='Interaction (MN m)')
    key(b)
    cov,x = matched()
    y = col(cov,'shared_answers')
    assert np.all(y<=x)
    c.fill_between(x,y,x,color=PALE,linewidth=0)
    c.plot(x,x,ls='--',color=GREY,lw=1)
    c.plot(x,y,color=TEAL,lw=1.45)
    c.set(ylabel='Shared answers',ylim=(392,460),yticks=[400,415,430,445,460])
    common_axis(c)
    handles = [Line2D([],[],color=t,ls=s,label=n,lw=1.3)
               for t,s,n in [(TEAL,'-','Observed'),(GREY,'--','Complete overlap')]]
    c.legend(handles=handles,ncol=2,loc='lower center',bbox_to_anchor=(.5,1.018),
             borderaxespad=0,fontsize=8.5)
    sets = calibrated()
    dots(d,sets,'mean_failed')
    d.set(ylabel='Mean failed paths',ylim=(0,23),yticks=range(0,21,5))
    save(fig,[fields(cells,'cohort paths requests threshold method search feedback failed_paths'),
              fields(gains,'cohort paths method fixed_gain_MNm searched_gain_MNm interaction_MNm low_MNm high_MNm'),
              fields(cov,'answers shared_answers opposite'),
              fields(sets[0]+sets[1],'design method n_cal mean_failed total_subsets')])


def probabilities(raw, k, summary):
    method = METHODS[k]
    counts = Counter()
    for r in raw:
        a = int(r[method+'_answers'])
        f = int(r[method+'_failed'])
        counts[r['design'],a,f] += int(r['subsets'])
    outcomes = sorted(set((a,f) for _,a,f in counts))
    records = []
    for design,row in zip(DESIGNS,summary,strict=True):
        n = int(row['total_subsets'])
        column = []
        for a,f in outcomes:
            count = counts[design,a,f]
            column.append(dict(design=design, method=method, answers=a, failed_paths=f,
                               subsets=count, total_subsets=n, probability=count/n))
        assert sum(r['subsets'] for r in column)==n
        assert np.isclose(sum(r['failed_paths']*r['probability'] for r in column),float(row['mean_failed']))
        assert np.isclose(sum(r['answers']*r['probability'] for r in column),float(row['mean_answers']))
        records.extend(column)
    return records,outcomes


def probability_grid(ax, records, outcomes, k):
    ax.grid(False)
    for i,design in enumerate(DESIGNS):
        for j,(a,f) in enumerate(outcomes):
            r = records[i*len(outcomes)+j]
            assert (r['design'],r['answers'],r['failed_paths']) == (design,a,f)
            p = r['probability']
            fill = hue(['#005488','#9A350E'][k],.08+.92*p) if p else LIGHT
            ax.bar(i,1,bottom=j-.5,width=1,color=fill,edgecolor=WHITE,lw=.9)
            txt = '0' if p==0 else f'{100*p:.1f}'.removesuffix('.0')
            ax.text(i,j,txt,ha='center',va='center',fontsize=8.25,
                    color=WHITE if p>=.75 else INK)
    ax.set(xlim=(-.5,6.5),xticks=range(7),xticklabels=LABELS,ylim=(len(outcomes)-.5,-.5),
           yticks=range(len(outcomes)),yticklabels=[f'{a} / {f}' for a,f in outcomes],
           ylabel='Answers / failed paths',xlabel='Wind and wave cells used for calibration')
    ax.spines[['bottom','left']].set_visible(False)
    ax.tick_params(length=0,pad=3)
    key(ax,[(COLORS[k],'s',['Spectral subsets (%)','Finite-memory subsets (%)'][k])])


def resampling():
    fig,(a,b,c,d) = page('S76',h=338)
    raw = read('CalibrationStates')
    sets = calibrated()
    tables = []
    for k,ax in enumerate((a,b)):
        records,levels = probabilities(raw,k,sets[k])
        probability_grid(ax,records,levels,k)
        tables.append(records)
    for k,tag in enumerate(('C016','C032')):
        y = col(sets[0],'p_'+tag)*100
        assert np.array_equal(y,100*col(sets[1],'p_'+tag))
        c.bar(np.arange(7)+(k-.5)*.32,y,width=.28,color=[TEAL,PLUM][k])
    c.set(ylabel='Inclusion probability (%)',ylim=(0,100),yticks=range(0,101,20))
    key(c,[(TEAL,'s','C016'),(PLUM,'s','C032')])
    design_axis(c)
    dots(d,sets,'mean_answers')
    d.set(ylabel='Mean answers out of 512',ylim=(456,517),yticks=[460,473,486,499,512])
    save(fig,[*tables,fields(sets[0],'design n_cal p_C016 p_C032 total_subsets'),
              fields(sets[0]+sets[1],'design method n_cal mean_answers total_subsets')])


def traces(ax,data,ykeys,labels):
    x = col(data,'answers')
    handles = []
    for i,(field,name) in enumerate(zip(ykeys,labels,strict=True)):
        tone = [BLUE,RED,TEAL][i]
        style = ['-','--',':'][i]
        if i==2:
            ax.plot(x,col(data,field),ls='none',marker='o',ms=3.05,mec=tone,mew=.73,mfc='none')
            handles.append(Line2D([],[],color=tone,ls='none',marker='o',mfc='none',ms=3.5,label=name))
        else:
            ax.step(x,col(data,field),where='mid',color=tone,ls=style,lw=[1.45,1.25][i])
            handles.append(Line2D([],[],color=tone,ls=style,lw=1.45,label=name))
    ax.legend(handles=handles,ncol=len(handles),loc='lower center',bbox_to_anchor=(.5,1.018),
              borderaxespad=0,fontsize=8.25,columnspacing=1.06,handletextpad=.4)
    common_axis(ax)
    return fields(data,'answers '+' '.join(ykeys))


def coverage():
    fig,(a,b,c,d) = page('S77',h=338)
    cov,x = matched()
    first = traces(a,cov,['spectrum_four','finite_four','shared_four'],['Spectral','Finite memory','Both'])
    a.set(ylabel='Paths with all four answers',ylim=(60,94),yticks=[60,68,76,84,92])
    second = traces(b,cov,['spectrum_only_wrong','finite_only_wrong','shared_wrong'],
                    ['Spectral only','Finite only','Shared'])
    b.set(ylabel='Wrong answers',ylim=(-.38,3.42),yticks=range(4))
    third = traces(c,cov,['spectrum_omissions','finite_omissions'],['Spectral','Finite memory'])
    c.set(ylabel='Compulsory omissions',ylim=(-.26,2.33),yticks=range(3))
    names = ['keep','matrix','spectrum','finite','centered','finite_centered']
    bench = [r for r in read('scores','calculations/bench') if r['cohort']=='Z'
             and r['method'] in names and r['policy'] in ('none','joint')]
    assert len(bench)==2*len(names)
    xt = np.arange(len(names))
    for k,policy in enumerate(['none','joint']):
        rows = ordered([r for r in bench if r['policy']==policy],'method',names)
        y = col(rows,'bad_paths')
        xx = xt+(k-.5)*.29
        assert np.array_equal(col(rows,'available')==0,~np.isfinite(y))
        d.plot(xx,y,marker=['s','D'][k],ms=4.7,color=[GREY,TEAL][k],ls='none')
        d.plot(xx[~np.isfinite(y)],np.full(np.count_nonzero(~np.isfinite(y)),-4),
               marker='x',ms=4.8,mew=1.1,color=TEAL,ls='none')
    d.axhline(0,lw=.65,color=GREY)
    d.set(xlim=(-.55,5.55),xticks=xt,xticklabels=['Keep','Matrix','S','F','S*','F*'],
          xlabel='Predictor',ylabel='Failed paths',ylim=(-7.5,52),yticks=range(0,51,10))
    key(d,[(GREY,'s','Zero width'),(TEAL,'D','Calibrated')])
    save(fig,[first,second,third,fields(bench,'cohort n method policy guard available answer wrong omitted bad_paths')])


if __name__=='__main__':
    interaction()
    resampling()
    coverage()

