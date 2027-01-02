from pathlib import Path
import csv
import os
import numpy as np
from style import plt, Line2D, INK, BLUE, RED, TEAL, GREY, PALE, MINT, FAWN, EDGE, setup
import emf

ROOT = Path(__file__).resolve().parents[1]
RESULT = Path(os.environ.get('MONOPILE_RESULTS', ROOT / 'results'))
DEST = Path(os.environ['MONOPILE_FIGURES'])
DATA = Path(os.environ['MONOPILE_PLOT_DATA'])
COLORS = [BLUE, RED]
SYMBOLS = ['o', '^']
NAMES = ['Spectral', 'Finite memory']


def rows(name):
    sub = 'broadband' if name in ['Summary','Gains','Example','Requests','Trials'] else 'sensitivity'
    with (RESULT / sub / (name + '.csv')).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def col(records, key):
    return np.asarray([float(r[key]) if r[key] else np.nan for r in records])


def fields(records, names):
    return [{k:r[k] for k in names.split()} for r in records]


def group(data, k):
    return [r for r in data if r['method'] in (['spectral', 'spectrum'] if k == 0 else ['finite'])]


def page(code, ncol=2, h=342):
    setup()
    fig, axes = plt.subplots(2, ncol, figsize=(510/72,h/72), dpi=144)
    fig.subplots_adjust(left=.092 if ncol == 2 else .078, right=.982, bottom=34/h, top=1-32/h,
                        wspace=.31 if ncol == 2 else .43, hspace=125/(h-125))
    for i, ax in enumerate(axes.flat):
        ax.grid(axis='y', lw=.45, color='#DCE6EA')
        ax.set_axisbelow(True)
        ax.spines[['top','right']].set_visible(False)
        ax.tick_params(labelsize=8.6)
        ax.text(-.202 if ncol==2 else -.265,1.079,'('+chr(97+i)+')',transform=ax.transAxes,
                fontsize=10.8,fontweight='bold',color=INK,va='center')
    fig._name='Figure_'+code
    return fig, axes.ravel()


def save(fig, datasets):
    name=fig._name
    DEST.mkdir(exist_ok=True,parents=True)
    folder=DATA/name
    folder.mkdir(exist_ok=True,parents=True)
    for letter, values in zip('abcdef',datasets,strict=False):
        with (folder/(letter+'.csv')).open('w',encoding='utf-8-sig',newline='') as stream:
            writer=csv.DictWriter(stream,fieldnames=list(values[0]))
            writer.writeheader()
            writer.writerows(values)
    fig.savefig(DEST/(name+'.pdf'),metadata={'CreationDate':None,'Creator':'Matplotlib','Title':None})
    fig.savefig(DEST/(name+'.svg'),metadata={'Date':None})
    emf.write(fig,DEST/(name+'.emf'))
    plt.close(fig)


def key(ax, items=None, size=8.5):
    if items is None:
        items=[(COLORS[k],SYMBOLS[k],NAMES[k]) for k in range(2)]
    handles=[Line2D([],[],marker=m,ms=4.5,mec=c,mfc=c,ls='none',label=n) for c,m,n in items]
    ax.legend(handles=handles,loc='lower center',bbox_to_anchor=(.50,1.018),
              borderaxespad=0,ncol=len(items),frameon=False,fontsize=size,handlelength=.8,
              handletextpad=.35,columnspacing=1.35)


def line(ax, x, y, k, ms=4.2, ln=True):
    ax.plot(x,y,marker=SYMBOLS[k],ms=ms,color=COLORS[k],ls=(['-','--'][k] if ln else 'none'),
            lw=1.25,mew=.48,mec='white',clip_on=True)


def comparison():
    fig,(a,b,c,d)=page('16',h=309)
    raw=[r for r in rows('OffsetMatched') if r['length_m']!='all']
    for k in range(2):
        base=group(raw,k)
        x=np.arange(4)+(k-.5)*.205
        lo=col(base,'mae_low')
        hi=col(base,'mae_high')
        a.errorbar(x,col(base,'mae_gain'),yerr=[col(base,'mae_gain')-lo,hi-col(base,'mae_gain')],
                   color=COLORS[k],fmt=SYMBOLS[k],ms=4.3,capsize=2,elinewidth=1.1)
    a.set(xticks=range(4),xticklabels=['7.5','10','22.5','30'],xlim=(-.45,3.45),ylim=(0,26),
          yticks=range(0,26,5),xlabel='Equivalent length (m)',ylabel='Error reduction (MN m)')
    key(a)
    tests=[r for r in rows('Thresholds') if 220<=int(r['threshold'])<=240]
    base=group(tests,0)
    x=np.arange(len(base))
    b.axvspan(2.55,3.45,color=PALE,zorder=0)
    b.plot(x,col(base,'comparator_min'),'s',ms=4.25,color=GREY)
    for k in range(2):
        vals=col(group(tests,k),'failed_paths')
        xx=x+(k-.5)*.32
        line(b,xx,vals,k,5,False)
        no=~np.isfinite(vals)
        b.plot(xx[no],np.full(no.sum(),-3.7),marker='x',ls='none',ms=4.4,color=COLORS[k],mew=1.15)
    b.axhline(0,color=GREY,lw=.6)
    b.set(xticks=x,xticklabels=[r['threshold'] for r in base],yticks=range(0,31,10),ylim=(-6.6,35),
          xlabel='Threshold category (MN m)',ylabel='Failed paths',xlim=(-.45,len(base)-.55))
    key(b,[(GREY,'s','Peak rules'),(BLUE,'o','Spectral'),(RED,'^','Finite memory')],8.3)
    cov=rows('Coverage')
    for k,m in enumerate(['spectrum','finite']):
        x=col(cov,'answers')
        y=col(cov,m+'_failed')
        c.step(x,y,where='mid',lw=1.1,color=COLORS[k],ls=['-','--'][k])
        c.plot(x,y,ls='none',color=COLORS[k],marker=SYMBOLS[k],ms=3.0 if k else 4.8,mew=.65 if k==0 else .2,mec=BLUE if k==0 else RED,mfc='none' if k==0 else RED)
    c.axvspan(438.5,440.5,color=FAWN,zorder=0)
    c.set(xlabel='Directional answers out of 512',ylabel='Failed paths',xlim=(402,458),ylim=(-.45,5.6),
          xticks=[404,417,430,443,456],yticks=range(6))
    key(c)
    data=[r for r in rows('Summary') if r['channel']=='both' and float(r['epsilon_kNm'])>0]
    d.set_xscale('log')
    for k in range(2):
        values=group(data,k)
        line(d,col(values,'epsilon_kNm'),col(values,'changed_paths'),k)
    d.set(xlim=(.37,1380),xticks=[.5,2,5,20,100,1000],xticklabels=['0.5','2','5','20','100','1000'],
          ylim=(-3,54),yticks=range(0,51,10),xlabel='Error bound per channel (kN m)',ylabel='Paths with a change')
    d.minorticks_off()
    key(d)
    save(fig,[fields(raw,'method length_m mae_gain mae_low mae_high'),
              fields(tests,'threshold method half_band feasible comparator_min failed_paths'),
              fields(cov,'answers spectrum_failed finite_failed shared_answers'),
              fields(data,'method epsilon_kNm channel changed_paths certified_paths mix_certified_paths unresolved_paths')])


def calibration():
    fig,(a,b,c,d)=page('S74',h=349)
    tab=rows('Thresholds')
    ticks=[r['threshold'] for r in group(tab,0)]
    x=np.arange(len(ticks))
    for ax in [a,b]:
        ax.axvspan(5.6,6.4,color=PALE,zorder=0)
        ax.set(xticks=x,xticklabels=ticks,xlim=(-.65,len(ticks)-.35),xlabel='Threshold (MN m)')
        ax.tick_params(axis='x',rotation=90,labelsize=8.1)
        key(ax)
    a.axhline(11.5,color=GREY,lw=1,ls='--',zorder=1)
    a.set(ylabel='Half-band infimum (MN m)',yticks=[0,5,10,15,20,25],ylim=(-1.5,25.5))
    b.set(ylabel='Directional answers',yticks=[420,440,460,480,500,512],ylim=(406,523))
    for k in range(2):
        r=group(tab,k)
        xx=x+(k-.5)*.36
        line(a,xx,col(r,'min_half_band'),k,4.5,False)
        answers=col(r,'answers')
        line(b,xx,answers,k,4.5,False)
        no=~np.isfinite(answers)
        b.plot(xx[no],np.full(no.sum(),411),marker='x',ls='none',ms=4.4,color=COLORS[k],mew=1.1)
    bands=rows('Bands')
    base=group(bands,0)
    x=np.arange(len(base))
    c.plot(x,col(base,'comparator_min'),'s',color=GREY,ms=4)
    for k in range(2):
        xx=x+(k-.5)*.21
        y=col(group(bands,k),'failed_paths')
        line(c,xx,y,k,4.8,False)
        no=~np.isfinite(y)
        c.plot(xx[no],np.full(no.sum(),-3.5),marker='x',ls='none',ms=4.4,color=COLORS[k],mew=1.1)
    c.axhline(0,color=GREY,lw=.6)
    c.set(xlabel='Half-band (MN m)',ylabel='Failed paths',xticks=x,xticklabels=[r['half_band']for r in base],
          xlim=(-.54,len(base)-.46),ylim=(-6,37),yticks=range(0,36,5))
    key(c,[(GREY,'s','Peak rules'),(BLUE,'o','Spectral'),(RED,'^','Finite memory')],8.3)
    omit=rows('Deletion')
    for k in range(2):
        r=group(omit,k)
        line(d,np.arange(1,40),col(r,'failed_paths'),k,3.9,False)
    d.text(16,20.4,'C016',ha='center',fontsize=8.6,color=BLUE)
    d.text(32,11.7,'C032',ha='center',fontsize=8.6,color=RED)
    d.set(xlim=(-.5,40.5),ylim=(-.5,23),yticks=[0,5,10,15,20],xticks=[1,8,16,24,32,39],
          xlabel='Omitted calibration path',ylabel='Failed paths')
    key(d)
    save(fig,[fields(tab,'threshold method min_half_band active_band'),fields(tab,'threshold method feasible answers q_min q_upper'),
              fields(bands,'half_band method feasible comparator_min failed_paths'),
              fields(omit,'method omitted answers failed_paths q_min heldout_failed')])


def stability():
    fig,(a,b,c,d)=page('S75',h=336)
    info=rows('Gains')
    data=[r for r in rows('Summary') if r['channel']=='both' and float(r['epsilon_kNm'])>0]
    for k in range(2):
        r=group(info,k)
        line(a,col(r,'length_m'),col(r,'gain'),k)
        y=group(data,k)
        x=col(y,'epsilon_kNm')
        line(b,x,col(y,'changed'),k)
        line(c,x,col(y,'newly_wrong'),k)
    a.set(xticks=[7.5,10,22.5,30],xticklabels=['7.5','10','22.5','30'],ylim=(.85,3),
          xlabel='Equivalent length (m)',ylabel='Reaction gain')
    key(a)
    for ax,label in [(b,'Changeable requests'),(c,'New violations found')]:
        ax.set_xscale('log')
        ax.set(xlim=(.37,1380),xticks=[.5,2,5,20,100,1000],xticklabels=['0.5','2','5','20','100','1000'],
               xlabel='Error bound per channel (kN m)',ylabel=label)
        ax.minorticks_off()
        key(ax)
    pairs={int(e):[int(next(r['changed'] for r in group(data,k) if float(r['epsilon_kNm'])==e))
                   for k in range(2)] for e in (200,500)}
    assert pairs[200][0]>pairs[200][1] and pairs[500][0]<pairs[500][1]
    b.axvspan(200,500,color=FAWN,zorder=0)
    for e,y,relation in [(200,.755,'>'),(500,.55,'<')]:
        for x,text,tone in [(.18,f'{e} kN m',INK),(.365,pairs[e][0],BLUE),(.435,relation,INK),(.505,pairs[e][1],RED)]:
            b.text(x,y,str(text),color=tone,va='center',ha='center',transform=b.transAxes,fontsize=8.75)
    example=rows('Example')
    d.axhspan(-6,0,color=FAWN,zorder=0)
    d.axhline(0,color=GREY,lw=.8,ls='--')
    d.plot(col(example,'epsilon_kNm'),col(example,'clearance_kNm'),color=BLUE,lw=1.45)
    for k in [0,1]:
        r=[v for v in example if int(v['action'])==-k]
        d.plot(col(r,'epsilon_kNm'),col(r,'clearance_kNm'),marker=SYMBOLS[k],ms=4.4,ls='none',
               color=[TEAL,RED][k],mew=.55,mec='white')
    d.set(xticks=range(6),yticks=[-5,0,5,10,15],ylim=(-6,17),
          xlabel='Imposed error per channel (kN m)',ylabel='Low boundary clearance (kN m)')
    key(d,[(TEAL,'o','Defer'),(RED,'^','False low')])
    save(fig,[info,fields(data,'method epsilon_kNm channel changed certified mix_certified unresolved'),
              fields(data,'method epsilon_kNm channel newly_wrong'),example])


if __name__ == '__main__':
    comparison()
    calibration()
    stability()

