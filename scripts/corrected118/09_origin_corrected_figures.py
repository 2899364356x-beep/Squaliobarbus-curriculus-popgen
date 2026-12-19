# -*- coding: utf-8 -*-
import math, sys
from pathlib import Path
from collections import OrderedDict
import numpy as np
import pandas as pd
import originpro as op
BASE=Path(r'C:\Users\USER\Desktop\3\赤眼鳟_修复版_20261130')
OUT=BASE/'corrected_figures';OUT.mkdir(exist_ok=True)
EV=Path(r'C:\Users\USER\AppData\Local\Doubao\User Data\Profile 4\.doubao\agent_mode\workspace\.sessions\38449179860062210\agents\m_0cw3EMeCaUN\evidence')
OLD=EV.parent/'oldimgs'
D08=Path(r'C:\Users\USER\Desktop\vector_data_20261108')
D17=Path(r'C:\Users\USER\Desktop\plot_data_20261117\figdata')
BASINS=['Pearl','Yangtze','Yellow','Huaihe']
BCOL={'Pearl':'#009E73','Yangtze':'#0072B2','Yellow':'#E69F00','Huaihe':'#CC79A7'}
SITE_BASIN={s:b for b,ss in {'Pearl':['HSH-HC','LJ-LZ','LQJ-LZ','XJ-GP','XJ-WZ','YJ-GG'],'Yangtze':['CJ-NT','CJ-WH','CJ-WHu'],'Yellow':['HH-XX','HH-BZ','HH-YC'],'Huaihe':['HHu-BB','HHu-FY','HHu-ZK']}.items() for s in ss}

def clean():
    for p in list(op.pages()):
        if isinstance(p,op.GPage):p.destroy()
def panel(ncol,nrow):
    op.lt_exec(f'newpanel col:={ncol} row:={nrow};')
    g=[p for p in op.pages('graph')][0]
    return g,list(g)
def merge_pages(pages,r,c,name):
    op.lt_exec(f'merge r:={r} c:={c};')
    op.lt_exec(f'win -r {name}')
    return [p for p in op.pages() if isinstance(p,op.GPage) and p.name==name][0]
def combine_pages(pages,name):
    from PIL import Image
    paths=[]
    for i,g in enumerate(pages,1):
        p=OUT/f'{name}_panel{i}.png';g.save_fig(str(p),type='png',width=1800);paths.append(p)
    ims=[Image.open(p).convert('RGB') for p in paths];h=max(im.height for im in ims)
    padded=[]
    for im in ims:
        canvas=Image.new('RGB',(im.width,h),'white');canvas.paste(im,(0,(h-im.height)//2));padded.append(canvas)
    out=Image.new('RGB',(sum(im.width for im in padded),h),'white');x=0
    for im in padded:out.paste(im,(x,0));x+=im.width
    out.save(OUT/(name+'.png'),dpi=(600,600))
def save(g,name):
    g.save_fig(str(OUT/(name+'.png')),type='png',width=3600)
    g.save_fig(str(OUT/(name+'.pdf')),type='pdf')
def nolab(gl):
    try:gl.obj.GraphObjects('Legend').Destroy()
    except Exception:
        try:gl.lt_exec('legend -r;')
        except Exception:pass

def fig03():
    clean();g1=op.new_graph(template='origin');g2=op.new_graph(template='origin');la=g1[0];lb=g2[0]
    pca=pd.read_csv(D08/'02_118尾重算'/'pca118.eigenvec',sep=r'\s+')
    ps=pd.read_csv(EV/'pop_site118.txt',sep='\t',header=None,names=['IID','site'])
    pca=pca.merge(ps,on='IID');pca['basin']=pca.site.map(SITE_BASIN)
    wb=op.new_book();sh=wb[0];c=0
    for b in BASINS:
        d=pca[pca.basin==b]
        sh.from_list(c,d.PC1.tolist());sh.obj.Columns(c).Type=4
        sh.from_list(c+1,d.PC2.tolist());sh.obj.Columns(c+1).Type=1
        la.add_plot(f'[{wb.name}]{sh.name}!({c+1},{c+2})',type=201)
        pl=la.plot_list()[-1];pl.color=BCOL[b];pl.symbol_size=6;c+=2
    la.axis('x').title='PC1 (68.6215%)';la.axis('y').title='PC2 (12.1659%)';la.rescale();nolab(la)
    # K=3 Q matrix aligned to the final 118-sample order.
    Q=np.loadtxt(D17/'Fig3b_admixture_K3.Q');keep=[x.strip() for x in (EV/'keep118_1col.txt').read_text().splitlines() if x.strip()]
    drop=[x.strip() for x in (D08/'02_118尾重算'/'drop12.txt').read_text().splitlines() if x.strip()]
    if len(Q)==130:
        order=sorted(keep+drop);Q=Q[[order.index(x) for x in keep]]
    meta=ps.set_index('IID').loc[keep].reset_index();order=np.lexsort((meta.IID.values,meta.site.values))
    Q=Q[order];meta=meta.iloc[order]
    wq=op.new_book();sq=wq[0];sq.from_list(0,list(range(1,119)));sq.obj.Columns(0).Type=4
    for j in range(3):sq.from_list(j+1,Q[:,j].tolist());sq.obj.Columns(j+1).Type=1;sq.set_label(j+1,['Ancestry 1','Ancestry 2','Pearl ancestry'][j])
    lb.add_plot(f'[{wq.name}]{sq.name}!(1,2:4)',type=203);lb.group(True,0,2);lb.lt_exec('set %B -st 1;')
    for pl,col in zip(lb.plot_list(),['#0072B2','#E69F00','#009E73']):pl.color=col
    lb.axis('x').title='118 individuals ordered by sampling site';lb.axis('y').title='Ancestry proportion (K = 3)'
    lb.axis('x').set_limits(0,119);lb.axis('y').set_limits(0,1);lb.lt_exec('x.tickLabel=0;');nolab(lb)
    combine_pages([g1,g2],'Fig03_corrected118')

def simple_bars(name,cats,series,ylabel,colors,ymax=None):
    clean();wb=op.new_book();sh=wb[0];sh.from_list(0,cats);sh.obj.Columns(0).Type=4
    for j,(s,vals) in enumerate(series.items(),1):sh.from_list(j,vals);sh.set_label(j,s);sh.obj.Columns(j).Type=1
    g=op.new_graph(template='origin');gl=g[0];gl.add_plot(f'[{wb.name}]{sh.name}!(1,2:{len(series)+1})',type=203)
    if len(series)>1:gl.group(True,0,len(series)-1)
    for pl,(s,vals) in zip(gl.plot_list(),series.items()):pl.color=colors[s]
    gl.axis('y').title=ylabel;gl.axis('x').title='';gl.rescale()
    if ymax is not None:gl.axis('y').set_limits(0,ymax)
    if len(series)==1:nolab(gl)
    save(g,name)

def fig06():
    cats=['Pearl','Yangtze','Yellow','Huaihe']
    series=OrderedDict([('Deletion',[13.507230,18.251628,17.242585,17.515535]),('Duplication',[0.230888,1.510568,1.581108,1.890388])])
    simple_bars('Fig06_corrected118',cats,series,'Window event rate (%)',{'Deletion':'#D55E00','Duplication':'#56B4E9'},20)

def fig08():
    simple_bars('Fig08_corrected118',['Pearl','Yangtze','Yellow','Huaihe'],OrderedDict([('Mean F_ROH',[0.035159,0.302222,0.215802,0.214920])]),'Mean FROH',{'Mean F_ROH':'#0072B2'},0.35)

def fig09():
    clean();mat=pd.read_csv(EV/'82_FST_matrix_15sites_118.tsv',sep='\t',index_col=0)
    sites=[s for s in mat.index if s!='HSH-HC'];mat=mat.loc[sites,sites]
    co=pd.read_csv(OLD/'table1_sites.tsv',sep='\t');co={r['样点代码']:(r['经度 (°E)'],r['纬度 (°N)']) for _,r in co.iterrows() if r['样点代码'] in sites}
    def hav(a,b):
        lo1,la1=map(math.radians,co[a]);lo2,la2=map(math.radians,co[b]);h=math.sin((la2-la1)/2)**2+math.cos(la1)*math.cos(la2)*math.sin((lo2-lo1)/2)**2
        return 12742*math.asin(math.sqrt(h))
    rows=[]
    for i,a in enumerate(sites):
        for b in sites[i+1:]:
            ba,bb=SITE_BASIN[a],SITE_BASIN[b];typ='Pearl internal' if ba==bb=='Pearl' else ('North internal' if ba==bb else 'Pearl-North')
            rows.append((hav(a,b),mat.loc[a,b],typ))
    dd=pd.DataFrame(rows,columns=['geo','fst','type'])
    g1=op.new_graph(template='origin');g2=op.new_graph(template='origin');g3=op.new_graph(template='origin');la=g1[0];lb=g2[0];lc=g3[0]
    wb=op.new_book();sh=wb[0];c=0
    for typ,col in [('Pearl internal','#009E73'),('North internal','#56B4E9'),('Pearl-North','#D55E00')]:
        d=dd[dd.type==typ];sh.from_list(c,d.geo.tolist());sh.obj.Columns(c).Type=4;sh.from_list(c+1,d.fst.tolist());sh.obj.Columns(c+1).Type=1
        la.add_plot(f'[{wb.name}]{sh.name}!({c+1},{c+2})',type=201);la.plot_list()[-1].color=col;c+=2
    la.axis('x').title='Geographic distance (km)';la.axis('y').title='Pairwise FST';la.rescale();nolab(la)
    wb2=op.new_book();s2=wb2[0];rv=[0.886533,0.479893,0.886267,-0.478121759];labs=['Geography','Environment','Geo | Env','Env | Geo']
    s2.from_list(0,rv);s2.obj.Columns(0).Type=4;s2.from_list(1,labs);s2.obj.Columns(1).Type=1
    lb.add_plot(f'[{wb2.name}]{s2.name}!(1,2)',type=201);lb.plot_list()[-1].color='#0072B2';lb.rescale();lb.axis('x').title='(Partial) Mantel r';lb.axis('y').title='';lb.axis('x').set_limits(-0.6,1.0);nolab(lb)
    wb3=op.new_book();s3=wb3[0];comps=[('S',60.9473,'#0072B2'),('Sh',17.406,'#56B4E9'),('E',4.7586338,'#009E73'),('U',16.8878,'#DDDDDD')]
    s3.from_list(0,[x[0] for x in comps]);s3.obj.Columns(0).Type=4;s3.from_list(1,[x[1] for x in comps]);s3.obj.Columns(1).Type=1
    lc.add_plot(f'[{wb3.name}]{s3.name}!(1,2)',type=203);lc.plot_list()[0].color='#0072B2'
    lc.axis('y').set_limits(0,100);lc.axis('y').title='Adjusted variance (%)';lc.axis('x').title='';nolab(lc)
    combine_pages([g1,g2,g3],'Fig09_corrected14sites')

for fun in [fig03,fig06,fig08,fig09]:
    fun();print(fun.__name__,'completed')
op.lt_exec(f'save "{OUT/"赤眼鳟_修复图件.opju"}"')
print('saved to',OUT)
