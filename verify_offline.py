import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
 os.environ[k]='1'
import numpy as np,pandas as pd

def vec(s):
 return np.fromstring(str(s).strip('[]()').lower().replace('false','0').replace('true','1'),sep=',')
def nu(c):return 1.76-1.61/np.pi*np.arctan(.531*c)
def fit(A,y,w):
 z=np.sqrt(np.asarray(w))
 return np.linalg.lstsq(A*z[:,None],y*z,rcond=None)[0]
def arrays(folder,r):
 def read(k):
  arg=folder(str(r.source_id),k) if callable(folder) else folder/(str(r.source_id)+'_'+k+'.csv')
  return pd.read_csv(arg,dtype={'source_id':str,'transit_id':str})
 a=read('iad')
 b=read('phot')
 assert a.source_id.eq(str(r.source_id)).all()and b.source_id.eq(str(r.source_id)).all()
 # Each catalogue observation must retain its own transit key.
 b=b[['transit_id','bp_mag','rp_mag','g_mag','bp_flux_over_error','rp_flux_over_error']].rename(columns={'g_mag':'G'})
 v=a.merge(b,on='transit_id',validate='one_to_one')
 v['col']=v.bp_mag-v.rp_mag
 v=v[(v.bp_flux_over_error>30)&(v.rp_flux_over_error>30)&(abs(v.col-r.c)<.91)&np.isfinite(v.G+v.col)]
 rows=[];j=0
 for z in v.itertuples():
  tt,sc,y,e,m,cf,gate=map(vec,[z.obs_time_tcb,z.scan_pos_angle,z.centroid_pos_al,z.centroid_pos_error_al,z.used_by_agis_al,z.colour_factor_al,z.gates])
  ok=(m==1)&(e>0)&np.isfinite(tt+sc+y+e+cf+gate)
  ok[0]=False
  if ok.sum()<4:continue
  t=((tt+z.obs_time_bary_corr)/8.64e13-2739.375)/365.25
  si=np.sin(np.deg2rad(sc));co=np.cos(np.deg2rad(sc))
  ones=np.ones(len(tt))
  rows.append(np.column_stack([j*ones,np.arange(len(tt)),gate,t,si,co,z.parallax_factor_al*ones,cf,y,e,z.col*ones,z.G*ones])[ok])
  j+=1
 if not rows:return None
 return np.vstack(rows).T
def prep(x,floor=.03):
 j,ccd,gate,t,si,co,p,cf,y,e,col,g=x
 j=j.astype(int);wt=e**(-2)
 sw=np.bincount(j,weights=wt)
 avg=lambda v:np.bincount(j,weights=wt*v)/sw
 C=avg(cf);a=avg(si);b=avg(co);dt=avg(t)
 A=np.column_stack([a,b,avg(p),a*dt,b*dt,C])
 # The sign of the fixed pseudocolour coefficient is irrelevant as a nuisance parameter.
 ybar=avg(y);dnu=nu(avg(col));dnu-=dnu.mean();G=avg(g)
 w=1/(1/sw+floor**2)
 L=np.linalg.pinv(A*np.sqrt(w)[:,None])*np.sqrt(w)[None,:]
 coef=L@ybar
 res=ybar-A@coef
 # Centroids in the same transit share a sky position. Keep the small scan angle differences.
 yd=y-(si*coef[0]+co*coef[1]+(si*coef[3]+co*coef[4])*t)
 yd-=avg(yd)[j]
 cd=cf-C[j]
 c2=np.bincount(j,weights=wt*cd**2)
 cy=np.bincount(j,weights=wt*cd*yd)
 fracgate=np.bincount(j,weights=wt*gate)/sw
 return A,w,L,res,coef,dnu,G,c2,cy,fracgate
def stats(d,delta=None):
 A,w,L,res,coef,dnu,G,c2,cy,gate=d
 C=A[:,-1];z=dnu if delta is None else delta
 x=z-np.average(z,weights=c2)
 cross=x@cy
 info=c2@(x*x)
 v=C*z;h=L@v
 y=v-A@h
 numer=(w*y)@res;denom=(w*y)@y
 return np.array([cross,info,numer,denom,h[2]*1.e3,np.sqrt(np.mean(y*y))*1.e3])

def jack(X):
 a=X.sum(axis=0)
 def calc(t):return t[...,::2]/t[...,1::2]
 j=calc(a[None,:]-X)
 return calc(a),j.std(axis=0)*np.sqrt(len(X)-1)
def parimpact(g,dpi):
 A=np.column_stack([g.pR,np.ones(len(g))]);w=1./(g.ep**2+g.epR**2)
 b=fit(A,dpi*1.e-3,w);c=fit(A[:,:1],dpi*1.e-3,w)
 return np.array([b[0]*73.24,b[1]*1000,c[0]*73.24,np.sqrt(np.mean(dpi**2)),np.mean(dpi)])

import zipfile,io,hashlib
from pathlib import Path
import json
def check_hashes(root):
 h=json.loads((root/'hashes.json').read_bytes())
 for k,v in h.items():
  if hashlib.sha256((root/k).read_bytes()).hexdigest()!=v:raise ValueError(k)
 return len(h)
def anchors(root):
 z=pd.read_csv(root/'R21_links.csv',dtype={'source_id':str},keep_default_na=False)
 v=pd.read_csv(root/'DR4_source.csv',dtype={'source_id':str})
 assert len(z)==len(v)==z.name.nunique()==z.source_id.nunique()==v.source_id.nunique()==74
 d=z.merge(v,on='source_id',validate='one_to_one').copy()
 d['g']=d.phot_g_mean_mag;d['c']=d.bp_rp;d['plx']=d.parallax;d['ep']=d.parallax_error
 d['mp']=d.ipd_frac_multi_peak;d['sep']=np.hypot((d.ra-d.psr_ra)*np.cos(np.deg2rad(d.dec)),d.dec-d.psr_dec)*3600
 assert len(d)==74 and d.phot_variable_best_class.eq('CEP').all()
 ok=(d.ruwe<1.4)&(d.astrometry_origin=='all_source_astrometry')&(d.astrometric_params==95)&d.flag.eq('')&(d.sep<1.2)&(d.mp.fillna(0)<=1)
 d['use']=ok;d['batch']=np.select([d.g<7.5,d.g<9.0],[1,2],3)
 slim=['name','source_id','g','c','logP','flag','pR','epR','plx','ep','tentative_parallax_bias','mp','sep','ruwe','astrometry_origin','astrometric_params','use','batch']
 q=d[slim].sort_values('g').reset_index(drop=True)
 assert sum(ok)==52
 return q,q[q.use].reset_index(drop=True)
def archive(root,t):
 streams={};exp={'iad':'EPOCH_ASTROMETRY','phot':'EPOCH_PHOTOMETRY'}
 for k,key in exp.items():
  expected={f'{key}_Gaia_DR4_{sid}.csv':sid for sid in t.source_id}
  for path in sorted(root.glob(f'af*_{k}.zip')):
   with zipfile.ZipFile(path) as z:
    for n in z.namelist():
     if not n.lower().endswith('.csv'):continue
     s=expected.pop(n)
     streams[s,k]=z.read(n)
  assert not expected
 return lambda sid,k:io.BytesIO(streams[sid,k])
def gate_test(d,bright=False,vim=False):
 A,w,L,res,coef,dnu,G,c2,cy,gate=d
 C=A[:,-1];g=np.rint(gate).astype(int);b=G-G.mean()
 cat=np.eye(len(np.unique(g)))[np.unique(g,return_inverse=True)[1]]
 # One constant chromatic term per gate within each star, plus optional brightness response.
 Q=np.column_stack([cat,b,b*b]) if bright else cat
 x=dnu-Q@fit(Q,dnu,c2)
 M=np.column_stack([A,cat[:,1:],cat[:,1:]*C[:,None]])
 if bright:M=np.column_stack([M,b,b*b,b*C,b*b*C])
 if vim:
  rho=10**(.4*b)-1.
  M=np.column_stack([M,rho[:,None]*A[:,:2]])
 v=C*dnu
 y=v-M@fit(M,v,w)
 return np.array([x@cy,c2@(x*x),(y*w)@res,(y*w)@y])
def trials(rows,D,nr=499):
 rng=np.random.default_rng(81412)
 null=np.zeros((nr,4))
 fake=[]
 for x,d in zip(rows,D):
  n=len(d[1]);q=d[5];j=x[0].astype(int)
  for b in range(nr):
   order=rng.permutation(n)
   if b==0:
    # Shuffle observed colours among the visits of that star.
    # Carry every CCD through a fresh fit after adding a known angular displacement.
    y=x.copy()
    i=np.unique(j,return_index=True)[1]
    y[10]=x[10,i][order][j]
    y[8]+=0.75*x[7]*q[order][j]
    fake.append(stats(prep(y))[:4])
   null[b]+=stats(d,q[order])[:4]
 coeff=null[:,::2]/null[:,1::2]
 measured=jack(np.array([stats(d)[:4] for d in D]))[0]
 injected,err=jack(np.array(fake))
 return dict(trials=nr,seed=81412,median=np.median(coeff,axis=0).tolist(),sd=coeff.std(axis=0).tolist(),absolute_exceedances=np.sum(abs(coeff)>=abs(measured),axis=0).tolist(),injected=0.75,fit=injected.tolist(),jackknife=err.tolist(),background_fit=coeff[0].tolist()),coeff
def duo(T):
 t=np.asarray(T)
 a,b=jack(t)
 leave=t.sum(0)[None,:]-t
 gap=leave[:,0]/leave[:,1]-leave[:,2]/leave[:,3]
 return dict(within=float(a[0]),within_jk=float(b[0]),between=float(a[1]),between_jk=float(b[1]),paired_difference=float(a[0]-a[1]),paired_jk=float(gap.std()*np.sqrt(len(t)-1)))
def result(t,rows,D):
 X=np.array([stats(a)for a in D])
 K=X[:,:4];s=duo(K)
 # Calibration uses CCD contrasts only. No between-visit fit is used in predicting the correction.
 col=s['within']
 delta=-col*X[:,4]
 leave=K.sum(0)[None,:]-K
 cross=-leave[:,0]/leave[:,1]*X[:,4]
 post=[];pre=[];D0=[];Y=[];YC=[]
 for i,d in enumerate(D):
  A,w,L,res,coef,dnu,G,c2,cy,gate=d
  v=A[:,-1]*dnu
  z=v-A@(L@v)
  post.append(np.sum(w*(res-col*z)**2));pre.append(np.sum(w*res**2))
  Y.append(np.std(res)*1e3);YC.append(np.std(res-col*z)*1e3)
  D0.append([len(w),int(rows[i].shape[1]),coef[2],1000*(coef[2]-t.plx.iloc[i]),np.std(dnu),np.std(G),len(np.unique(np.rint(gate)))])
 a=t[['source_id','name','batch','g','c','pR','epR','plx','ep','tentative_parallax_bias']].copy()
 a[['visits','ccds','refit_mas','refit_minus_DR4_uas','nu_sd','g_sd','gate_count']]=np.array(D0)
 for k in ['visits','ccds','gate_count']:a[k]=a[k].astype(int)
 a['within']=K[:,0]/K[:,1];a['between']=K[:,2]/K[:,3]
 a['D_unit_uas']=X[:,4];a['D_model_uas']=delta;a['D_heldout_uas']=cross
 a['D_over_formal']=delta/(1.e3*a.ep);a['rms_template_uas']=X[:,5]
 a['rms_raw_uas']=Y;a['rms_corrected_uas']=YC
 a['relative_weighted_sse']=np.asarray(post)/np.asarray(pre)
 a['info_within']=K[:,1];a['info_between']=K[:,3]
 sens=[parimpact(t,q) for q in [delta,cross,-s['between']*X[:,4]]]
 rng=[]
 for j in range(len(t)):
  keep=np.arange(len(t))!=j
  sub=t.loc[keep]
  rng.append(parimpact(sub,(-leave[j,0]/leave[j,1])*X[keep,4]))
 sigma=np.asarray(rng).std(0)*np.sqrt(len(t)-1)
 h=dict(zip(['floating_intercept_scale_kmsMpc','intercept_uas','fixed_intercept_scale_kmsMpc','rms_uas','mean_uas'],[dict(primary=float(u),jackknife=float(e),heldout=float(v),between_scaled=float(y)) for u,e,v,y in zip(sens[0],sigma,sens[1],sens[2])]))
 def scale(d,floor):
  X2=np.array([stats(prep(x,floor))for x in rows]);v=-col*X2[:,4]
  return dict(floor_mas=floor,rms_uas=float(np.sqrt(np.mean(v**2))),correlation=float(np.corrcoef(delta,v)[0,1]),max_abs_change_uas=float(np.max(abs(delta-v))))
 out=dict(stars=len(t),visits=int(a.visits.sum()),ccds=int(a.ccds.sum()),estimate=s,gate_adjusted=duo([gate_test(d)for d in D]),gate_and_magnitude=duo([gate_test(d,True)for d in D]),gate_and_vim=duo([gate_test(d,vim=True)for d in D]),by_batch={str(b):duo(K[g.index])for b,g in t.groupby('batch')},within_negative=int((a.within<0).sum()),between_negative=int((a.between<0).sum()),improved=int((a.relative_weighted_sse<1).sum()),weighted_sse_ratio=float(sum(post)/sum(pre)),n_greater_than_formal=int((abs(a.D_over_formal)>1).sum()),median_abs_refit_minus_DR4_uas=float(np.median(abs(a.refit_minus_DR4_uas))),max_abs_refit_minus_DR4_uas=float(np.max(abs(a.refit_minus_DR4_uas))),range_uas=[float(delta.min()),float(delta.max())],projection=h,weight_sensitivity=[scale(D,x)for x in (0.,.08)])
 return a,out

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
ink='#172c42';blue='#165991';teal='#087568';red='#bb4e32';muted='#465e70'
def style(ax):
 for side,sp in ax.spines.items():
  sp.set_visible(side in ('bottom','left'));sp.set_color('#afbdc7')
 ax.grid(axis='y',color='#d9e3eb',alpha=.8,lw=.6)
 ax.tick_params(labelsize=9.0,colors=muted)
 ax.set_axisbelow(True)
def plot(q,R,null,out):
 plt.rcParams.update({'font.size':10,'font.family':'DejaVu Sans','axes.labelcolor':ink,'text.color':ink,'axes.titlesize':12,'axes.titleweight':'bold','axes.titlelocation':'left','axes.titlepad':11})
 fig=plt.figure(figsize=(12,7.3),facecolor='white')
 gs=fig.add_gridspec(2,2,left=.09,right=.965,top=.81,bottom=.15,wspace=.31,hspace=.6)
 a,b,c,d=[fig.add_subplot(g)for g in gs]
 for ax in (a,b,c,d):style(ax)
 fig.text(.055,.939,'Cepheid colour changes leave a measurable signal in Gaia positions',weight='bold',size=17)
 fig.text(.055,.892,f"{R['stars']} HST calibrators   /   {R['visits']:,} Gaia DR4 transits   /   {R['ccds']:,} along-scan CCD measurements",color=muted,size=11)
 for ax,key,col,title in [(a,'within',blue,'Within a transit'),(b,'between',teal,'Between transits')]:
  ax.axhline(0,color=ink,lw=.85)
  s,e=R['estimate'][key],R['estimate'][key+'_jk']
  ax.axhspan(s-e,s+e,color=col,alpha=.16)
  ax.axhline(s,color=col,ls='--',lw=1.2)
  ax.scatter(q.g,q[key],s=28,c=col,edgecolor='white',linewidth=.6,zorder=3)
  ax.set(xlabel='Mean G magnitude',ylabel='Response coefficient',ylim=(min(-1.3,1.08*q[key].min()),max(.19,1.12*q[key].max())))
  ax.set_title(title+'    '+f'{s:+.3f} ± {e:.3f}')
 tests=[('estimate','Primary'),('gate_adjusted','Gate'),('gate_and_vim','Gate + motion'),('gate_and_magnitude','Gate + G, G²')]
 for j,(key,col) in enumerate([('within',blue),('between',teal)]):
  c.errorbar([R[k][key]for k,_ in tests],np.arange(len(tests))+(.09 if j else -.09),xerr=[R[k][key+'_jk']for k,_ in tests],fmt='o',ms=5,capsize=2,color=col)
 c.set(yticks=np.arange(4),yticklabels=[s for _,s in tests],xlabel='Response coefficient',ylim=(3.42,-.45))
 c.set_title('Sensitivity to other fitted terms')
 c.axvline(0,color=ink,lw=.8);c.set_xlim(right=.06)
 # Display the two estimators as a pair rather than as independent experiments.
 d.scatter(null[:,0],null[:,1],s=11,alpha=.37,c=muted,edgecolor='none')
 d.axvline(0,color=muted,lw=.6,ls=':');d.axhline(0,color=muted,lw=.6,ls=':')
 for j,(label,x,y,col,m) in enumerate([('Observed',R['estimate']['within'],R['estimate']['between'],blue,'o'),('Injected',*R['control']['fit'],red,'D')]):
  d.scatter(x,y,c=col,s=54,marker=m,zorder=3)
  d.annotate(label,(x,y),xytext=((9,7)if not j else(-9,-5)),ha='left'if not j else'right',textcoords='offset points',color=col,fontsize=9)
 d.margins(.13,.18);d.set(xlabel='Within-transit response',ylabel='Between-transit response')
 d.set_title(f"{len(null)} colour permutations and one injection")
 fig.text(.055,.048,'Points above represent stars. Bands and error bars show one star-jackknife standard error. Grey points at right show shuffled colours.',color=muted,fontsize=9.5)
 fig.savefig(out/'response.png',dpi=155,facecolor='white');plt.close(fig)
 fig,axes=plt.subplots(1,2,figsize=(11.8,8.85))
 fig.subplots_adjust(left=.117,right=.956,wspace=.38,bottom=.132,top=.837)
 fig.text(.055,.938,'The estimated parallax shift changes sign from star to star',weight='bold',size=17)
 fig.text(.055,.896,'Six-parameter fit to matched transits. These model estimates depend on the assumed colour response and the observed scan angles.',size=10.6,color=muted)
 size=(len(q)+1)//2
 lim=max(abs(q.D_model_uas).max(),1000*q.ep.max(),abs(q.D_heldout_uas).max())*1.14
 for j,ax in enumerate(axes):
  style(ax)
  t=q.iloc[j*size:(j+1)*size]
  y=np.arange(len(t))
  ax.axvline(0,color=ink,lw=.8)
  ax.hlines(y,-1.e3*t.ep,1.e3*t.ep,lw=3,color='#bdcbd5',zorder=2)
  ax.hlines(y,0,t.D_model_uas,lw=1.4,color=blue,zorder=3)
  ax.scatter(t.D_model_uas,y,s=24,color=blue,zorder=4)
  ax.scatter(t.D_heldout_uas,y,s=25,marker='|',color=red,zorder=5)
  ax.set(yticks=y,yticklabels=t.name.tolist(),ylim=(len(t)-.25,-.75),xlabel='Fitted parallax change (microarcseconds)',xlim=(-lim,lim))
  ax.tick_params(axis='y',labelsize=8.5)
  ax.set_title(f'Mean G from {t.g.min():.2f} to {t.g.max():.2f}')
 fig.legend(handles=[Line2D([0],[0],color='#bdcbd5',lw=4,label='DR4 formal uncertainty about zero (±1 sigma)'),Line2D([0],[0],color=blue,marker='o',lw=1,label='Model shift'),Line2D([0],[0],color=red,marker='|',lw=0,label='Calibration omitting this star')],frameon=False,ncol=3,loc='lower center',bbox_to_anchor=(.5,.04),fontsize=9.4)
 fig.savefig(out/'projection.png',dpi=155,facecolor='white');plt.close(fig)

def verify_projection_table(q,root):
 rows=(root/'riess_rows.txt').read_text('utf8').splitlines()
 assert len(rows)==len(q)==74
 for line in rows:
  cells=[v.strip()for v in line.split('&')]
  name,c,flag=cells[0].partition('$')
  t=q.loc[q.name==name]
  assert len(t)==1
  r=t.iloc[0]
  assert r.flag=={'':'','^*$':'f','^*$$^*$':'g','^e$':'h'}[flag]
  assert (r.logP,r.pR,r.epR)==tuple(float(cells[k]) for k in [1,11,12])
def main(root,out):
 count=check_hashes(root)
 q,t=anchors(root)
 verify_projection_table(q,root)
 files=archive(root,t)
 rows=[arrays(files,r) for r in t.itertuples()]
 assert all(x is not None and x[0,-1]>=17 for x in rows)
 D=[prep(x)for x in rows];a,R=result(t,rows,D)
 control,null=trials(rows,D);R['control']=control
 out.mkdir(parents=True,exist_ok=True)
 q.to_csv(out/'selection.csv',index=False)
 a.to_csv(out/'anchors.csv',index=False)
 pd.DataFrame(null,columns=['within','between']).to_csv(out/'permutations.csv',index=False)
 (out/'results.json').write_text(json.dumps(R,sort_keys=True,allow_nan=False,indent=2)+'\n','ascii')
 plot(a,R,null,out)
 print('Verified',count,'inputs.',R['stars'],'anchors,',R['visits'],'transits,',R['ccds'],'CCDs.')
 print('CCD and transit response:',round(R['estimate']['within'],5),round(R['estimate']['between'],5))
 print('Null counts',control['absolute_exceedances'],'injection',np.round(control['fit'],5).tolist())
if __name__=='__main__':
 P=Path(__file__).resolve().parent
 main(P/'input',P/'replay')
