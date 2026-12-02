import os,json,math,statistics

def med(a): return statistics.median(a) if a else 0.0

def lin(x,y):
 n=len(x)
 if n<2:return 0.0,med(y)
 mx=sum(x)/n; my=sum(y)/n
 d=sum((z-mx)**2 for z in x)
 if d<=1e-12:return 0.0,my
 s=sum((z-mx)*(q-my) for z,q in zip(x,y))/d
 return s,my-s*mx

def classify(d):
 t=d['timestamps'];v=d['values']; n=len(t)
 # Locate a distinct low floor by the largest multiplicative gap.
 sv=sorted(v); j=max(range(n-1),key=lambda i:sv[i+1]/sv[i]) if n>1 else 0
 gap=sv[j+1]/sv[j] if n>1 and sv[j]>0 else 1
 floor=(sv[j]*sv[j+1])**.5 if n>1 else 0
 if gap<1.8: floor=0
 active=[(x,y) for x,y in zip(t,v) if floor==0 or y>floor]
 if len(active)<15 or active[-1][0]-active[0][0]<14:
  return {'label':'insufficient_data','onset_time':None}
 # One-day-ish time bins make dense end logging and isolated glitches harmless.
 span=active[-1][0]-active[0][0]; bw=max(0.75,min(8.0,span/80.0))
 bins={}
 for x,y in active:
  q=math.floor((x-active[0][0])/bw)
  bins.setdefault(q,[]).append((x,y))
 z=[]
 for q,a in sorted(bins.items()): z.append((med([x for x,y in a]),med([y for x,y in a])))
 if len(z)<10: return {'label':'insufficient_data','onset_time':None}
 x=[a for a,b in z]; y=[b for a,b in z]
 def confirmed(q):
  pre=[a for a,b in active if a<q]; post=[a for a,b in active if a>=q]
  return len(pre)>=6 and pre[-1]-pre[0]>=10 and len(post)>=7 and post[-1]-post[0]>=14
 # robust global level summaries
 m=max(3,len(y)//5); base=med(y[:m]); ending=med(y[-m:]); peak=max(y)
 scale=max(abs(base)*0.04, statistics.median([abs(y[i]-med(y[max(0,i-2):min(len(y),i+3)])) for i in range(len(y))])*3, 1e-12)
 elev=peak-base
 # A rounded peak followed by return toward the earlier regime is a spike.
 spike_on=None
 if elev>max(scale*3,abs(base)*0.25) and abs(ending-base)<max(elev*0.45,scale*3):
  th=base+0.45*elev
  for i in range(len(y)-2):
   if sum(q>=th for q in y[i:i+3])>=2:
    # require a later lower regime, so a rise ending high is not a spike
    if x[i]-x[0] > span*0.15 and med(y[min(len(y)-3,i+3):]) < base+0.75*elev:
     spike_on=x[i]; break
 # Piecewise change search. Scores use fitted slopes and level separation.
 best_step=None; best_rise=None; best_gain=-1
 xs=x
 for k in range(6,len(y)-6):
  if x[k]-x[0]<10 or x[-1]-x[k]<14: continue
  a,b=y[:k],y[k:]; xa,xb=x[:k],x[k:]
  sa,ia=lin(xa,a); sb,ib=lin(xb,b)
  pred=[sa*q+ia for q in xa]+[sb*q+ib for q in xb]
  err=sum((q-r)**2 for q,r in zip(y,pred))
  sg,ig=lin(xs,y); baseerr=sum((q-(sg*r+ig))**2 for q,r in zip(y,xs))
  gain=baseerr-err
  # fitted jump at the boundary
  jump=(sb*x[k]+ib)-(sa*x[k]+ia)
  noise=max(scale,abs(base)*0.03)
  if gain>best_gain: best_gain=gain; best_step=(k,jump,sa,sb,gain)
  # accelerated positive trend: post slope materially exceeds pre slope
  if sb>max(sa+noise/max(span,1),0) and sb>0 and gain>0:
   if best_rise is None or gain>best_rise[4]: best_rise=(k,jump,sa,sb,gain)
 # Decide spike first, then step/rise based on shape.
 if spike_on is not None and confirmed(spike_on):
  return {'label':'spike_recovery','onset_time':float(spike_on)}
 # Strong persistent slope through the end is a sustained rise.
 sg,ig=lin(x,y)
 trend=ending-base
 if best_step:
  k,jump,sa,sb,gain=best_step
  # step: persistent level offset with near-flat post segment
  if confirmed(x[k]) and ending>base+max(abs(base)*0.05,scale*2) and jump>max(abs(base)*0.10,scale*2) and abs(sb)*min(span,20)<max(jump*1.5,scale*4):
   pre=med(y[:k]); th=pre+max(abs(pre)*0.10,scale*2)
   q=k
   while q<len(y)-2 and sum(a>=th for a in y[q:q+3])<2:q+=1
   return {'label':'step_stable','onset_time':float(x[min(q,len(x)-1)])}
 # For a rising baseline, use the first sustained departure from its early regime.
 if best_rise and confirmed(x[best_rise[0]]) and trend>max(abs(base)*0.25,scale*4) and sg>0:
  early=med(y[:max(6,len(y)//3)]); th=early+max(abs(early)*0.14,scale*2)
  for q in range(2,len(y)-3):
   if sum(a>=th for a in y[q:q+3])>=3 and med(y[q:q+4])>early+max(abs(early)*0.12,scale*1.5):
    return {'label':'sustained_rise','onset_time':float(x[q])}
  k=best_rise[0]
  return {'label':'sustained_rise','onset_time':float(x[k])}
 # A/B passed: detect a clear short elevated tail (rule C) from raw readings.
 av=[q for q,r in active]; vv=[r for q,r in active]
 for mtail in range(2,6):
  if len(vv)<=mtail+5: continue
  i=len(vv)-mtail; pre=med(vv[max(0,i-10):i]); q=med(vv[i:])
  if q>pre+max(abs(pre)*0.25,scale*2) and av[-1]-(av[i-1]+av[i])/2<7:
   return {'label':'insufficient_data','onset_time':None}
 # The binned check covers tails with a few widely spaced active readings.
 for mtail in range(2,6):
  if len(y)<=mtail+3: continue
  q=med(y[-mtail:]); pre=med(y[:-mtail])
  if q>pre+max(abs(pre)*0.25,scale*3):
   mid=(x[-mtail-1]+x[-mtail])/2
   if x[-1]-mid<7:
    return {'label':'insufficient_data','onset_time':None}
 return {'label':'no_change','onset_time':None}

def main():
 inp=os.environ.get('MAKEFUN_INPUT_DIR','/input'); out=os.environ.get('MAKEFUN_OUTPUT_DIR','/output')
 os.makedirs(out,exist_ok=True)
 for fn in os.listdir(inp):
  if not fn.endswith('.in'): continue
  try:
   with open(os.path.join(inp,fn),encoding='utf-8') as f:d=json.load(f)
   r=classify(d)
  except Exception:
   r={'label':'insufficient_data','onset_time':None}
  with open(os.path.join(out,fn[:-3]+'.out'),'w',encoding='utf-8') as f: json.dump(r,f,separators=(',',':'))
if __name__=='__main__': main()
