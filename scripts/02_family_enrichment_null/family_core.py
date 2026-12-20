"""Deterministic family attribution with the Fig.3 group decision preserved."""
import heapq
import numpy as np

def partition(frags):
    # (start,end,score,group,family_id,original_component_id)
    events=[]
    for i,(s,e,*_) in enumerate(frags):
        if e>s:events.extend([(s,1,i),(e,0,i)])
    events.sort();active=set();heap=[];out=[];j=0
    while j<len(events):
        x=events[j][0]
        while j<len(events) and events[j][0]==x:
            _,kind,i=events[j];j+=1
            if kind:
                active.add(i);s,e,score,g,f,c=frags[i];heapq.heappush(heap,(-score,-(e-s),i))
            else:active.discard(i)
        while heap and heap[0][2] not in active:heapq.heappop(heap)
        if not heap or j==len(events):continue
        priority=heap[0][:2];ties=[]
        while heap and heap[0][:2]==priority:
            q=heapq.heappop(heap)
            if q[2] in active:ties.append(q)
        for q in ties:heapq.heappush(heap,q)
        hits=[frags[q[2]] for q in ties];gs={q[3] for q in hits};fs={q[4] for q in hits}
        g=next(iter(gs)) if len(gs)==1 else 'ambiguous'
        fam=next(iter(fs)) if len(gs)==1 and len(fs)==1 else -1
        comps=tuple(sorted({q[5] for q in hits}));y=events[j][0]
        if out and out[-1][1]==x and out[-1][2:]==(g,fam,comps):out[-1]=(out[-1][0],y,g,fam,comps)
        else:out.append((x,y,g,fam,comps))
    return out

class SegmentIndex:
    def __init__(self,segments):
        self.segments=segments
        self.starts=np.array([s[0] for s in segments],dtype='i8');self.ends=np.array([s[1] for s in segments],dtype='i8')
    def count(self,s,e):
        lo=np.searchsorted(self.ends,s,side='right');hi=np.searchsorted(self.starts,e,side='left');d={}
        for a,b,g,f,c in self.segments[lo:hi]:d[f]=d.get(f,0)+min(b,e)-max(a,s)
        return d

def rank_eligible(rows,n=40):
    v=[r for r in rows if r['breadth']>=10 and r.get('superfamily')!='Caulimovirus']
    v.sort(key=lambda r:(-r['support_bp'],-r['n_records'],r['model_id']))
    return [r['model_id'] for r in v[:n]]

def representatives(rows,groups):
    out=[]
    for group in groups:
        v=[r for r in rows if r['display_group']==group and r['breadth']>=10 and r['support_bp']>0]
        v.sort(key=lambda r:(-r['support_bp'],-r['n_records'],r['model_id']))
        if len(v)<2:raise ValueError('Insufficient models in '+group)
        out.extend(r['model_id'] for r in v[:2])
    return out

def merged(v):
    out=[]
    for a,b in sorted(v):
        if out and a<=out[-1][1]:out[-1][1]=max(b,out[-1][1])
        else:out.append([a,b])
    return out

def union_overlap(v,s,e):
    a,b,c=v;k=np.searchsorted(b,s,side='right');j=np.searchsorted(a,e,side='left')
    if j<=k:return 0
    total=c[j]-c[k]-max(0,s-a[k])-max(0,b[j-1]-e)
    return int(total)
