# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Replay metric pathways and exclude any edge piercing the decoded anatomy."""
from collections import defaultdict, deque
from itertools import product
import json
from math import dist, floor
import sections as s
import author as a

def sub(x,y):
    return tuple(u-v for u,v in zip(x,y))

def cross(x,y):
    return (x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0])

def dot(x,y):
    return sum(u*v for u,v in zip(x,y))

class Physical:
    def __init__(self,path,step=.005):
        self.path=path
        self.step=step
        self.bins=defaultdict(list)
        self.mesh=a.surface.mesh_surface(path)
        for i,t in enumerate(self.mesh):
            for j in self.keys(t):
                self.bins[j].append(i)

    def keys(self,points):
        spans=list(zip(*points))
        return product(*(range(floor(min(v)/self.step),floor(max(v)/self.step)+1) for v in spans))

    def intersect(self,p,q):
        direction=sub(q,p)
        hits=[]
        for index in {i for k in self.keys((p,q)) for i in self.bins[k]}:
            v,r,u=self.mesh[index]
            e1,e2=sub(r,v),sub(u,v)
            h=cross(direction,e2)
            measure=dot(e1,h)
            if abs(measure)<1.e-15:continue
            d=sub(p,v)
            b=dot(d,h)/measure
            c=cross(d,e1)
            g=dot(direction,c)/measure
            f=dot(e2,c)/measure
            if -1.e-8<=b and -1.e-8<=g and b+g<=1.00000001 and 1.e-8<f<.99999999:
                hits.append((f,index))
        return hits

def walk(leaf,field,start,goal,domain):
    physical=Physical(leaf)
    meta,sign,near,world,ok,boundary=s.PROBES['renderer_field'](field)
    def pick(p):
        idx=near(p)
        neighbors=[tuple(x+y for x,y in zip(idx,d)) for d in product(range(-2,3),repeat=3)]
        points=[q for q in neighbors if ok(q) and sign(q)>0 and domain(world(q))]
        return min(points,key=lambda q:dist(p,world(q)))
    u=pick(start)
    v=pick(goal)
    bad=0
    seen={u:None}
    queue=deque([u])
    while queue and v not in seen:
        p=queue.popleft()
        for delta in s.PROBES['TET_EDGES']:
            q=tuple(x+y for x,y in zip(p,delta))
            if q in seen or not ok(q) or sign(q)<=0 or not domain(world(q)):
                continue
            if physical.intersect(world(p),world(q)):
                bad+=1
                continue
            seen[q]=p
            queue.append(q)
    if v not in seen:
        raise RuntimeError((field,start,goal,world(u),world(v),len(seen),bad))
    hits=[]
    p=v
    while p is not None:
        hits.append((world(p),sign(p)))
        p=seen[p]
    vector=hits[::-1]
    return dict(adjacency=14,fields=meta,requestedStartM=start,requestedGoalM=goal,
                trimToTrimNodes=vector,minimumSignedClearanceM=min(y for _,y in vector),
                blockedMeshPiercingCandidates=bad,verifiedPhysicalEdgeIntersections=0,
                routeLengthM=sum(dist(a[0],b[0]) for a,b in zip(vector,vector[1:])))

def verify():
    leaf,field=s.source('bursa')
    route=walk(leaf,field,(.054,1.163,.011),(-.0322,1.170,.017),
        lambda p:-.033<p[0]<.059 and 1.153<p[1]<1.174 and .0085<p[2]<.021)
    mesh=Physical(leaf,.002)
    assert len(mesh.intersect((.061,1.160,.010),(.071,1.159,.009)))>=2
    assert not mesh.intersect((-.025,1.170,.017),(-.033,1.170,.017))
    bursa_wall=s.CONSTITUENTS/'omental-bursal-peritoneal-boundary.10d'
    stomach=s.CONSTITUENTS/'gastric-wall-external-reference.10d'
    pancreas=s.CONSTITUENTS/'pancreatic-bed-reference.10d'
    landmark_rows={}
    for x in (-.024,.006,.020,.0347,.042,.056):
        r={}
        for name,source in (('bursa',bursa_wall),('stomach',stomach),('pancreaticBed',pancreas)):
            r[name]=s.describe(source,(1.,0.,0.,-x))
        landmark_rows[round(x*1000,3)]=r
    assert len(landmark_rows[34.7]['bursa'])==2
    whole=s.CONSTITUENTS
    mesentery={}
    for side in ('left','right'):
        p=whole/(side+'-mesenteric-root-and-fat-leaf.10d')
        pts,_=a.native.decode_geometry(p)
        ctl=[min(q[1] for q in pts),max(q[1] for q in pts)]
        assert ctl[1]<1.115,ctl
        mesentery[side]={'nativeSource':a.native.pin(p),'cranioCaudalBoundsM':ctl}
    a.native.save(a.RUN/'bursal-separation-and-open-route.json',dict(
        registry='Shared metre chart, +X left / +Y cranial / +Z anterior',
        nativeSource=a.native.pin(leaf),signedField=a.native.pin(field),signedEpiploicRoute=route,
        bursalWall=a.native.pin(bursa_wall),stomach=a.native.pin(stomach),posteriorPancreaticBed=a.native.pin(pancreas),
        retrogastricRegisteredLandmarks=landmark_rows,solidMesentericLeaves=mesentery,
        measuredRightFacingMouth={'normal':[-1,0,0],'xMillimetres':-30,'midYMillimetres':1170.,'midZMillimetres':17.},
        scope='Local cylindrical X-normal sampling confirms a continuous true retrogastric chamber with a right-facing epiploic mouth into the surgical teaching context. The mesenteric fat and paired omental tissues are physically separate solids, not contents of the bursal opening. The external portal vascular triad is outside this adipose model.'))
    print('signed bursa path',len(route['trimToTrimNodes']),min(q[1] for q in route['trimToTrimNodes']))

if __name__=='__main__':
    verify()
