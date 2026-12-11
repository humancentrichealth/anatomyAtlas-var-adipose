# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Register exact decoded depot vertices to the retained native adult somatic skin shell."""
from collections import defaultdict
from math import floor
import json
import author as a

def outer():
    f=a.native.inspect_leaf(a.BODY)['shells'][0]['triangles']
    return a.surface.mesh_surface(a.BODY)[:f]

def along_x(triangle,y,z):
    p,q,r=triangle
    ay,az=q[1]-p[1],q[2]-p[2]
    by,bz=r[1]-p[1],r[2]-p[2]
    py,pz=y-p[1],z-p[2]
    k=ay*bz-az*by
    if abs(k)<1.e-15:return None
    u=(py*bz-pz*by)/k
    v=(ay*pz-az*py)/k
    if u<0 or v<0 or u+v>1:return None
    return p[0]+(q[0]-p[0])*u+(r[0]-p[0])*v

def sample():
    ds=.018
    mesh=outer()
    buckets=defaultdict(list)
    for tri in mesh:
        _,ys,zs=zip(*tri)
        for i in range(floor(min(ys)/ds),floor(max(ys)/ds)+1):
            for j in range(floor(min(zs)/ds),floor(max(zs)/ds)+1):
                buckets[i,j].append(tri)
    def inside(p):
        x,y,z=p
        y+=.0000000121
        z+=.0000000119
        hits=[t for tri in buckets[floor(y/ds),floor(z/ds)] for t in [along_x(tri,y,z)] if t is not None]
        n=sum(t>x for t in hits)
        n0=sum(t<=x for t in hits)
        return n%2==1 and n0%2==1,min((abs(t-x) for t in hits),default=0.)
    out={}
    for leaf in sorted((a.RUN/'whole/raw/export/constituents').glob('*.10d')):
        points,faces=a.native.decode_geometry(leaf)
        reviewed=[(p,inside(p)) for p in points]
        bad=[p for p,(ok,_) in reviewed if not ok]
        lo,hi=tuple(map(min,zip(*points))),tuple(map(max,zip(*points)))
        out[leaf.stem]=dict(nativeSource=a.native.pin(leaf),boundsM=[lo,hi],
                            interiorVertexCount=len(points)-len(bad),exteriorVertexCount=len(bad),examinedNativeVertices=len(points),
                            firstExteriorWitnessesM=bad[:4],smallestLateralRaySkinClearanceM=min(v for _,(_,v) in reviewed))
        if bad:print(leaf.stem,len(bad),len(points),bad[0],flush=True)
    a.native.save(a.RUN/'body-containment.json',dict(chart='+X left, +Y superior, +Z anterior, metric, soles near Y=0',
       retainedBodySource=a.native.pin(a.BODY),retainedExactOuterTriangleCount=len(mesh),
       scope='Half-open lateral ray cast from all exact native vertices into the largest continuous oriented external female cutaneous shell. The registered body is independent of the selected depot primary and retains subject-neutral teaching dimensions.',
       parts=out))

if __name__=='__main__':sample()
