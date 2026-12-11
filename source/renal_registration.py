# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Test each actual selected local fat trim, contour and excision in the untouched fat."""
from collections import defaultdict
from math import floor
import author as a
import body_reference as ref
import routes as r
import sections as s

def run():
    verified={}
    for side in ('left','right'):
        original=s.CONSTITUENTS/(side+'-perirenal-fat.10d')
        whole=r.Physical(original,.003)
        context=s.source(side+'-perirenal-context-with-fascia-posterior-excision')[0]
        fascia=s.CONSTITUENTS/(side+'-perirenal-gerota-fascia.10d')
        renal=s.CONSTITUENTS/(side+'-kidney.10d')
        targets={'originalTrim':s.source(side+'-perirenal-posterior-trim-intact')[0],
                 'trimmedDissection':s.source(side+'-perirenal-posterior-trim-dissection')[0],
                 'removedVolume':s.source(side+'-perirenal-posterior-trim-dissection')[0].with_name('removed-perirenal-fat.10d'),
                 'broaderRemovedVolume':context.with_name('removed-perirenal-fat.10d')}
        table={}
        for kind,leaf in targets.items():
            points,faces=a.native.decode_geometry(leaf)
            excised=[]
            for point in points:
                x,y,z=point
                y+=.000000011
                z+=.000000012
                hits=whole.intersect((x,y,z),(.095,y,z))
                if len(hits)%2!=1:
                    excised.append(point)
            edges={tuple(sorted((j,k))) for t in faces for j,k in zip(t,t[1:]+t[:1])}
            crossings=sum(bool(whole.intersect(points[j],points[k])) for j,k in edges)
            table[kind]=dict(source=a.native.pin(leaf),interiorVertices=len(points)-len(excised),allVertices=len(points),
                             noncontainedVertexSamplesM=excised[:12],cutEdgesCrossingPrimaryFatBoundary=crossings)
            print(side,kind,len(points)-len(excised),len(points),crossings,flush=True)
            assert not excised and crossings==0,(side,kind,len(excised),crossings)
        verified[side]=dict(unmodifiedOriginalFat=a.native.pin(original),unmodifiedRenalFascia=a.native.pin(fascia),
                            unmodifiedNativeKidney=a.native.pin(renal),fullNativeDissectionContext=a.native.pin(context),verified=table)
    a.native.save(a.RUN/'posterior-trim-occupancy-registration.json',dict(sides=verified,method='Every native vertex must remain inside the unchanged primary fat shell by full forward ray parity, and every unique candidate native edge must miss the original tissue boundary.'))

if __name__=='__main__':
    run()
