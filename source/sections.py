# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Registered anatomical planes and exact signed centroid acceptance."""
import inspect
import json
from math import cos, sin, tau, sqrt
from pathlib import Path
import runpy
from struct import pack, unpack
import sys

import author as a

PROBES=runpy.run_path(str(a.PROD/'anatomy-wave76/dig-full-bowel-tract-r3/supervisor/independent-cap-centroids.py'))
DIAG={
    'coronal-whole-body-subcutaneous-and-visceral-depots':(0.,0.,1.,.021),
    'axial-abdominal-camper-scarpa-omental-perirenal':(0.,1.,0.,-1.092),
    'sagittal-epicardial-omental-gluteofemoral-strata':(1.,0.,0.,-.0355),
}
CONSTITUENTS=a.RUN/'whole/raw/export/constituents'

def all_cuts():
    for name,plane in DIAG.items():
        yield name,'whole',plane,None
    yield 'sagittal-retrogastric-bursal-recess-companion','bursa',(1.,0.,0.,-.0347),'bursa'
    yield 'parasagittal-gluteal-femoral-and-mammary-companion','whole',(1.,0.,0.,-.0741),None
    yield 'axial-anterior-wall-camper-scarpa-deep-interface','whole',(0.,1.,0.,-1.0282),None
    for side,sgn in (('left',1),('right',-1)):
        for kind,y in [('perirenal',1098+sgn*9),('scarpa',1028.2)]:
            plane=(0.,1.,0.,-y*.001)
            fullname=side+'-'+kind
            yield f'axial-{fullname}-intact-depot',fullname+'-intact',plane,None
            if kind=='perirenal':
                yield f'axial-{fullname}-coarse-failed-dissection',fullname+'-dissection',plane,None
                yield f'axial-{fullname}-fascia-kidney-preserved-excision-control',fullname+'-context-with-fascia-posterior-excision',plane,None
                yield f'axial-{fullname}-intact-posterior-trim-tissue',fullname+'-posterior-trim-intact',plane,None
                yield f'axial-{fullname}-posterior-fat-removal-interface',fullname+'-posterior-trim-dissection',plane,kind
            else:
                yield f'axial-{fullname}-registered-removal-interface',fullname+'-dissection',plane,kind

def source(scope):
    root=a.RUN/scope/'field/export'
    return root/'section-source.10d',root/((a.SLUG if scope=='whole' else scope)+'.sdfb')

def f32(v):
    return unpack('<f',pack('<f',v))[0]

def caps_function():
    body=inspect.getsource(PROBES['section_caps'])
    body=body.replace('def section_caps(path, plane):','def section_caps(path, plane, negative=False):')
    body=body.replace('s=[sample(c) for c in cells]','s=[(-1 if negative else 1)*sample(c) for c in cells]')
    body=body.replace('q=p[0]','q=tuple(map(f32,p[0])); r=tuple(map(f32,r)); t=tuple(map(f32,t))')
    body=body.replace('if area_tri<1.e-18:continue','if area_tri==0:continue')
    env={**PROBES,'f32':f32}
    exec(body,env)
    return env['section_caps']

CAPS=caps_function()

def inside(q,loop):
    x,y=q
    return sum((u[1]>y)!=(v[1]>y) and x<(v[0]-u[0])*(y-u[1])/(v[1]-u[1])+u[0]
               for u,v in zip(loop,loop[1:]+loop[:1]))%2

def area(loop):
    return abs(sum(u*w-v*z for (u,v),(z,w) in zip(loop,loop[1:]+loop[:1])))/2

def emit():
    rows=[a.NOTICE.replace('# ','// '),'requires [capability("capability.invoke")];']
    ins=[]
    out={}
    for i,(name,scope,plane,_) in enumerate(all_cuts()):
        token=f'parent{i}'
        ins.append((token,'10d',source(scope)[0]))
        rows.append(a.native.invoke(f'section{i}','manifold.configure_interactive_cutaway',f'{{source:"{token}",plane_abcd:{list(plane)}}}'))
        out[name+'.json']=f'section{i}.descriptor'
    a.native.execute_vibe(a.RUN/'descriptors-original-tissue-trims',a.native.source(rows,out),'cuts.hmc',ins)

def describe(source,plane):
    measured=a.surface.cut_contours(a.surface.mesh_surface(source),plane)
    return [dict(areaMm2=c['areaMm2'],centroidM=c['centroidM'],nestingDepth=c['nestingDepth'])
            for c in measured['loops']]

def depth(kind,seed,plane,remaining,interior,original,kidney=None):
    """Normalized distance ranges from section-contour intersections at known ray stations."""
    def breaks(poly,origin,direction):
        def cross(a,b):return a[0]*b[1]-a[1]*b[0]
        hits=[]
        for a,b in zip(poly,poly[1:]+poly[:1]):
            e=(b[0]-a[0],b[1]-a[1])
            d=cross(direction,e)
            if abs(d)<1.e-13:continue
            shift=(a[0]-origin[0],a[1]-origin[1])
            q=cross(shift,direction)/d
            if 0<=q<1:
                hits.append(cross(shift,e)/d)
        return sorted(hits)
    descriptors=[]
    if kind=='perirenal':
        if kidney is None:raise ValueError('Perirenal depth needs the original cortical contour.')
        mid=tuple(sum(p[i] for p in kidney)/len(kidney) for i in range(2))
        for i in range(144):
            angle=tau*(i+.163)/144
            ray=(cos(angle),sin(angle))
            inner=max(breaks(kidney,mid,ray))
            outer=max(breaks(interior,mid,ray))
            occ=sorted(q for p in original for q in breaks(p,mid,ray) if q>0)
            if len(occ)==2 and outer>inner:
                descriptors.append({'radians':angle,'deepDistanceM':inner*1.e-8,'superficialDistanceM':outer*1.e-8,
                   'occupiedDepth':[(q-inner)/(outer-inner) for q in occ]})
        methodology='Radial rays from the actual renal section centroid. Zero is the native renal cortical contour and one is the inner fascial contour in this plane.'
    else:
        low,high=min(x for x,_ in interior),max(x for x,_ in interior)
        for j in range(1,65):
            x=low+(high-low)*j/65
            ray=(0.,1.)
            mid=(x,0.)
            b=breaks(interior,mid,ray)
            occ=breaks(original[0],mid,ray)
            if len(b)==2 and len(occ)==2:
                before,after=b
                descriptors.append({'xMetres':x*1.e-8,'deepDistanceM':before*1.e-8,'superficialDistanceM':after*1.e-8,
                   'occupiedDepth':[(q-before)/(after-before) for q in occ]})
        methodology='Anterior depth along world Z at fixed axial Y and across actual left/right X coordinates; zero and one are the two native cavity boundaries.'
    values=[x for row in descriptors for x in row['occupiedDepth']]
    assert len(descriptors)>(12 if kind=='perirenal' else 30) and min(values)>-.003 and max(values)<1.003,(kind,len(descriptors),min(values),max(values))
    return {'dMin':max(0.,min(values)),'dMax':min(1.,max(values)),'criterion':methodology,'registeredRays':descriptors}


def probe():
    data={}
    for name,scope,plane,kind in all_cuts():
        leaf,field=source(scope)
        descriptor=a.RUN/'descriptors-original-tissue-trims/export'/(name+'.json')
        d=json.loads(descriptor.read_bytes())
        normalError=max(abs(x-y) for x,y in zip(d['plane_abcd'],plane))
        assert d['source_sha256']==a.native.sha(leaf) and normalError<1e-7,(name,normalError)
        plane=tuple(d['plane_abcd'])
        row=dict(section=a.native.pin(descriptor),sectionSource=a.native.pin(leaf),signedField=a.native.pin(field),planeAbcd=plane,
                 rawNativeLumenTriangles=d['lumen_triangles'],rawNativeTissueTriangles=d['cut_wall_triangles'],
                 physicalContours=describe(leaf,plane),member=('outputs/sections/' if kind else 'outputs/diagnostics/')+name+'.json')
        data[name]=row
        if not kind:
            print(name,'raw',row['rawNativeLumenTriangles'],row['rawNativeTissueTriangles'],flush=True)
            continue
        side=name.split('-')[1] if kind!='bursa' else None
        axes=[k for k in range(3) if k!=max(range(3),key=lambda i:abs(plane[i]))]
        def project(p):
            return tuple(p[k]*1e8 for k in axes)
        if kind=='bursa':
            seed=(.0347,1.164,.012)
        elif kind=='perirenal':
            seed=((.0485 if side=='left' else -.0485),-plane[3],-.051)
        else:
            seed=((.044 if side=='left' else -.044),-plane[3],.0655)
        loops=PROBES['mesh_planes'](leaf,plane)
        matched=[p for p in loops if inside(project(seed),p)]
        assert len(matched)==2,(name,len(matched),row['physicalContours'])
        inner=min(matched,key=area)
        positive=CAPS(field,plane)
        negative=CAPS(field,plane,negative=True)
        assert len(positive)==row['rawNativeLumenTriangles'],(name,len(positive),row['rawNativeLumenTriangles'])
        row['independentTissueCount']=len(negative)
        row['tissueTriangles']=sum(sum(inside(project(p),loop) for loop in loops)%2 for p in negative)
        row['targetIri']=a.TARGETS[kind]
        row['sourceSha256']=a.native.sha(leaf)
        row['registeredInnerBoundaryCapTriangles']=sum(inside(project(p),inner)
              and sum(inside(project(p),loop) for loop in loops)%2==0 for p in positive)
        if kind=='bursa':
            row['mode']='true-lumen'
            row['genuineLumenTriangles']=row['registeredInnerBoundaryCapTriangles']
            row['wholePhysicalReference']=describe(CONSTITUENTS/'omental-bursal-peritoneal-boundary.10d',plane)
        else:
            row['mode']='tissue-occupied-dissection-interface'
            tissue=CONSTITUENTS/(side+('-perirenal-fat.10d' if kind=='perirenal' else '-subscarpa-deep-adipose.10d'))
            intact_scope=side+'-'+kind+('-posterior-trim-intact' if kind=='perirenal' else '-intact')
            intact_name=f'axial-{side}-{kind}'+('-intact-posterior-trim-tissue' if kind=='perirenal' else '-intact-depot')
            intact_leaf,intact_field=source(intact_scope)
            occupying=PROBES['mesh_planes'](tissue,plane)
            assert len(occupying)==(2 if kind=='perirenal' else 1),(name,len(occupying))
            def original(q):
                return sum(inside(project(q),loop) for loop in occupying)%2==1
            contained=lambda q: inside(project(q),inner) and sum(inside(project(q),loop) for loop in loops)%2==0
            qualified=sum(contained(i) and original(i) for i in positive)
            nt=CAPS(intact_field,plane,negative=True)
            actual=PROBES['mesh_planes'](intact_leaf,plane)
            tissue_registered=sum(original(p) and sum(inside(project(p),loop) for loop in actual)%2
               and (kind!='perirenal' or inside(project(p),inner)) for p in nt)
            ordered=sorted((area(loop) for loop in occupying),reverse=True)
            occupied_area=ordered[0]-sum(ordered[1:])
            excluded_islands=[area(loop) for loop in loops if loop is not inner and inside(loop[0],inner)]
            native_area=area(inner)-sum(excluded_islands)
            if kind=='perirenal':
                excised=source(scope)[0].with_name('removed-perirenal-fat.10d')
                excised_loop=PROBES['mesh_planes'](excised,plane)
                assert len(excised_loop)==1
                local_area=area(excised_loop[0])
                frac=(local_area-native_area)/local_area
                assert abs(frac)<.006,(name,local_area,native_area)
                fascia=CONSTITUENTS/(side+'-perirenal-gerota-fascia.10d')
                cortex=CONSTITUENTS/(side+'-kidney.10d')
                fascia_in=min(PROBES['mesh_planes'](fascia,plane),key=area)
                cortex_loop=PROBES['mesh_planes'](cortex,plane)[0]
                d=depth(kind,seed,plane,loops,fascia_in,excised_loop,cortex_loop)
                ratio=local_area/(area(fascia_in)-area(cortex_loop))
                context_scope=side+'-perirenal-context-with-fascia-posterior-excision'
                context,context_field=source(context_scope)
                wider=PROBES['mesh_planes'](context,plane)
                counterpart=min((loop for loop in wider if inside(project(seed),loop)),key=area)
                assert abs(area(counterpart)-local_area)/local_area<.006
                row.update(removedExactVolume=a.native.pin(excised),selectedSectionRepairAreaMm2=local_area*1e-10,
                           registeredExcisionContourDifferenceFraction=frac,originalFascia=a.native.pin(fascia),
                           intactKidney=a.native.pin(cortex),broadDissectionContext=a.native.pin(context),
                           broadDissectionContextField=a.native.pin(context_field),
                           fullIntactDissectionContext=a.native.pin(source(side+'-perirenal-intact')[0]),
                           dissectionScope='Scored local trim uses original fat beneath its physical fascia and renal cortex. The separate wider dissection retains fascia, kidney and remaining fat, and shows the same physical excision footprint.')
            else:
                ratio=occupied_area/native_area
                d=depth(kind,seed,plane,loops,inner,occupying)
            row.update(genuineLumenTriangles=qualified,trueRemovedOccupantCentroidCount=qualified,
                       intactTissueSection=a.native.pin(a.RUN/'descriptors-original-tissue-trims/export'/(intact_name+'.json')),
                       intactTissueMember='outputs/diagnostics/'+intact_name+'.json',
                       intactTissueSourceSha256=a.native.sha(intact_leaf),
                       intactTissueSource=a.native.pin(intact_leaf),qualifiedIntactTissueTriangles=tissue_registered,
                       originalOccupant=a.native.pin(tissue),qualifiedOriginalOccupantAreaMm2=occupied_area*1e-10,
                       retainedInteriorIslandAreasMm2=[v*1e-10 for v in excluded_islands],
                       originalOccupancyAreaFraction=ratio,
                       radialDepth=d)
        row['offTargetComponents']=0
        row['excludedBoundaryTriangles']=row['rawNativeLumenTriangles']-row['genuineLumenTriangles']
        print(name,'qualified',row['genuineLumenTriangles'],'raw',row['rawNativeLumenTriangles'],'tissue',row['tissueTriangles'],'intact',row.get('qualifiedIntactTissueTriangles'),flush=True)
    a.native.save(a.RUN/'native-section-probe-final.json',data)

if __name__=='__main__':
    {'emit':emit,'probe':probe}[sys.argv[1]]()
