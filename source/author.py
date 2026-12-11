# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Wave 59A native additive profile assembly and selective occupied dissections."""
import importlib.util
import json
import os
from pathlib import Path
import sys

import profiles as p

HERE=Path(__file__).resolve().parent
PROD=HERE.parent.parent

def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

gold=load('gold_adipose',PROD/'anatomy-wave59/limb-ankle-subtalar-r2/author.py')
native=load('native_atlas',PROD/'anatomy-wave68/rt-actions-vibescript-r2/author.py')
surface=load('native_contour',PROD/'anatomy-wave67/found-field-topology-r2/author.py')
native.HERE=HERE
ASSET='urn:qualia:anatomy:medical-atlas:variant:adult-reference:adult-whole-body-subcutaneous-camper-scarpa-gluteofemoral-mammary-and-visceral-omental-mesenteric-perirenal-epicardial-brown-adipose-depots-skl2:r3'
SLUG=ASSET.split(':')[-2]
JOB='VAR-ADIPOSE'
PRODUCER='w83-p1-var-adipose-whole-body-depots'
NOTICE=native.NOTICE
TARGETS={
    'perirenal':ASSET+'#retroperitoneal-perirenal-gerota-adipose-compartment-lumen',
    'scarpa':ASSET+'#subfascial-scarpa-interlobular-retinacula-cutis-cleft',
    'bursa':ASSET+'#omental-lesser-sac-mesenteric-adipose-recess',
}
WALL=ASSET+'#adipose-and-registered-context-tissue'
NEUTRAL=ASSET+'#unclassified-exterior-and-neutral-space'
RUN=HERE/os.environ.get('W83_ADIPOSE_RUN','attempt-e')
BODY=PROD/'anatomy-wave80/adult-female-integrated-body-r2/integrated-h/whole/raw/export/somatic-native.10d'
COLOUR={'white':[.81,.69,.41,1],'brown':[.45,.24,.16,1],'visceral':[.90,.62,.29,1],
        'fascia':[.82,.78,.69,1],'organ':[.62,.39,.49,1],'peritoneum':[.76,.56,.55,1]}

def key(name):
    return name.replace('-','_')

def header():
    return [NOTICE.replace('# ','// '),'requires [capability("capability.invoke")];']

def loft(rows,name,rings,periodic=False,caps=True):
    metre=json.dumps([[[round(v*.001,9) for v in q] for q in ring] for ring in rings],separators=(',',':'))
    rows.append(native.invoke(name,'manifold.loft',f'{{sections:{metre},interpolation:"linear",caps:{str(caps and not periodic).lower()}}}'))
    if periodic:
        welded=name+'_weld'
        rows.append(native.invoke(welded,'manifold.realize_instances',f'{{instances:{{prototype:{name},points:[[0,0,0]]}}}}'))
        return welded
    return name

def difference(rows,name,a,b):
    rows.append(native.invoke(name,'manifold.boolean_3d',f'{{a:{a},b:{b},op:"difference"}}'))
    return name

def analytic_bursal_wall(rows):
    out,inn=p.bursa()
    # At the blind splenic recess the outer fascial wall runs beyond the negative surface.
    out[-1]=[(x+1.35,y,z) for x,y,z in out[-1]]
    inn[-1]=[(x-.35,y,z) for x,y,z in inn[-1]]
    triangles=[]
    def strip(layers,reverse=False):
        for r,s in zip(layers,layers[1:]):
            for j in range(len(r)):
                k=(j+1)%len(r)
                faces=[(r[j],s[j],s[k]),(r[j],s[k],r[k])]
                triangles.extend(t[::-1] if reverse else t for t in faces)
    strip(out)
    strip(inn,True)
    strip([inn[0],out[0]])
    for r,reverse in [(out[-1],False),(inn[-1],True)]:
        ctr=tuple(sum(q[j] for q in r)/len(r) for j in range(3))
        for i,q in enumerate(r):
            t=(ctr,r[(i+1)%len(r)],q)
            triangles.append(t[::-1] if reverse else t)
    blocks=[]
    for i in range(0,len(triangles),700):
        low,high=[],[]
        for a,b,c in triangles[i:i+700]:
            low.extend([a,a,c,a,a])
            high.extend([a,b,c,a,a])
        name='bursa_panels_'+str(i)
        raw=loft(rows,name,[low,high],caps=False)
        fixed=name+'_fixed'
        rows.append(native.invoke(fixed,'manifold.realize_instances',f'{{instances:{{prototype:{raw},points:[[0,0,0]]}}}}'))
        blocks.append((name,fixed,'peritoneum'))
    assembly(rows,'bursa_pre',blocks)
    rows.append(native.invoke('bursal_wall','manifold.realize_instances','{instances:{prototype:bursa_pre.mesh,points:[[0,0,0]]}}'))
    return 'bursal_wall'

def assembly(rows,name,parts):
    data=','.join(f'{{key:"{label}",semantic_id:"{ASSET}#{label}",mesh:{var},color:{COLOUR[style]},shading:"smooth"}}' for label,var,style in parts)
    rows.append(native.invoke(name,'manifold.sweep_assembly_profile','{title:"Registered whole body adipose distribution and organ relationships",parts:['+data+']}'))

def names():
    basic=['left-perirenal-gerota-fascia','right-perirenal-gerota-fascia','left-perirenal-fat','right-perirenal-fat',
           'left-kidney','right-kidney','left-deep-scarpa-interface-boundary','right-deep-scarpa-interface-boundary',
           'left-subscarpa-deep-adipose','right-subscarpa-deep-adipose',
           'right-scarpa-retinacula-cutis','left-scarpa-retinacula-cutis','omental-bursal-peritoneal-boundary']
    return [*basic,*p.other_parts()]

def rig():
    rows=[f'{{iri:"{ASSET}",swing_twist_rad:[0,0,0,0]}}']
    hubs=('V_cell','rho_cell','abdominal-wall','retroperitoneum','intraperitoneal-depots','cervical-brown-depots','epicardial-depots')
    rows.extend(f'{{iri:"{ASSET}#{h}",parent:0,bone_length_m:0.010,swing_twist_rad:[0,0,0,0]}}' for h in hubs)
    for name in names():
        i=5
        if any(k in name for k in ('scarpa','camper','gluteal','femoral','forearm','buccal','pectoral','leg','arm')):i=3
        if 'renal' in name or name.endswith('kidney'):i=4
        if 'brown' in name:i=6
        if 'epicardial' in name or 'cardiac' in name:i=7
        rows.append(f'{{iri:"{ASSET}#{name}",parent:{i},bone_length_m:0.010,swing_twist_rad:[0,0,0,0]}}')
    rows.extend(f'{{iri:"{term}",parent:{parent},bone_length_m:0.01,swing_twist_rad:[0,0,0,0]}}'
                for term,parent in zip(TARGETS.values(),(4,3,5)))
    return '['+','.join(rows)+']'

def make(scope,field=False):
    rows=header()
    parts=[]
    outputs={}
    def add(name,tag,style):
        parts.append((name,tag,style))
        if not field:
            leaf='native_part_'+str(len(parts))
            rows.append(native.invoke(leaf,'manifold.compile_10d',f'{{mesh:{tag},entity_iri:"{ASSET}#{name}"}}'))
            outputs['constituents/'+name+'.10d']=leaf
    all_whole=scope in ('whole','whole-rig')
    refined=scope.endswith('-refined')
    geometry_scope=scope.removesuffix('-refined')
    posterior=scope.endswith('-posterior-excision')
    if all_whole:
        for name,(rings,style) in p.other_parts().items():
            add(name,loft(rows,key(name),rings),style)
    for side,sign in (('left',1),('right',-1)):
        if all_whole or scope.startswith(side+'-perirenal'):
            if '-posterior-trim-' in scope:
                fat=loft(rows,side+'_posterior_native_fat_trim',p.perirenal_posterior_crop(sign))
                if scope.endswith('dissection'):
                    clipped=loft(rows,'selective_removed_fat',p.perirenal_posterior_excision(sign,True))
                    fat=difference(rows,'retained_posterior_registered_fat',fat,clipped)
                    rows.append(native.invoke('exact_removed_leaf','manifold.compile_10d',f'{{mesh:{clipped},entity_iri:"{ASSET}#{side}-excised-posterior-perirenal-fat"}}'))
                    outputs['removed-perirenal-fat.10d']='exact_removed_leaf'
                add(side+'-registered-original-perirenal-tissue-trim',fat,'visceral')
                continue
            if not posterior or '-with-fascia-' in scope or '-tight-' in scope:
                fa=loft(rows,side+'_renal_exterior',p.kidney(sign,'fascia'))
                ii=loft(rows,side+'_renal_enclosure',p.kidney(sign,'fascia-inner'))
                add(side+'-perirenal-gerota-fascia',difference(rows,side+'_renal_fascial_envelope',fa,ii),'fascia')
            kidney=loft(rows,side+'_native_kidney',p.kidney(sign))
            if not posterior:
                add(side+'-kidney',kidney,'organ')
            if geometry_scope!=side+'-perirenal-dissection':
                fo=loft(rows,side+'_renal_fat_envelope',p.kidney(sign,'perirenal-fat'))
                cavity=loft(rows,side+'_renal_fat_cavity',p.kidney(sign,'renal-interface'))
                shell=difference(rows,side+'_adipose_perirenal',fo,cavity)
                if posterior:
                    sample=loft(rows,side+'_removed_posterior_fat',p.perirenal_posterior_excision(sign))
                    shell=difference(rows,side+'_preserved_adipose',shell,sample)
                    rows.append(native.invoke('removed_tissue_leaf','manifold.compile_10d',f'{{mesh:{sample},entity_iri:"{ASSET}#{side}-excised-posterior-perirenal-fat"}}'))
                    outputs['removed-perirenal-fat.10d']='removed_tissue_leaf'
                    # Preserve the same physical renal envelope with no empty void at its solid organ.
                    add(side+'-kidney',kidney,'organ')
                add(side+'-perirenal-fat',shell,'visceral')
        if all_whole or scope.startswith(side+'-scarpa'):
            names0=('deep-scarpa-interface-boundary','deep-scarpa-interface-receptacle','deep-scarpa-adipose')
            names1=('scarpa_bound','scarpa_interface','scarpa_occupant')
            os,ins=[loft(rows,side+'_'+tag,p.scarpa(sign,kind)) for tag,kind in zip(names1[:2],names0[:2])]
            add(side+'-deep-scarpa-interface-boundary',difference(rows,side+'_scarpa_layer',os,ins),'fascia')
            if not scope.endswith('dissection'):
                add(side+'-subscarpa-deep-adipose',loft(rows,side+'_'+names1[2],p.scarpa(sign,names0[2])),'white')
            if all_whole:
                for i,(x,y) in enumerate(((49,1011),(38,1043),(67,1031),(27,1027),(55,1056),(57,994))):
                    z=76.5-.00155*x*x+.01*(y-1028)+(.29 if i==3 else 0.)
                    rings=p.tube([(sign*x,y,z+.91,.21,.23),(sign*x,y+.36,z+1.23,.35,.29),
                                 (sign*(x+.4),y+.63,z+1.59,.33,.26),(sign*(x+.65),y+.92,z+1.94,.21,.23)],14)
                    name=side+'-scarpa-retinacula-cutis-'+str(i+1)
                    add(name,loft(rows,key(name),rings),'fascia')
    if all_whole or scope=='bursa':
        add('omental-bursal-peritoneal-boundary',analytic_bursal_wall(rows),'peritoneum')
    assembly(rows,'chart',parts)
    outputs['profile-assembly.10d']='chart.container_10d'
    if field:
        res=56 if all_whole else 48
        chosen='perirenal' if posterior else next((k for k in ('perirenal','scarpa') if k in scope and geometry_scope.endswith('dissection')),None)
        if '-context-' in scope:
            chosen=None
        target=TARGETS['bursa'] if scope=='bursa' else TARGETS.get(chosen,NEUTRAL)
        ent=ASSET if all_whole else ASSET+'#'+scope+'-regional-source'
        extra=''
        if refined:
            x=1 if scope.startswith('left-') else -1
            y=1.098+x*.009
            inner=[min(.014*x,.083*x),y-.006,-.0595]
            outer=[max(.014*x,.083*x),y+.006,-.0090]
            extra=',refinement_bounds:'+json.dumps([inner,outer],separators=(',',':'))
        if posterior and '-tight-' in scope:
            x=1 if scope.startswith('left-') else -1
            y=1.098+x*.009
            inner=[min(.034*x,.064*x),y-.003,-.057]
            outer=[max(.034*x,.064*x),y+.003,-.044]
            extra=',refinement_bounds:'+json.dumps([inner,outer],separators=(',',':'))
        rows.append(native.invoke('sealed','manifold.seal_sdf_brick_10d',
            f'{{mesh:chart.mesh,entity_iri:"{ent}",wall_iri:"{WALL}",lumen_iri:"{target}",resolution:{res},padding:0.003,narrow_band_voxels:4.0{extra}}}'))
        outputs.update({'section-source.10d':'sealed.asset',(SLUG if all_whole else scope)+'.sdfb':'sealed.field'})
        if all_whole:
            basis=''
            if scope=='whole-rig':
                raw=RUN/'whole/raw/export/profile-assembly.10d'
                count=len(native.decode_geometry(raw)[0])
                basis=(f', ssm_basis: {{taxon_iri: "http://purl.obolibrary.org/obo/NCBITaxon_9606", target_vertex_count: {count}, '
                       'modes: [{mode_id:1,eigenvalue:1.0,min_sigma:-1.0,max_sigma:1.0}, {mode_id:2,eigenvalue:1.0,min_sigma:-1.0,max_sigma:1.0}]}')
            command=f'{{source: sealed.asset, joints: {rig()}{basis}}}'
            rows.append(native.invoke('rigged','kinetics.compile_skl2_rig',command))
            outputs[SLUG+'.10d']='rigged.container_10d'
    run=RUN/scope/('field' if field else 'raw')
    native.execute_vibe(run,native.source(rows,outputs),'profile.hmc')
    if not field:
        leaf=run/'export/profile-assembly.10d'
        native.save(run/'topology.json',native.inspect_leaf(leaf))
        native.save(run/'crossings.json',native.intersection_screen(native.decode_geometry(leaf)))
        native.save(run/'constituent-order.json',dict(order=[p[0] for p in parts]))
    return run/'export'

if __name__=='__main__':
    make(sys.argv[1],'field' in sys.argv[2:])
