# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Canonical Wave 82 native candidate, independent strict reopen and review contracts."""
import io
import json
import os
import subprocess
from pathlib import Path
import re
import struct
import sys
from concurrent.futures import ThreadPoolExecutor

import author as a
import sections as s

N=a.native
N.SLUG=a.SLUG
ATLAS=Path('C:/github/anatomy')
HERE=ATLAS/'working/medical-atlas'
C=a.HERE/'canonical'
E=C/'export'
H=C/(a.SLUG+'.hmc')
L=E/(a.SLUG+'.10d')
P=C/'author-input'/(a.SLUG+'.10d')
DCT='http://purl.org/dc/terms/'
RDFS='http://www.w3.org/2000/01/rdf-schema#label'
NS='urn:qualia:anatomy:atlas:'
OCC='urn:qualia:compartmentOccupancy'
RIGHTS='Timothy Charles Holborn'
SCOPE=('Whole-body depot atlas in a shared adult female frame. Includes abdominal Camper and Scarpa strata with skin ligaments, truncal, gluteofemoral, mammary, cheek and limb WAT, bilateral renal '
       'fat and fascial envelopes, epicardial, mesenteric, greater and lesser omental WAT, and cervical/supraclavicular and interscapular candidate BAT regions.')
OPEN=('Direct geometric adult teaching preparation. The exact retained adult cutaneous shell defines external containment and can be viewed alongside the tissue-exposed adipose primary. '
      'Camper tissue is superficial to Scarpa fascia. Scarpa and perirenal scores reflect physically removed original fat footprints, not empty physiological lumens. '
      'The full renal dissection retains the original kidneys, fascia and remaining perirenal fat. The registered local original-fat trim reproduces the same posterior excision footprint and isolates it from the wider field’s renal-fascial clearance. '
      'The retrogastric omental recess is a potential peritoneal space with a right-facing epiploic route, visually distinguished from the solid greater omental, lesser omental and mesenteric fat. '
      'Abdominal organ outline and fascial apposition are sculpted teaching registrations with explicit separations; clinical attachments and full operative boundaries require independent validation. '
      'Brown adipose regions use variable illustrative topography, with no assumed activity, exact histology or normative volume. The V_cell/rho_cell modes and measured normalized replicas illustrate independent changes rather than a physiological or therapeutic response. '
      'Individual quantitative fat phenotype, clinical, privacy and external validation remain held.')
PRIOR='urn:qualia:anatomy:medical-atlas:variant:adult-reference:adult-superficial-deep-subcutaneous-camper-scarpa-and-visceral-omental-retroperitoneal-adipose-depots-skl2:r2'
REFS={
  'Scarpa membranous abdominal fascia fresh cadaver study':'https://pubmed.ncbi.nlm.nih.gov/9105365/',
  'Perirenal fascial compartments and bridging septa':'https://pubmed.ncbi.nlm.nih.gov/3941862/',
  'Retrogastric anatomy and Winslow communication on cadaver and radiological preparations':'https://pubs.rsna.org/doi/10.1148/80.5.727',
  'Adult supraclavicular tissue biopsy and PET anatomy':'https://doi.org/10.1056/NEJMoa0808949',
  'Human interscapular BAT-region imaging and cold challenge':'https://www.nature.com/articles/s42255-024-01082-z',
}
FMA='http://purl.org/sig/ont/fma/fma'
UB='http://purl.obolibrary.org/obo/UBERON_'
REFERENCE_MAP={
 'camper-superficial-abdominal-fat':((FMA,19922,'Fatty layer of superficial fascia of abdomen'),),
 'scarpa-membranous-fascia':((FMA,19923,'Membranous layer of superficial fascia of abdomen'),),
 'scarpa-retinacula-cutis':((FMA,71432,'Set of skin ligaments'),),
 'perirenal-gerota-fascia':((FMA,18104,'Renal fascia'),),
 'perirenal-fat':((FMA,20502,'Perirenal fat'),),
 'pectoral-retromammary-subcutaneous-fat':((FMA,67721,'Retromammary fat'),),
 'greater-omental-apron':((FMA,9580,'Greater omentum'),(UB,'0005448','greater omentum')),
 'lesser-omental-fat-from-liver-to-lesser-curvature':((FMA,9715,'Lesser omentum'),(UB,'0002399','lesser omentum')),
 'mesenteric-root-and-fat-leaf':((FMA,14643,'Mesentery of small intestine'),),
 'epicardial-fat-at-atrioventricular-groove':((FMA,9871,'Epicardial fat'),),
 'cardiac-myocardial-reference':((FMA,7088,'Heart'),(UB,'0000948','heart')),
 'gastric-wall-external-reference':((FMA,7148,'Stomach'),(UB,'0000945','stomach')),
 'pancreatic-bed-reference':((FMA,7198,'Pancreas'),(UB,'0001264','pancreas')),
 'hepatic-inferior-margin-reference':((FMA,7197,'Liver'),(UB,'0002107','liver')),
}

def document(name,value):
    file=C/name
    file.parent.mkdir(parents=True,exist_ok=True)
    if not file.exists():
        file.write_text(value,encoding='utf-8',newline='\n')
    else:
        assert file.read_text(encoding='utf-8')==value,name
    return file

def save(name,value):
    return N.save(C/name,value)

def iri(value):
    return '<'+value+'>'

def triple(subject,predicate,object_token):
    return f'<{subject}> <{predicate}> {object_token} .'

def semantic():
    C.mkdir(exist_ok=True)
    lines=[N.NOTICE]
    partonomy=set()
    mapped={}
    def say(sub,pred,obj):
        lines.append(triple(sub,pred,json.dumps(obj,ensure_ascii=False)))
    def link(sub,pred,obj):
        lines.append(triple(sub,pred,iri(obj)))
        partonomy.add((sub,pred,obj))
    def ref(sub,base,key,label):
        ident=base+str(key)
        pre=mapped.setdefault(ident,label)
        assert pre==label
        link(sub,NS+'anatomicalReference',ident)
    say(a.ASSET,RDFS,'Whole-body adipose distribution with registered regional dissections')
    say(a.ASSET,NS+'scope',SCOPE)
    say(a.ASSET,NS+'openScope',OPEN)
    say(a.ASSET,DCT+'creator',RIGHTS)
    say(a.ASSET,DCT+'rightsHolder',RIGHTS)
    say(a.ASSET,DCT+'rights',N.COPYRIGHT)
    link(a.ASSET,DCT+'license',N.LICENSE_URI)
    link(a.ASSET,DCT+'relation',PRIOR)
    for title,url in REFS.items():
        link(a.ASSET,NS+'evidence',url)
        say(url,RDFS,title)

    for name in a.names():
        node=a.ASSET+'#'+name
        link(a.ASSET,NS+'hasStructure',node)
        say(node,RDFS,name.replace('-',' '))
        side=name.split('-')[0]
        if side in ('left','right'):
            say(node,NS+'anatomicalSide',side)
        generic=name.removeprefix('left-').removeprefix('right-')
        for entry in REFERENCE_MAP.get(generic,()):ref(node,*entry)
        if generic=='kidney':
            ref(node,FMA,7205 if side=='left' else 7204,'Left kidney' if side=='left' else 'Right kidney')
            ref(node,UB,'0002113','kidney')
        if generic.endswith('brown-adipose'):
            ref(node,FMA,20118,'Brown adipose tissue')
            ref(node,UB,'0001348','brown adipose tissue')
            say(node,NS+'representationScope','Variable candidate regional adipose phenotype and gross deposition only.')
        elif generic=='buccal-fat-pad':
            ref(node,FMA,59801 if side=='left' else 59800,'Left buccal fat pad' if side=='left' else 'Right buccal fat pad')
            ref(node,UB,'0012167','buccal fat pad')
            ref(node,UB,'0001347','white adipose tissue')
        elif ('subcutaneous' in generic or generic in {'subscarpa-deep-adipose','camper-superficial-abdominal-fat'}):
            ref(node,FMA,74315,'Subcutaneous adipose tissue')
            ref(node,UB,'0002190','subcutaneous adipose tissue')
            ref(node,UB,'0001347','white adipose tissue')
        elif any(q in generic for q in ('epicardial-fat','perirenal-fat','omental','mesenteric-root')) and 'bursal' not in generic:
            ref(node,FMA,20117,'White adipose tissue')
            ref(node,UB,'0001347','white adipose tissue')
        if generic=='perirenal-fat':
            link(node,NS+'surrounds',a.ASSET+'#'+side+'-kidney')
            link(node,NS+'containedBy',a.ASSET+'#'+side+'-perirenal-gerota-fascia')
        if generic=='scarpa-membranous-fascia':
            link(node,NS+'separatesFromCamper',a.ASSET+'#'+side+'-subscarpa-deep-adipose')
        if generic=='epicardial-fat-at-atrioventricular-groove':
            link(node,NS+'locatedAdjacentTo',a.ASSET+'#cardiac-myocardial-reference')
        if generic=='mesenteric-root-and-fat-leaf':
            link(node,NS+'spatiallySeparateFrom',a.TARGETS['bursa'])
    mouth=a.ASSET+'#right-epiploic-foramen'
    link(a.TARGETS['bursa'],NS+'opensThrough',mouth)
    ref(mouth,FMA,14711,'Epiploic foramen')
    ref(mouth,UB,'0012442','epiploic foramen')
    link(a.TARGETS['bursa'],NS+'posteriorTo',a.ASSET+'#gastric-wall-external-reference')
    link(a.TARGETS['bursa'],NS+'anteriorTo',a.ASSET+'#pancreatic-bed-reference')
    ref(a.TARGETS['bursa'],FMA,19800,'Lesser sac')
    ref(a.TARGETS['bursa'],UB,'0001341','lesser sac')
    ref(a.TARGETS['perirenal'],FMA,15876,'Perirenal fat capsule')
    ref(a.TARGETS['scarpa'],FMA,19923,'Membranous layer of superficial fascia of abdomen')
    for kind,target in a.TARGETS.items():
        link(a.ASSET,NS+'hasCompartment',target)
        say(target,OCC,'peritoneal-potential-space-retrogastric-recess' if kind=='bursa' else 'tissue-occupied-dissection-interface')
        say(target,RDFS,target.rsplit('#',1)[1].replace('-',' '))
    for order,name in enumerate(('V_cell','rho_cell'),1):
        mode=a.ASSET+'#'+name
        link(a.ASSET,NS+'hasCellScalingCoordinate',mode)
        say(mode,NS+'ssmBasisModeId',str(order))
        say(mode,NS+'continuousNormalizedInterval','[-1,1]')
    body=a.ASSET+'#registered-adult-body-reference'
    link(a.ASSET,NS+'metricRegistrationReference',body)
    say(body,NS+'sha256',N.sha(a.BODY))
    for name,_,plane,kind in s.all_cuts():
        node=a.ASSET+'#'+name
        link(a.ASSET,NS+'hasSection',node)
        say(node,NS+'exactPlaneABCD',json.dumps(plane))
        if kind:link(node,NS+'sectionOf',a.TARGETS[kind])
    data='\n'.join(lines)+'\n'
    for name in ('element',a.SLUG):
        document(name+'.n3',data)
    document('authorship.n3',N.NOTICE+'\n'.join(line for line in lines if '<'+DCT in line)+'\n')
    document('element.shacl.ttl',N.NOTICE+f'''@prefix sh: <http://www.w3.org/ns/shacl#> .
<{a.ASSET}#ChartShape> a sh:NodeShape ;
    sh:targetNode <{a.ASSET}> ;
    sh:property [
        sh:path <{NS}hasCompartment> ;
        sh:minCount 3 ;
        sh:maxCount 3 ;
        sh:nodeKind sh:IRI
    ] .
''')
    document('element.shex',N.NOTICE+f'PREFIX at: <{NS}>\n<Chart> {{ at:hasCompartment IRI {{3}} }}\n')
    document('partonomy-rules.n3',N.NOTICE+f'@prefix at: <{NS}> .\n{{ ?a at:hasSection ?s . ?s at:sectionOf ?t . }} => {{ ?a at:hasVerifiedSectionTarget ?t . }} .\n')
    strata=['Registered adult tissue and fascial boundaries','Whole-depot SKL2 and SSM1 control identities','Normalized teaching parameters without coupled constitutive dynamics',
            'No molecular model','Native adult gross adipose anatomy','No ecosystem model','No quantum model']
    document('manifest.q42.yaml',N.NOTICE+'schema: yaml-ld-q42\nversion: 2\nentity_iri: "'+a.ASSET+'"\nstrata:\n'+
             ''.join(f'  L{i}: {name}\n' for i,name in enumerate(strata))+'  L6QuantumPhysics: No quantum model\n')
    document('species.md',N.NOTICE+'\n'+SCOPE+'\n\n'+OPEN+'\n\n'+''.join(f'- [{name}]({url})\n' for name,url in REFS.items()))
    for name in ('element',a.SLUG):
        q=C/(name+'.q42')
        if not q.exists():
            N.native(['compile','--source',C/(name+'.n3'),'--out',q,'--format','n3'],C/(name+'-compile.log'))
    def authoritative(record):
        ident,label=record
        ontology=Path('C:/github/ontology/biomedical')/('FMA/fma.q42' if ident.startswith(FMA) else 'uberon/uberon.q42')
        rows=N.sparql(ontology,f'SELECT ?label WHERE {{ {iri(ident)} {iri(RDFS)} ?label }}',
                      C/('ontology-'+ident.rsplit('/',1)[-1]+'.log'))
        assert label in {r['?label'].split('@')[0] for r in rows},(ident,label,rows)
        return ident,{'vault':N.pin(ontology),'authoritativeLabels':rows}
    with ThreadPoolExecutor(max_workers=4) as ex:
        ontology=dict(ex.map(authoritative,sorted(mapped.items())))
    save('ontology-readback.json',ontology)
    graph_parity={}
    for name in ('element',a.SLUG):
        q=C/(name+'.q42')
        rows=N.sparql(q,'SELECT ?s ?p ?o WHERE { ?s ?p ?o }',C/(name+'-query.log'),limit=5000)
        material={(r['?s'],r['?p'],r['?o']) for r in rows}
        assert partonomy<=material,(name,partonomy-material)
        for kind,t in a.TARGETS.items():
            if kind!='bursa':assert (t,OCC,'tissue-occupied-dissection-interface') in material
        for predicate,result in [(DCT+'license',N.LICENSE_URI),(DCT+'rights',N.COPYRIGHT),(DCT+'rightsHolder',RIGHTS)]:
            assert (a.ASSET,predicate,result) in material
        graph_parity[name]={'vault':N.pin(q),'directIriCount':len(partonomy),'totalReadbackCount':len(material),
            'threeTargets':a.TARGETS,'termsVerified':len(ontology)}
    save('semantic-parity.json',graph_parity)
    helper=a.load('inline_native_author',HERE/'production-wave-78-dispatch/index_field_author.py')
    original=a.RUN/'whole-rig/field/export'/(a.SLUG+'.10d')
    P.parent.mkdir(exist_ok=True)
    authored=helper.add_index_dictionary(original.read_bytes(),a.ASSET+'#registered-native-anatomical-graph',partonomy)
    if P.exists():assert P.read_bytes()==authored
    else:P.write_bytes(authored)

def matrix():
    records={k:v for k,v in json.loads((a.RUN/'native-section-probe-final.json').read_bytes()).items() if isinstance(v,dict)}
    for row in records.values():
        if 'targetIri' not in row:
            assert row['rawNativeTissueTriangles']>=200
            continue
        assert row['genuineLumenTriangles']>=350 and row['tissueTriangles']>=200
        if row['mode']=='tissue-occupied-dissection-interface':
            assert row['qualifiedIntactTissueTriangles']>=200
            row['boundaryComparison']=('Only the exact positive cap triangle centroids inside the original native tissue footprint are counted. '
              'Raster fringes and pre-existing clearance inside the retained wall are excluded. The true native tissue wall is counted independently.')
            row['intactTissueIri']=a.WALL
        else:
            row['boundaryComparison']='Only centroids inside the one matching native T1 inner vertebral aperture are measured.'
    for side in ('left','right'):
        control=records[f'axial-{side}-perirenal-coarse-failed-dissection']
        assert control['rawNativeLumenTriangles']==0
        control['adjudication']='Full native perirenal fat removal at standard R48 resolution produces zero valid native cap triangles. The selected posterior localized excision preserves the renal and fascial structures.'
    save('section-evidence.json',records)
    return records

def constituency():
    base=HERE/'production-wave-81/active-release.json'
    prev=next(r for r in json.loads(base.read_bytes())['jobs'] if r['job']==a.JOB)
    assert prev['assetId']==PRIOR and len(prev['files'])==5
    entries={}
    for key,claim in prev['files'].items():
        path=ATLAS/claim['path']
        checked=pin_long(path)
        assert checked['sha256']==claim['sha256']
        entries[key]=checked
    save('constituency.json',dict(inputRelease=N.pin(base),intactAssetIri=a.ASSET,
                                regionalPredecessor={'assetIri':PRIOR,'files':entries,'scope':prev['scope'],'openScope':prev['openScope']}))

def bundle():
    records=matrix()
    constituency()
    inputs={}
    def add(member,kind,path):
        assert path.is_file(),path
        inputs[member]=(f'x{len(inputs)}',kind,path)
    add(a.SLUG+'.10d','10d',P)
    add(a.SLUG+'.sdfb','sdfb',s.source('whole')[1])
    for name,scope,plane,kind in s.all_cuts():
        row=records[name]
        add(row['member'].removeprefix('outputs/'),'json',Path(row['section']['path']))
        leaf,field=s.source(scope)
        if f'registered/{scope}.10d' not in inputs:
            add(f'registered/{scope}.10d','10d',leaf)
            if scope!='whole':add(f'registered/{scope}.sdfb','sdfb',field)
    for n in ('author','profiles','sections','routes','motion','body_reference','renal_registration','registered_map','package'):
        add(f'authoring/{n}.py','text',a.HERE/(n+'.py'))
    for scope in sorted({case[1] for case in s.all_cuts()}|{'whole-rig'}):
        add(f'authoring/geometry-{scope}.vibe','vibe',a.RUN/scope/'field/source.vibe')
    for title,path in [('assembled-topology',a.RUN/'whole/raw/topology.json'),('assembled-crossings',a.RUN/'whole/raw/crossings.json'),
                       ('body-containment',a.RUN/'body-containment.json'),('bursal-separation-and-open-route',a.RUN/'bursal-separation-and-open-route.json'),
                       ('measured-cell-modes',a.RUN/'measured-cell-modes.json'),
                       ('posterior-trim-occupancy-registration',a.RUN/'posterior-trim-occupancy-registration.json')]:
        add('verification/'+title+'.json','json',path)
    add('teaching/registered-depot-map.svg','svg',a.RUN/'registered-depot-map.svg')
    add('reference/registered-body-context.10d','10d',a.BODY)
    for side in ('left','right'):
        add(f'dissection/{side}-removed-perirenal-fat.10d','10d',s.source(side+'-perirenal-posterior-trim-dissection')[0].with_name('removed-perirenal-fat.10d'))
    for name in ('section-evidence','constituency','ontology-readback','semantic-parity'):
        add('verification/'+name+'.json','json',C/(name+'.json'))
    for path in sorted(s.CONSTITUENTS.glob('*.10d')):
        add('constituents/'+path.name,'10d',path)
    for path in sorted((a.RUN/'pose/export').glob('*.10d')):
        add('motion/'+path.name,'10d',path)
    for name,kind in [('element.n3','n3'),(a.SLUG+'.n3','n3'),('authorship.n3','n3'),('partonomy-rules.n3','n3'),
      ('element.q42','q42'),(a.SLUG+'.q42','q42'),('element.shacl.ttl','ttl'),('element.shex','text'),
      ('manifest.q42.yaml','yaml'),('species.md','text')]:
        add(name,kind,C/name)
    rows=','.join(f'{{key:"{name}",input:"{tag}",kind:"{kind}"}}' for name,(tag,kind,_) in inputs.items())
    source=N.NOTICE.replace('# ','// ')+'\nlet mut asset = {files:['+rows+']};\n'
    N.execute_vibe(C,source,H.name,inputs.values())

def binary(path):
    d=path.read_bytes()
    table,count=struct.unpack_from('<II',d,56)
    return {d[i]:d[x:x+n] for i in range(table,table+count*24,24) for x,n in [struct.unpack_from('<II',d,i+4)]}

def validate_model():
    points,_=N.decode_geometry(L)
    extent=max(p[1] for p in points)-min(p[1] for p in points)
    options=[
       ('height_or_length_m',extent,'Derived'),('body_mass_kg',None,'Unknown'),
       ('cortical_bmd_g_cm3',None,'Unknown'),
       ('kinematic_solver_regime','Independent native SSM1 volume and density teaching controls','ModelAssumption'),
       ('joint_swing_twist_limits',[0,0,0,0],'ModelAssumption'),
       ('musculotendon_actuation_pathways',None,'Unknown'),
       ('multiscale_strata_l0_l6',['L0','L1','L2','L3','L4','L5','L6QuantumPhysics'],'Derived')]
    fields=[dict(name=n,value=v,claim_basis=b) for n,v,b in options]
    save('model-parameter-ledger.json',dict(subject_class='HumanAnatomy',reference=N.pin(L),fields=fields))
    args=dict(subject_class='HumanAnatomy',asset_10d_path=str(L),fields=fields,
              data_ttl=(C/'element.n3').read_text(encoding='utf-8'),shapes_ttl=(C/'element.shacl.ttl').read_text(encoding='utf-8'))
    messages=[dict(jsonrpc='2.0',id=1,method='initialize',params=dict(protocolVersion='2025-03-26',capabilities={},
                   clientInfo=dict(name=a.PRODUCER,version='1'))),
              dict(jsonrpc='2.0',method='notifications/initialized'),
              dict(jsonrpc='2.0',id=2,method='tools/call',params=dict(name='synth_validate_model',arguments=args))]
    env=dict(os.environ,SYNTH_INPUT_ROOT='C:/github',SYNTH_OUTPUT_ROOT=str(a.HERE))
    cli=subprocess.run([str(N.SYNTH),'mcp'],cwd=C,env=env,input='\n'.join(map(json.dumps,messages))+'\n',
                       capture_output=True,encoding='utf-8',timeout=180,check=True)
    message=next(m for m in map(json.loads,cli.stdout.splitlines()) if m.get('id')==2)
    report=message['result']['structuredContent']
    assert report['status']=='pass' and report['shacl_extension_validation']['conforms'],report
    save('model-validation.json',report)
    return report


def verify():
    src=a.RUN/'whole/raw/export/profile-assembly.10d'
    before=a.RUN/'whole-rig/field/export'/(a.SLUG+'.10d')
    raw=binary(before)
    sealed=binary(L)
    assert all(raw[i]==sealed[i] for i in raw if i not in (8,15))
    stats=N.inspect_leaf(L)
    assert stats['meshTriangles']>=6000 and all(stats[k] for k in ('hasHolo','hasCbld','hasSdfb','hasSkl2'))
    assert not any(stats[k] for k in ('boundaryEdges','nonmanifoldEdges','unbalancedEdges','degenerateFaces'))
    assert N.decode_geometry(src)==N.decode_geometry(L)
    assert sealed[24]==(E/(a.SLUG+'.sdfb')).read_bytes()
    rec=sealed[16]
    count=struct.unpack_from('<H',rec,8)[0]
    parents={j:struct.unpack_from('<QH',rec,32+64*j) for j in range(count)}
    helper=a.load('inline_native_check',HERE/'production-wave-78-dispatch/index_field_author.py')
    rig={}
    for term in re.findall(r'iri:"([^"]+)"',a.rig()):
        key=helper.term_hash(term)
        slot,parent=next((j,p) for j,(k,p) in parents.items() if k==key)
        rig[term]=dict(slot=slot,parent=parent)
        assert term.encode() in sealed[8],term
    assert count==len(rig)
    assert all(a.ASSET+'#'+x in rig for x in ('V_cell','rho_cell'))
    marker=rec.index(b'SSM1')
    assert struct.unpack_from('<HHI',rec,marker+4)==(1,2,stats['meshVertices'])
    embedded=sealed[8][len(raw[8]):]
    n=struct.unpack_from('<I',embedded,8)[0]
    graph=N.read_cbor(io.BytesIO(embedded[16:16+n]))
    terms={x['term_hash']:x['iri_utf8'] for x in graph['lexicon']}
    triples={(terms[s],terms[p],terms[o]) for s,p,o,_,_,_ in graph['nquins']}
    assert all((a.ASSET,NS+'hasCompartment',target) in triples for target in a.TARGETS.values())
    twin=N.reopen_overlay(C)
    N.preview_overlay(C)
    ver=N.verify_overlay(C)
    named=[a.SLUG+'.10d',a.SLUG+'.sdfb','element.q42',a.SLUG+'.q42']
    matched=N.verify_hmc_members(H,E,named)
    report=validate_model()
    save('native-verification.json',dict(native=stats,raw=N.pin(src),strict=N.pin(twin),roleParents=rig,
        inlineNativeRdfTriples=len(triples),nativeOutputVerification=ver,modelValidation=report,memberParity=matched,archive=N.pin(H)))
    save('preview-source.json',dict(hmc=N.pin(H),nativePrimary=N.pin(L),sourceMember='outputs/'+a.SLUG+'.10d',
        views={name:N.pin(C/'preview'/(name+'-view-assumed.png')) for name in ('front','side','three-quarter')}))

def pin_long(path):
    full=str(path.resolve())
    return N.pin(Path('\\\\?\\'+full)) if len(full)>=249 else N.pin(path)

def handoff():
    records=json.loads((C/'section-evidence.json').read_bytes())
    proof=json.loads((C/'native-verification.json').read_bytes())
    replay=C/'strict'/H.name
    selection=a.HERE/'selection.json'
    files={key:pin_long(path) for key,path in {
       'bundle':H,'leaf':L,'field':E/(a.SLUG+'.sdfb'),'elementVault':E/'element.q42','structureVault':E/(a.SLUG+'.q42')}.items()}
    views={k:N.pin(C/'preview'/(token+'-view-assumed.png')) for k,token in [('front','front'),('side','side'),('threeQuarter','three-quarter')]}
    keys=('section-evidence','semantic-parity','ontology-readback','constituency','native-verification','preview-source','model-validation')
    evidence=[pin_long(C/(k+'.json')) for k in keys]
    evidence.extend(pin_long(E/'verification'/(k+'.json')) for k in ('body-containment','bursal-separation-and-open-route','measured-cell-modes','assembled-topology','assembled-crossings','posterior-trim-occupancy-registration'))
    evidence.append(pin_long(E/'teaching/registered-depot-map.svg'))
    reg=pin_long(C/'section-evidence.json')
    sec=pin_long(C/'section-evidence.json')
    def review(name):
        m=records[name]
        common=('member','sourceSha256','genuineLumenTriangles','rawNativeLumenTriangles','tissueTriangles','offTargetComponents','excludedBoundaryTriangles','boundaryComparison')
        row={k:m[k] for k in common}
        row.update(mode='occupied-interface' if m['mode']!='true-lumen' else 'enclosed',cutawayReceipt=sec)
        if row['mode']=='occupied-interface':
            data=m['radialDepth']
            row.update(intactPrimarySha256=files['leaf']['sha256'],intactTissueSection=m['intactTissueMember'],
                intactTissueIri=m['intactTissueIri'],intactTissueSourceSha256=m['intactTissueSourceSha256'],
                intactRegistrationEvidence=reg,qualifiedIntactTissueTriangles=m['qualifiedIntactTissueTriangles'],
                trueRemovedOccupantCentroidCount=m['trueRemovedOccupantCentroidCount'],radialDepth=[data['dMin'],data['dMax']],
                sameCoordinateInterfaceProof=sec)
        return row
    mains=dict(perirenal=('axial-left-perirenal-posterior-fat-removal-interface','axial-right-perirenal-posterior-fat-removal-interface'),
               scarpa=('axial-left-scarpa-registered-removal-interface','axial-right-scarpa-registered-removal-interface'),
               bursa=('sagittal-retrogastric-bursal-recess-companion',))
    targets={}
    for kind,(name,*peers) in mains.items():
        entry=review(name)
        entry['artifacts']=evidence
        if peers:entry['counterparts']=[review(peer) for peer in peers]
        targets[a.TARGETS[kind]]=entry
    planes={}
    for name in s.DIAG:
        m=records[name]
        planes[name]=dict(member=m['member'],planeAbcd=m['planeAbcd'],rawNativeLumenTriangles=m['rawNativeLumenTriangles'],
                          reason='Exact primary-frame cardinal teaching plane with neutral picks. The exact whole atlas plane preserves untyped native controls. A registered bursal or original-tissue removal companion supplies the verified picks.')
    N.save(selection,dict(job=a.JOB,producer=a.PRODUCER,assetId=a.ASSET,scope=SCOPE,openScope=OPEN,mode='repaired',
                  packageRoot=str(a.HERE),files=files,threeViews=views,strictHmc=pin_long(replay),reviewEvidence=evidence))
    claims={selection,replay,*[Path(x['path']) for x in evidence]}
    claims.update(p for p in C.rglob('*') if p.is_file() and 'strict' not in p.relative_to(C).parts and p.suffix!='.lock')
    N.save(a.HERE/'producer-handoff.json',dict(schema='qualia.anatomy.producer-handoff/v1',wave=83,job=a.JOB,producer=a.PRODUCER,
         assetId=a.ASSET,scope=SCOPE,openScope=OPEN,candidateRun=C.name,packageRoot=str(a.HERE),candidateMember='outputs/'+a.SLUG+'.10d',
         selection=N.pin(selection),hmc=pin_long(H),nativeLeaf=pin_long(L),strictHmc=pin_long(replay),reopenMatch=True,
         sections=records,targetReviews=targets,planeReviews=planes,meshTriangleCount=proof['native']['meshTriangles'],
         artifacts=list(map(pin_long,sorted(claims)))))

if __name__=='__main__':
    actions={'semantic':semantic,'bundle':bundle,'verify':verify,'handoff':handoff}
    for name in sys.argv[1:]:actions[name]()
