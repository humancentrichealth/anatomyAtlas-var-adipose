# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Executable independent adipocyte-volume and cell-density geometric teaching witnesses."""
from collections import Counter
from math import dist
from pathlib import Path
import struct

import author as a

def vol(mesh):
    points,faces=mesh
    return abs(sum(
        x[0]*(y[1]*z[2]-y[2]*z[1])+x[1]*(y[2]*z[0]-y[0]*z[2])+x[2]*(y[0]*z[1]-y[1]*z[0])
        for i,j,k in faces for x,y,z in [(points[i],points[j],points[k])]))/6

def cell_volume_mode(shape,center,sigma):
    """Isovolumetric coordinate convention: apply volume ratio 1+0.2 sigma to the depot proxy."""
    ratio=1+.20*sigma
    if not -1 <= sigma <= 1:
        raise ValueError('Mode coordinate must lie within the native basis interval.')
    gain=ratio**(1/3)
    return [[tuple(c+gain*(b-c) for b,c in zip(v,center)) for v in ring] for ring in shape]

def density_mode(material,sigma):
    """Absolute teaching number density in a fixed sampling box, independent of cell radius."""
    if not -1 <= sigma <= 1:
        raise ValueError('Mode coordinate must lie within the native basis interval.')
    baseline=10. if material=='wat' else 16.
    return baseline*(1+.25*sigma)

def volume_poses(rows,outputs):
    forms={
        'wat':(a.p.scarpa(1,'deep-scarpa-adipose'),(44,1028,66)),
        'bat':(a.p.other_parts()['left-cervical-supraclavicular-brown-adipose'][0],(63,1408,-4))}
    for identity,(shape,center) in forms.items():
        for tag,value in [('lower',-.5),('rest',0.),('middle',.25),('higher',.75)]:
            name=identity+'_'+tag
            m=a.loft(rows,name,cell_volume_mode(shape,center,value))
            a0=name+'_leaf'
            rows.append(a.native.invoke(a0,'manifold.compile_10d',f'{{mesh:{m},entity_iri:"{a.ASSET}#V_cell-{name}"}}'))
            outputs[name+'.10d']=a0

def lattice_poses(rows,outputs):
    for material,rr in [('wat',.88),('bat',.66)]:
        for tag,sigma in [('baseline',0.),('raised',.8),('lowered',-.8)]:
            count=round(density_mode(material,sigma))
            parts=[]
            for i in range(count):
                y=20+3*(i//8)
                x=3*(i%4)
                z=3*((i//4)%2)
                key=f'{material}_{tag}_proxy_{i}'
                rings=a.p.lobule(x,y,z,rr,rr,rr,.00,22)
                parts.append((key,a.loft(rows,key,rings),'white' if material=='wat' else 'brown'))
            shape=f'{material}_{tag}_density'
            a.assembly(rows,shape,parts)
            outputs[shape+'.10d']=shape+'.container_10d'

def run():
    folder=a.RUN/'motion'
    rows=a.header()
    outputs={}
    volume_poses(rows,outputs)
    lattice_poses(rows,outputs)
    a.native.execute_vibe(folder,a.native.source(rows,outputs),'motions.hmc')
    volumes={}
    density={}
    for material in ('wat','bat'):
        poses={}
        for tag,value in [('lower',-.5),('rest',0.),('middle',.25),('higher',.75)]:
            leaf=folder/'export'/(material+'_'+tag+'.10d')
            poses[tag]=dict(source=a.native.pin(leaf),sigma=value,volumeM3=vol(a.native.decode_geometry(leaf)),
                            expectedRatio=1+.20*value)
        rest=poses['rest']['volumeM3']
        for state in poses.values():
            ratio=state['volumeM3']/rest
            assert abs(ratio-state['expectedRatio'])<.001,poses
            state['observedVolumeRatio']=ratio
        volumes[material]=poses
        states={}
        for tag,sigma in [('baseline',0.),('raised',.8),('lowered',-.8)]:
            leaf=folder/'export'/(material+'_'+tag+'_density.10d')
            shell=a.native.inspect_leaf(leaf)['shells']
            n=len(shell)
            assert n==round(density_mode(material,sigma))
            states[tag]=dict(source=a.native.pin(leaf),sigma=sigma,sampleNumberDensityCoordinate=density_mode(material,sigma),
                             proxyLeafComponents=n,cellProxyVolumeM3=vol(a.native.decode_geometry(leaf))/n)
        ratios=[state['cellProxyVolumeM3'] for state in states.values()]
        assert max(ratios)/min(ratios)<1.001,states
        density[material]=states
    a.native.save(a.RUN/'measured-cell-modes.json',dict(volumeChanges=volumes,densityChanges=density,
       fixedDensityReplicaBoxM3=.012*.009*.006,basisModeOrder=[{'modeId':1,'iri':a.ASSET+'#V_cell'},
           {'modeId':2,'iri':a.ASSET+'#rho_cell'}],
       scope='Dimensionless continuous control functions with pinned same-chart WAT and BAT volume witnesses. Density changes the number of equal geometry proxies in a fixed local coordinate box at the displayed samples. The samples are not microscopic biological fit data or a physiological model.'))

def seal():
    source=a.RUN/'whole/field/export/section-source.10d'
    p=a.RUN/'whole/raw/export/profile-assembly.10d'
    count=len(a.native.decode_geometry(p)[0])
    rows=a.header()
    basis=f'{{taxon_iri:"http://purl.obolibrary.org/obo/NCBITaxon_9606",target_vertex_count:{count},modes:[{{mode_id:1,eigenvalue:1.0,min_sigma:-1.0,max_sigma:1.0}},{{mode_id:2,eigenvalue:1.0,min_sigma:-1.0,max_sigma:1.0}}]}}'
    rows.append(a.native.invoke('rigged','kinetics.compile_skl2_rig',f'{{source:"sealed_primary",joints:{a.rig()},ssm_basis:{basis}}}'))
    a.native.execute_vibe(a.RUN/'continuous-rig',a.native.source(rows,{a.SLUG+'.10d':'rigged.container_10d'}),'rigged.hmc',
                          [('sealed_primary','10d',source)])

if __name__=='__main__':
    import sys
    (seal if sys.argv[1:]==['seal'] else run)()
