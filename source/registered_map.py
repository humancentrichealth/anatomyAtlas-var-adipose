# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Orthographic native projections preserving the exact common adult reference."""
from collections import defaultdict
from html import escape
import math

import author as a
import body_reference as b

OUT=a.RUN/'registered-depot-map.svg'

def group(n):
    if 'brown-adipose' in n:return '#864328'
    if 'retinacula' in n or 'fascia' in n or 'interface-boundary' in n:return '#598c8a'
    if 'bursal' in n:return '#3e86a1'
    if 'reference' in n or 'kidney' in n:return '#a598a4'
    if any(x in n for x in ('epicardial','mesenteric','perirenal','omental')):return '#c88532'
    return '#e5bd63'

def path(mesh,azimuth,at):
    co,si=math.cos(azimuth),math.sin(azimuth)
    def xy(v):
        x,y,z=v
        return (at+225*(x*co+z*si),390-225*y)
    adjacency=defaultdict(list)
    for t in mesh:
        xy0,xy1,xy2=map(xy,t)
        d=(xy1[0]-xy0[0])*(xy2[1]-xy0[1])-(xy1[1]-xy0[1])*(xy2[0]-xy0[0])
        if d==0:continue
        for v,w in zip(t,t[1:]+t[:1]):
            adjacency[tuple(sorted((v,w)))].append(d>0)
    edges=[(u,v) for (u,v),sign in adjacency.items() if len(sign)<2 or min(sign)!=max(sign)]
    def f(p):return ','.join(f'{v:.2f}' for v in xy(p))
    return ''.join('M'+f(p)+'L'+f(q) for p,q in edges)

def fill(mesh,angle,at):
    c,s=math.cos(angle),math.sin(angle)
    def xy(v):
        x,y,z=v
        return (at+225*(x*c+z*s),390-225*y)
    def coord(p):return ','.join(f'{v:.2f}' for v in p)
    faces=[]
    for p,q,r in mesh:
        u,v,w=xy(p),xy(q),xy(r)
        d=(v[0]-u[0])*(w[1]-u[1])-(v[1]-u[1])*(w[0]-u[0])
        if d>0:faces.append('M'+coord(u)+'L'+coord(v)+'L'+coord(w)+'Z')
    return ''.join(faces)

def render():
    body=b.outer()
    leaves=a.RUN/'whole/raw/export/constituents'
    assets={path.stem:a.surface.mesh_surface(path) for path in sorted(leaves.glob('*.10d')) if '-retinacula-cutis-' not in path.stem}
    header='<svg xmlns="http://www.w3.org/2000/svg" width="820" height="480" viewBox="0 0 820 480">'
    rows=[header,f'<!-- {a.native.COPYRIGHT} | {a.native.LICENSE} {a.native.LICENSE_URI} -->',
          '<rect width="820" height="480" fill="#f7f5f0"/>',
          '<text x="35" y="30" font-family="Georgia" font-size="21" fill="#262821">Adipose depots in the common adult reference</text>']
    for at,angle,name in ((152,0,'Anterior'),(400,math.pi/2,'Right lateral'),(648,math.pi,'Posterior')):
        rows.append(f'<g aria-label="{name}">')
        rows.append(f'<path d="{path(body,angle,at)}" fill="none" stroke="#9ca8a2" stroke-width=".70"/>')
        items=sorted(assets.items(),key=lambda q:sum(sum(p[2]*math.cos(angle)-p[0]*math.sin(angle) for p in r) for r in q[1])/(3*len(q[1])))
        for n,mesh in items:
            shade=group(n)
            desc=escape(n.replace('-',' '))
            rows.append(f'<g><title>{desc}</title><path d="{fill(mesh,angle,at)}" fill="{shade}" opacity=".58"/><path d="{path(mesh,angle,at)}" fill="none" stroke="{shade}" stroke-width=".35"/></g>')
        rows.append(f'<text x="{at}" y="416" text-anchor="middle" font-family="Arial" font-size="13" fill="#343731">{name}</text></g>')
    for i,(shade,name) in enumerate([('#e5bd63','Subcutaneous WAT'),('#c88532','Visceral WAT'),('#864328','BAT regions'),('#598c8a','Fascial boundaries'),('#3e86a1','Lesser sac'),('#a598a4','Organ context')]):
        x=29+132*i
        rows.append(f'<circle cx="{x}" cy="447" r="4" fill="{shade}"/><text x="{x+8}" y="451" font-family="Arial" font-size="11" fill="#343731">{name}</text>')
    rows.append('</svg>')
    OUT.write_text('\n'.join(rows)+'\n',encoding='utf-8',newline='\n')

if __name__=='__main__':
    render()
