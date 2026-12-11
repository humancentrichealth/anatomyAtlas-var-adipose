# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Anatomically registered adipose profiles in millimetres. Positive Y is superior."""
from math import cos, exp, hypot, pi, sin, sqrt

def loft_radial(series,n=42,relief=.0,phase=0.,medial=None):
    rows=[]
    for k,(y,x,z,rx,rz) in enumerate(series):
        row=[]
        for j in range(n):
            t=2*pi*(j+.137)/n
            c,s=cos(t),sin(t)
            tissue=1+relief*(.53*cos(7*t+.21*k+phase)+.30*sin(11*t-.13*k)+.17*sin(4*t+phase))
            if medial is not None:
                tissue*=1-.31*exp(-((c+medial)/.24)**2)*exp(-((k-(len(series)-1)/2)/3.3)**2)
            row.append((x+rx*c*tissue,y,z+rz*s*tissue))
        rows.append(row)
    return rows

def lobule(cx,cy,cz,rx,hy,rz,r=.10,n=42,phase=0.):
    params=[(-.996,.082),(-.967,.245),(-.88,.46),(-.74,.65),(-.54,.82),(-.29,.94),
            (0,1),(.29,.96),(.54,.84),(.74,.66),(.88,.46),(.968,.24),(.995,.074)]
    return loft_radial([(cy+hy*q,cx+.055*rx*q,cz+.12*rz*q,rx*k,rz*k) for q,k in params],n,r,phase)

def kidney(side,core='kidney'):
    shift=9*side
    ys=[1038,1041,1048,1059,1073,1088,1102,1116,1130,1142,1150,1155]
    stage=[.095,.31,.57,.80,.94,1,.99,.95,.81,.59,.31,.09]
    if core.startswith('fascia') or core=='perirenal-fat':
        delta={'fascia':2.9,'fascia-inner':1.35,'perirenal-fat':0}[core]
        yy=[(y-1098)*1.095+1098+(y-1098)*delta/58 for y in ys]
        rr=[(y+shift,side*(48.5-.067*(y-1098)),-34+(y-1098)*.040, (29+delta)*k+.38,(20.2+delta)*k+.30)
            for y,k in zip(yy,stage)]
        return loft_radial(rr,54,.064,0)
    delta=.40 if core=='renal-interface' else 0.
    rr=[(1098+(y-1098)*(1+delta/50)+shift,side*(48.5-.065*(y-1098)),-32+(y-1098)*.043,
          (20.1+delta)*k+.35,(12.8+delta)*k+.24) for y,k in zip(ys,stage)]
    return loft_radial(rr,54,.043,0,side)

def perirenal_posterior_excision(side,trim=False):
    """Subvolume centred in native posterior renal fat, preserving kidney and peripheral fascia."""
    return lobule(side*48.5,1098+side*9,-49.45,11.4,10.2 if trim else 14.5,2.26,.04,48)

def perirenal_posterior_crop(side):
    """An explicit specimen trim wholly within the actual posterior fat lamella."""
    return lobule(side*48.5,1098+side*9,-49.45,15.2,13.1,3.93,.04,48)

def membrane(cx,cy,wx,hy,cz,thickness,wave=.4):
    """Paired surfaces along the anterior-body curvature, closing only into the tissue footprint."""
    rings=[]
    stages=(-.991,-.95,-.84,-.70,-.52,-.33,-.16,0,.16,.33,.52,.7,.84,.95,.991)
    for j,t in enumerate(stages):
        y=cy+t*hy
        w=wx*(.047 if abs(t)>.98 else (1-t*t)**.45)
        h=thickness*(.33+.67*(1-t*t)**.5)
        ring=[]
        for i in range(44):
            theta=2*pi*(i+.127)/44
            x=cx+w*cos(theta)
            z=cz-.00155*x*x+.010*(y-cy)+h*sin(theta)+wave*cos(theta*5+1)*sin(pi*(t+1)/2)
            ring.append((x,y,z))
        rings.append(ring)
    return rings

def scarpa(side,scope='scarpa-membranous-fascia'):
    # These are independent levels of one lower-anterior wall patch.
    if scope=='scarpa-membranous-fascia':
        return membrane(side*44,1028,39,45,76.5,.72,.13)
    if scope=='deep-scarpa-interface-boundary':
        return membrane(side*44,1028,35,40,68.5,6.00,.31)
    if scope=='deep-scarpa-interface-receptacle':
        return membrane(side*44,1028,32,36,68.5,4.25,.25)
    if scope=='deep-scarpa-adipose':
        return membrane(side*44,1028,31.55,35.55,68.5,3.88,.25)
    raise KeyError(scope)

def greater_omentum():
    params=((957,8,7,57,1.7),(968,6,24,59,3.6),(981,4,44,59.5,4.0),
       (997,1,65,58,4.6),(1017,-1,70,54,4.8),(1038,1,68,51.5,4.7),
       (1060,3,65,51,4.55),(1080,8,59,50.5,4.3),(1102,15,49,49,4.0),
       (1120,23,37,47.2,3.4),(1136,30,19,45.3,2.6),(1144,31,10,43.7,1.3))
    rings=[]
    for k,(y,x,rx,z,rz) in enumerate(params):
        ring=[]
        for j in range(72):
            t=2*pi*(j+.19)/72
            q=x+rx*cos(t)
            fold=(2.55*sin(.14*q+.32*k)+.9*cos(.29*q-.2*k))*(.34+.66*sin(pi*k/(len(params)-1)))
            ring.append((q,y-2-.57*max(0,y-1095),z-3.5-.0016*q*q+rz*sin(t)+fold))
        rings.append(ring)
    return rings

def heart():
    raw=loft_radial([(1187,22,33,3,3),(1194,19,34,11,10),(1207,17,32,19,16),
             (1224,15,30,26,22),(1242,12,30,31,24),(1260,7,26,29,23),(1274,4,22,23,19),
             (1287,1,15,16,13),(1292,1,15,6,6)],52,.08)
    return [[(x,y+23,z) for x,y,z in ring] for ring in raw]

def gastric():
    raw=loft_radial([(1118,48,31,3,2),(1125,47,35,12,7),(1138,42,38,26,10),(1151,34,40,39,14),
                        (1167,27,35,39,16),(1181,24,31,29,13),(1191,31,29,20,10),
                        (1201,36,27,12,7),(1207,37,25,3,3)],55,.065)
    return [[(x,y,z+3.7) for x,y,z in ring] for ring in raw]

def tube(stations,sides=36):
    rings=[]
    for i,(x,y,z,a,b) in enumerate(stations):
        prev=stations[max(0,i-1)]
        nxt=stations[min(i+1,len(stations)-1)]
        tx,ty,tz=(nxt[j]-prev[j] for j in range(3))
        length=sqrt(tx*tx+ty*ty+tz*tz)
        tx,ty,tz=tx/length,ty/length,tz/length
        ux,uy,uz=(0,tz,-ty) if abs(tx)<.9 else (-ty,tx,0)
        l=sqrt(ux*ux+uy*uy+uz*uz)
        ux,uy,uz=ux/l,uy/l,uz/l
        vx,vy,vz=ty*uz-tz*uy,tz*ux-tx*uz,tx*uy-ty*ux
        rings.append([(x+a*ux*cos(t)+b*vx*sin(t),y+a*uy*cos(t)+b*vy*sin(t),z+a*uz*cos(t)+b*vz*sin(t))
                      for j in range(sides) for t in (-2*pi*(j+.175)/sides,)])
    return rings

BURSA=((-30,1170,17,3.9,2.45),(-22,1171,16,4.15,2.64),(-15,1169,15,5.7,3.4),
       (-6,1164,13.5,8.7,4.2),(7,1163,13,14,5.7),(20,1164,12,16.9,6.7),
       (34,1164,12,17.6,6.6),(46,1163,11,14.9,5.8),(55,1162,10,10.2,4.7),
       (63,1160,10,5.4,3.7),(67,1159,9,2.65,2.0))

def bursa():
    """Retrogastric peritoneal sac with a true right epiploic mouth and a lateral blind recess."""
    # Fixed sagittal X stations with matched vertices permit a native annular rim at the right mouth.
    def rim(outer):
        rings=[]
        for i,(x,y,z,ry,rz) in enumerate(BURSA):
            d=(1.32 if outer else 0)
            row=[]
            for j in range(64):
                t=-2*pi*(j+.13)/64
                f=1+.07*cos(3*t)+.035*sin(5*t+i*.28)
                row.append((x,y+(ry+d)*f*cos(t),z+(rz+d)*f*sin(t)))
            rings.append(row)
        return rings
    ou,inn=rim(True),rim(False)
    # A closed solid tip stops the laterally blind recess. Outer and inner meridians meet at the
    # actual open right-hand rim while the blind end caps remain spatially separate.
    return ou,inn

def arm_fat(side,distal):
    """Trimmed posterior subcutis within actual oblique adult arm trajectories."""
    if distal:
        y0,hy=929,49
        f=lambda y:(275-.198*(y-929),2-.036*(y-929))
        wx,wz=11.5,8.6
    else:
        y0,hy=1200,70
        f=lambda y:(221-.265*(y-1200),-19-.075*(y-1200))
        wx,wz=16.5,9.25
    ts=(-.994,-.955,-.86,-.71,-.53,-.29,0,.29,.53,.71,.86,.955,.994)
    stations=[]
    for t in ts:
        y=y0+hy*t
        x,z=f(y)
        k=sqrt(1-t*t)
        stations.append((y,side*x,z,wx*k,wz*k))
    return loft_radial(stations,40,.11)

def other_parts():
    """Native substantive adipose depots plus local organ landmarks in the same world chart."""
    out={}
    out['greater-omental-apron']=(greater_omentum(),'visceral')
    out['cardiac-myocardial-reference']=(heart(),'organ')
    out['gastric-wall-external-reference']=(gastric(),'organ')
    out['pancreatic-bed-reference']=(tube([(-50,1152,-1,4,4),(-39,1151,0,10,7),(-24,1152,0,9,6),
             (-8,1154,-1.5,8,5.7),(8,1155,-2,8,5.2),(24,1156,-3,7,4.9),(40,1159,-4,5.5,4.5),(56,1161,-5,3.2,3)]),'organ')
    out['lesser-omental-fat-from-liver-to-lesser-curvature']=(tube([(-28,1172,34,3.0,1.7),(-25,1169,32.2,4.0,1.9),
           (-23,1166.5,30,4.1,1.8),(-21,1165,27.5,3.6,1.5),(-20,1164,24.8,2.7,1.1),(-18.3,1163,22.4,1.4,.7)]),'visceral')
    out['right-hepatic-inferior-margin-reference']=(lobule(-42,1192,32,35,17,24,.065,50),'organ')
    for i in (-1,1):
        label='left' if i>0 else 'right'
        def add(name,shape,style='white'):out[label+'-'+name]=(shape,style)
        add('pectoral-retromammary-subcutaneous-fat',lobule(i*72,1271,61,26,41,11.5,.15,54))
        add('camper-superficial-abdominal-fat',membrane(i*42,1031,28.5,34.0,81.68,2.18,.50))
        add('scarpa-membranous-fascia',scarpa(i),'fascia')
        add('gluteal-subcutaneous-adipose',lobule(i*77,882,-73,42,43,13,.125,46))
        add('femoral-adipose-layer',lobule(i*136,745,-15,19,112,29,.12,46))
        add('medial-lower-leg-subcutaneous-fat',lobule(i*62,295,-20,16,112,23,.11))
        add('posterior-upper-arm-subcutaneous-fat',arm_fat(i,False))
        add('forearm-subcutaneous-fat',arm_fat(i,True))
        add('buccal-fat-pad',lobule(i*39,1529,17,13,21,16,.18))
        add('cervical-supraclavicular-brown-adipose',lobule(i*63,1408,-4,16,18,11,.245,46),'brown')
        add('interscapular-paraspinal-brown-adipose',lobule(i*35,1355,-75,19,44,11,.225,46),'brown')
        add('epicardial-fat-at-atrioventricular-groove',tube([(i*6,1250,59,2.1,1.6),(i*15,1253,60,3.3,2.4),
            (i*22,1260,59,3.6,2.7),(i*27,1267,57,4.15,3.0),(i*31,1273,54,3.8,2.9),(i*32,1279,49,2.2,2)]),'visceral')
        add('mesenteric-root-and-fat-leaf',tube([(i*7,1109,-5,4.2,2.8),(i*12,1097,0,12.5,5.4),
            (i*17,1081,5,18,6),(i*23,1064,10,20,7.0),(i*30,1045,12,17.8,7.8),(i*43,1021,15,12.6,6.4),
            (i*47,1004,18,5,3.8)]),'visceral')
    return out
