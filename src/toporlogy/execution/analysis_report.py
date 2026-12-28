"""The page about a finished analysis: ``report.html``, one file without network access.

It shows the deformed part with its stresses (drag to turn, wheel to zoom, point at a place to read its value), the
verdicts, the load cases, reactions, refinement, what was noticed about the model, and what the calculation assumes.
The picture is drawn with WebGL 2 from data inside the page: the surface of the part, displacements in 16 bits per
component and stresses in 16 bits, both scaled by their range. That is for looking; exact numbers are in
``results.json`` and ``fields.vtu``."""
from __future__ import annotations

import base64
import json
import math
from collections.abc import Mapping
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.configuration.analysis import touching
from toporlogy.execution.analyse import FAILS, Outcome, stress_measure
from toporlogy.execution.part_breaking import describe_breaking
from toporlogy.execution.part_growth import describe_growth
from toporlogy.execution.report import _CSS, _e, _ticks
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.recovery import recover_stress

__all__ = ["surface", "write_analysis_report"]

_TRIANGLES = {
    "T3": ((0, 1, 2),), "T6": ((0, 3, 5), (3, 1, 4), (5, 4, 2), (3, 4, 5)), "Q4": ((0, 1, 2), (0, 2, 3)),
    "Q9": ((0, 4, 8), (4, 1, 8), (1, 5, 8), (5, 2, 8), (2, 6, 8), (6, 3, 8), (3, 7, 8), (7, 0, 8)),
    "T7": ((0, 3, 6), (3, 1, 6), (1, 4, 6), (4, 2, 6), (2, 5, 6), (5, 0, 6)),
}
_EDGES = {
    "T3": ((0, 1), (1, 2), (2, 0)), "T6": ((0, 3), (3, 1), (1, 4), (4, 2), (2, 5), (5, 0)),
    "Q4": ((0, 1), (1, 2), (2, 3), (3, 0)),
    "Q9": ((0, 4), (4, 1), (1, 5), (5, 2), (2, 6), (6, 3), (3, 7), (7, 0)),
    "T7": ((0, 3), (3, 1), (1, 4), (4, 2), (2, 5), (5, 0)),
}
MOST_TRIANGLES = 600_000


def surface(mesh: Mesh, region: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """What is seen of a mesh: (node, region) of every point (n, 2), triangles (nt, 3) and cell edges (ne, 2) in these
    points, and for every point one (cell, node of the cell) pair to read values from (n, 2). A node on the border of
    two regions is there twice, because stresses jump."""
    ref = mesh.ref
    if mesh.dim == 2:
        cell = np.arange(mesh.n_cells)
        local = np.tile(np.arange(ref.n_nodes), (mesh.n_cells, 1))
        kind = mesh.element
    else:
        f = mesh.boundary_facets()
        cell = f[:, 0]
        local = np.array(ref.facets)[f[:, 1]]
        kind = ref.facet_element
    if len(cell) * len(_TRIANGLES[kind]) > MOST_TRIANGLES and kind in ("T6", "T7", "Q9"):        # corners only
        kind = {"T6": "T3", "T7": "T3", "Q9": "Q4"}[kind]
        local = local[:, :3 if kind == "T3" else 4]
    nodes = mesh.cells[cell[:, None], local]
    code = nodes * (int(region.max()) + 1) + region[cell][:, None]
    uniq, first, back = np.unique(code, return_index=True, return_inverse=True)
    back = back.reshape(code.shape)
    points = np.column_stack([uniq // (int(region.max()) + 1), uniq % (int(region.max()) + 1)])
    at = np.column_stack([np.repeat(cell, local.shape[1])[first], local.ravel()[first]])
    tri = np.concatenate([back[:, t] for t in _TRIANGLES[kind]])
    edge = np.sort(np.concatenate([back[:, e] for e in _EDGES[kind]]), axis=1)
    return points, tri, np.unique(edge, axis=0), at


def _b64(a: np.ndarray, kind: str) -> str:
    return base64.b64encode(np.ascontiguousarray(a, np.dtype(kind).newbyteorder("<")).tobytes()).decode("ascii")


def _short(v: np.ndarray) -> dict[str, Any]:
    lo, hi = float(v.min(initial=0.0)), float(v.max(initial=0.0))
    if len(v):
        lo, hi = float(v.min()), float(v.max())
    scale = (hi - lo) / 65535.0 or 1.0
    return {"lo": lo, "hi": hi, "d": _b64(np.rint((v - lo) / scale), "u2")}


def _data(o: Outcome) -> dict[str, Any]:
    """Everything the picture needs."""
    m, mesh = o.model, o.model.mesh
    points, tri, edge, at = surface(mesh, m.material_of)
    X = mesh.points[points[:, 0]]
    X = np.column_stack([X, np.zeros((len(X), 3 - X.shape[1]))])
    few = len(X) < 40_000
    names = ["von_mises", "max_principal", "min_principal"]
    if few:
        names += ["xx", "yy", "xy"] + (["zz", "yz", "xz"] if m.dim == 3 else ["zz"] if m.plane != "stress" else [])
    label = {"von_mises": "von Mises stress", "max_principal": "largest principal stress",
             "min_principal": "smallest principal stress", "size": "displacement"}
    shown: list[dict[str, Any]] = []

    def move(u: np.ndarray) -> dict[str, Any]:
        d = np.column_stack([u, np.zeros((len(u), 3 - u.shape[1]))])
        top = float(np.abs(d).max(initial=0.0)) or 1.0
        return {"top": top, "d": _b64(np.rint(d / top * 32767.0), "i2")}
    if o.solution is not None:
        for case in o.solution.names:
            r = o.recovered(case)
            s = r.full[at[:, 0], at[:, 1]]
            u = o.solution.displacement(case)[points[:, 0]]
            fields = [{"name": label.get(n, f"stress σ{n}"), "sign": n != "von_mises",
                       **_short(stress_measure(s, n, r.plane, r.nu[at[:, 0]]))} for n in names]
            if o.history is not None and o.history.state(case).plastic is not None:
                fields.append({"name": "equivalent plastic strain", "sign": False,
                               **_short(o.plastic(case)[at[:, 0], at[:, 1]])})
            fields += [{"name": f"index of failure ({FAILS[k]})", "sign": False,
                        **_short(np.nan_to_num(o.failure(case, k))[at[:, 0], at[:, 1]])} for k in o.criteria()]
            fields.append({"name": "displacement", "sign": False, **_short(np.linalg.norm(u, axis=1))})
            shown.append({"name": case, "move": move(u), "fields": fields})
    for name, h in o.heat_states().items():
        q = np.linalg.norm(h.smooth_flux()[at[:, 0], at[:, 1]], axis=1)
        shown.append({"name": "temperature" + ("" if h.t is None else f" at {name}, t = {h.t:.4g}"),
                      "move": move(np.zeros((len(X), 3))), "fields": [
            {"name": "temperature", "sign": False, "low": True, **_short(h.T[points[:, 0]])},           # not from zero
            {"name": "heat flux", "sign": False, **_short(q)}]})
    for i, f in enumerate(o.frequencies):
        u = o.shapes[points[:, 0], :, i]
        size = np.linalg.norm(u, axis=1)
        shown.append({"name": f"mode {i + 1}: {f:.4g} Hz", "wave": True, "move": move(u), "fields": [
            {"name": "displacement (any scale)", "sign": False, **_short(size / (size.max(initial=0.0) or 1.0))}]})
    for said, wave, state, name in [
            *((f"{v.name} Hz, the instant of its largest stress", True, v.state, v.name) for v in o.shaken),
            *((f"{v.name}, the instant of its largest stress", False, v.state, v.name) for v in o.followed)]:
        rec = recover_stress(state, name)
        s = rec.full[at[:, 0], at[:, 1]]
        u = state.displacement(name)[points[:, 0]]
        shown.append({"name": said, "wave": wave, "move": move(u),
                      "fields": [{"name": label["von_mises"], "sign": False,
                                  **_short(stress_measure(s, "von_mises", rec.plane, rec.nu[at[:, 0]]))},
                                 {"name": "displacement", "sign": False, **_short(np.linalg.norm(u, axis=1))}]})
    for b in o.buckled:
        for i, f in enumerate(b.factors):
            u = b.shapes[points[:, 0], :, i]
            size = np.linalg.norm(u, axis=1)
            shown.append({"name": f"{b.case} buckles at {f:.4g} times the load", "wave": True, "move": move(u),
                          "fields": [{"name": "displacement (any scale)", "sign": False,
                                      **_short(size / (size.max(initial=0.0) or 1.0))}]})
    return {"dim": m.dim, "x": _b64(X, "f4"), "tri": _b64(tri, "u4"), "edge": _b64(edge, "u4"), "n": len(X),
            "node": _b64(points[:, 0], "u4"), "cases": shown}


_STYLE = """
.curves{display:flex;flex-wrap:wrap;gap:8px 20px}.curve{flex:1 1 300px;max-width:520px;margin:0 0 10px}
.curve svg{width:100%;display:block;font-size:12px;fill:var(--dim)}.curve figcaption{font-weight:600;font-size:13.5px}
.view{position:relative;height:min(70vh,620px);border-radius:8px;overflow:hidden;background:var(--bg);
touch-action:none}.view canvas{width:100%;height:100%;display:block;cursor:grab;outline-offset:-2px}
.view canvas:active{cursor:grabbing}
.scale{position:absolute;left:14px;top:14px;bottom:14px;pointer-events:none;font-size:12.5px;display:flex;gap:8px}
.scale .bar{width:14px;border-radius:3px;border:1px solid var(--line)}.scale .ticks{position:relative;min-width:80px}
.scale .ticks span{position:absolute;transform:translateY(-50%);font-variant-numeric:tabular-nums;
text-shadow:0 0 3px var(--bg),0 0 3px var(--bg)}
.pin{position:absolute;pointer-events:none;font-size:12.5px;padding:2px 7px;border-radius:6px;background:var(--card);
border:1px solid var(--line);white-space:nowrap}.pin.max{transform:translate(10px,-50%)}
.pin.max::before{content:"";position:absolute;left:-14px;top:50%;width:7px;height:7px;border-radius:50%;
background:var(--ink);transform:translateY(-50%);box-shadow:0 0 0 2px var(--card)}
.tools{display:flex;flex-wrap:wrap;gap:8px 18px;align-items:center;margin:0 0 12px;font-size:14px}
.tools label{display:flex;gap:7px;align-items:center}.tools select,.tools button{font:inherit;color:inherit;
background:var(--card);border:1px solid var(--line);border-radius:7px;padding:4px 9px}
.tools input[type=range]{width:130px}.tools input[type=number]{font:inherit;color:inherit;width:90px;padding:4px 9px;
background:var(--card);border:1px solid var(--line);border-radius:7px}
.tools [hidden]{display:none}.v{font-weight:600}.PASS{color:var(--good)}.FAIL{color:var(--bad)}
.UNVERIFIED{color:var(--warn)}
th.n,td.n{padding-right:22px}ul.find{margin:0;padding-left:20px}ul.find li{margin:4px 0}
"""

_VIEW = r"""
(()=>{const D=JSON.parse(document.getElementById('data').textContent),box=document.querySelector('.view'),
cv=box.querySelector('canvas'),gl=cv.getContext('webgl2',{antialias:true,preserveDrawingBuffer:true});
if(!gl){box.innerHTML='<p style="padding:20px">This browser shows no WebGL 2; the fields are in fields.vtu.</p>';return}
const raw=s=>Uint8Array.from(atob(s),c=>c.charCodeAt(0)).buffer,X=new Float32Array(raw(D.x)),N=D.n,
T=new Uint32Array(raw(D.tri)),E=new Uint32Array(raw(D.edge)),node=new Uint32Array(raw(D.node));
const HEAT=['#e8ebef','#f6dfa4','#f5b655','#ee7d33','#cf4426','#96202f','#54103a'],
TWO=['#0e3d7e','#257de0','#9dc8f7','#e6e6e6','#f5b3ab','#dc3c3d','#7e1420'],BANDS=12;
const rgb=h=>[1,3,5].map(i=>parseInt(h.slice(i,i+2),16));
const ramp=(S,t)=>{const u=Math.min(Math.max(t,0),1)*(S.length-1),i=Math.min(Math.floor(u),S.length-2),a=rgb(S[i]),
b=rgb(S[i+1]);return a.map((v,k)=>Math.round(v+(b[k]-v)*(u-i)))};
const sh=(k,s)=>{const o=gl.createShader(k);gl.shaderSource(o,s);gl.compileShader(o);
if(!gl.getShaderParameter(o,gl.COMPILE_STATUS))throw Error(gl.getShaderInfoLog(o));return o};
const P=gl.createProgram();gl.attachShader(P,sh(gl.VERTEX_SHADER,`#version 300 es
in vec3 x;in vec3 u;in float s;uniform mat3 R;uniform vec3 c;uniform vec2 pan,asp;uniform float zoom,deep,def,back;
out float v;out vec3 q;void main(){vec3 p=R*(x+u*def-c);q=p;v=s;
gl_Position=vec4((p.xy*zoom+pan)*asp,-p.z*deep-back,1.);}`));
gl.attachShader(P,sh(gl.FRAGMENT_SHADER,`#version 300 es
precision highp float;in float v;in vec3 q;uniform sampler2D map;uniform float lo,hi,flat_;uniform vec4 line;out vec4 o;
void main(){if(line.a>0.){o=line;return;}float t=hi>lo?(v-lo)/(hi-lo):0.;
vec3 k=texture(map,vec2(clamp(t,0.001,.999),.5)).rgb;vec3 n=normalize(cross(dFdx(q),dFdy(q)));
float l=flat_>.5?1.:.62+.38*abs(dot(n,normalize(vec3(.35,.5,.8))));o=vec4(k*l,1.);}`));
gl.linkProgram(P);if(!gl.getProgramParameter(P,gl.LINK_STATUS))throw Error(gl.getProgramInfoLog(P));
gl.useProgram(P);
const U=Object.fromEntries(['R','c','pan','asp','zoom','deep','def','back','map','lo','hi','flat_','line'].map(k=>
[k,gl.getUniformLocation(P,k)]));
const buf=(name,size,type,norm)=>{const b=gl.createBuffer(),a=gl.getAttribLocation(P,name);
gl.bindBuffer(gl.ARRAY_BUFFER,b);gl.enableVertexAttribArray(a);gl.vertexAttribPointer(a,size,type,norm,0,0);
return d=>{gl.bindBuffer(gl.ARRAY_BUFFER,b);gl.bufferData(gl.ARRAY_BUFFER,d,gl.STATIC_DRAW)}};
buf('x',3,gl.FLOAT,false)(X);const setU=buf('u',3,gl.SHORT,true),setS=buf('s',1,gl.UNSIGNED_SHORT,true);
const it=gl.createBuffer(),ie=gl.createBuffer();gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,it);
gl.bufferData(gl.ELEMENT_ARRAY_BUFFER,T,gl.STATIC_DRAW);gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,ie);
gl.bufferData(gl.ELEMENT_ARRAY_BUFFER,E,gl.STATIC_DRAW);gl.bindTexture(gl.TEXTURE_2D,gl.createTexture());
gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MIN_FILTER,gl.NEAREST);
gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MAG_FILTER,gl.NEAREST);
let lo=[1/0,1/0,1/0],hi=[-1/0,-1/0,-1/0];for(let i=0;i<3*N;i++){lo[i%3]=Math.min(lo[i%3],X[i]);
hi[i%3]=Math.max(hi[i%3],X[i])}
const c=lo.map((v,i)=>(v+hi[i])/2),size=Math.hypot(...lo.map((v,i)=>hi[i]-v))||1;
const $=id=>document.getElementById(id),sc=$('case'),sf=$('field'),sd=$('def'),bar=box.querySelector('.bar'),
ticks=box.querySelector('.ticks'),pin=box.querySelector('.pin.max'),tip=box.querySelector('.tip'),wave=$('wave'),
lines=$('lines'),cap=$('cap');
D.cases.forEach((k,i)=>sc.add(new Option(k.name,i)));
let R,pan,zoom,K,F,disp,val,rl,rh,phase=1,H=1,W=1,top_=0;
const mul=(A,B)=>[0,1,2].flatMap(i=>[0,1,2].map(j=>A[3*i]*B[j]+A[3*i+1]*B[3+j]+A[3*i+2]*B[6+j]));
const turn=(ax,a)=>{const k=Math.cos(a),s=Math.sin(a);return ax==='x'?[1,0,0,0,k,-s,0,s,k]:ax==='y'?
[k,0,s,0,1,0,-s,0,k]:[k,-s,0,s,k,0,0,0,1]};
const home=v=>{R=D.dim===2||v==='z'?[1,0,0,0,1,0,0,0,1]:v==='x'?[0,1,0,0,0,1,1,0,0]:
v==='y'?[1,0,0,0,0,1,0,-1,0]:mul(turn('x',-1.05),turn('z',-.6));
const f=factor()/32767,m=[1/0,-1/0,1/0,-1/0];for(let i=0;i<N;i+=Math.max(1,N>>13)){
const p=[0,1,2].map(k=>X[3*i+k]+disp[3*i+k]*f-c[k]),a=R[0]*p[0]+R[1]*p[1]+R[2]*p[2],b=R[3]*p[0]+R[4]*p[1]+R[5]*p[2];
m[0]=Math.min(m[0],a);m[1]=Math.max(m[1],a);m[2]=Math.min(m[2],b);m[3]=Math.max(m[3],b)}
const left=W>700?.12:.2;zoom=Math.min((1.9-2*left)*(W/H)/(m[1]-m[0]||1),1.8/(m[3]-m[2]||1));
pan=[-zoom*(m[0]+m[1])/2+left*W/H*.6,-zoom*(m[2]+m[3])/2];draw()};
const num=v=>v===0?'0':Math.abs(v)>=1e5||Math.abs(v)<1e-3?v.toExponential(2):String(Number(v.toPrecision(4)));
function scale(){const S=F.sign?TWO:HEAT,px=new Uint8Array(4*256);
for(let i=0;i<256;i++){const b=(Math.floor(i/256*BANDS)+.5)/BANDS;px.set([...ramp(S,b),255],4*i)}
gl.texImage2D(gl.TEXTURE_2D,0,gl.RGBA,256,1,0,gl.RGBA,gl.UNSIGNED_BYTE,px);
const m=+cap.value>0?+cap.value:F.sign?Math.max(Math.abs(F.lo),Math.abs(F.hi)):F.hi;rh=F.low?(m>F.lo?m:F.lo+1):m||1;
rl=F.sign?-rh:F.low?F.lo:0;
bar.style.background='linear-gradient(to top,'+Array.from({length:BANDS},(_,i)=>{const q=ramp(S,(i+.5)/BANDS);
return`rgb(${q}) ${100*i/BANDS}% ${100*(i+1)/BANDS}%`}).join(',')+')';
ticks.innerHTML='';for(let i=0;i<=BANDS;i+=2){const s=document.createElement('span');
s.style.top=100-100*i/BANDS+'%';s.textContent=num(rl+(rh-rl)*i/BANDS);ticks.append(s)}}
function pick(){K=D.cases[sc.value];const was=sf.selectedIndex;sf.innerHTML='';
K.fields.forEach((f,i)=>sf.add(new Option(f.name,i)));sf.selectedIndex=Math.max(0,Math.min(was,K.fields.length-1));
disp=new Int16Array(raw(K.move.d));setU(disp);wave.parentElement.hidden=!K.wave;if(!K.wave)wave.checked=false;field()}
function field(){F=K.fields[sf.value];val=new Uint16Array(raw(F.d));setS(val);let b=0,best=-1;
for(let i=0;i<N;i++){const a=F.sign?Math.abs(F.lo+val[i]*(F.hi-F.lo)/65535):val[i];if(a>best){best=a;b=i}}top_=b;
cap.value='';scale();draw()}
const value=i=>F.lo+val[i]*(F.hi-F.lo)/65535;
const factor=()=>sd.value/100*.12*size*phase;
const place=i=>{const f=factor()/32767,p=[0,1,2].map(k=>X[3*i+k]+disp[3*i+k]*f-c[k]),q=[0,3,6].map(r=>
R[r]*p[0]+R[r+1]*p[1]+R[r+2]*p[2]);return[(q[0]*zoom+pan[0])*H/2+W/2,H/2-(q[1]*zoom+pan[1])*H/2,q[2]]};
function draw(){if(!R)return;const r=devicePixelRatio||1;W=box.clientWidth;H=box.clientHeight;
if(cv.width!==Math.round(W*r)||cv.height!==Math.round(H*r)){cv.width=Math.round(W*r);cv.height=Math.round(H*r)}
gl.viewport(0,0,cv.width,cv.height);gl.clearColor(0,0,0,0);gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);
gl.enable(gl.DEPTH_TEST);gl.enable(gl.BLEND);
gl.blendFuncSeparate(gl.SRC_ALPHA,gl.ONE_MINUS_SRC_ALPHA,gl.ONE,gl.ONE_MINUS_SRC_ALPHA);
gl.uniformMatrix3fv(U.R,true,R);gl.uniform3fv(U.c,c);gl.uniform2fv(U.pan,pan);gl.uniform2f(U.asp,H/W,1);
gl.uniform1f(U.zoom,zoom);gl.uniform1f(U.deep,.9/size);gl.uniform1f(U.def,factor());
const w=F.hi-F.lo||1;gl.uniform1f(U.lo,(rl-F.lo)/w);gl.uniform1f(U.hi,(rh-F.lo)/w);
gl.uniform1f(U.flat_,D.dim===2?1:0);gl.uniform4f(U.line,0,0,0,0);gl.uniform1f(U.back,-.0008);
gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,it);gl.drawElements(gl.TRIANGLES,T.length,gl.UNSIGNED_INT,0);
if(lines.checked){gl.uniform4f(U.line,.08,.08,.1,.3);gl.uniform1f(U.back,0);
gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,ie);gl.drawElements(gl.LINES,E.length,gl.UNSIGNED_INT,0)}
const[a,b]=place(top_);pin.style.left=a+'px';pin.style.top=b+'px';
pin.textContent=(F.sign?'largest amount ':'largest ')+num(value(top_));
pin.style.visibility=a<0||b<0||a>W-20||b>H?'hidden':'visible'}
const read=e=>{const r=cv.getBoundingClientRect(),x=e.clientX-r.left,y=e.clientY-r.top;let hit=-1,z=-1/0;
for(let i=0;i<N;i++){const[a,b,d]=place(i),q=(a-x)*(a-x)+(b-y)*(b-y),t=d-q*.002/zoom/H;if(q<144&&t>z){z=t;hit=i}}
if(hit<0){tip.style.display='none';return}const p=[0,1,2].slice(0,D.dim).map(k=>num(X[3*hit+k]));
tip.innerHTML='';const s=document.createElement('b');s.textContent=num(value(hit));
tip.append(s,` ${F.name}`,document.createElement('br'),`(${p.join(', ')}) node ${node[hit]}`);tip.style.display='block';
tip.style.left=Math.min(x+14,W-tip.offsetWidth-6)+'px';tip.style.top=Math.max(6,y-tip.offsetHeight-10)+'px'};
const ptr=new Map();let gap=0;cv.addEventListener('pointerdown',e=>{cv.setPointerCapture(e.pointerId);
ptr.set(e.pointerId,[e.clientX,e.clientY]);gap=0;tip.style.display='none'});
cv.addEventListener('pointermove',e=>{const o=ptr.get(e.pointerId);if(!o){read(e);return}
const dx=e.clientX-o[0],dy=e.clientY-o[1];ptr.set(e.pointerId,[e.clientX,e.clientY]);
if(ptr.size===2){const[a,b]=[...ptr.values()],g=Math.hypot(a[0]-b[0],a[1]-b[1]);if(gap)zoom*=g/gap;gap=g;
pan[0]+=dx/H;pan[1]-=dy/H}else if(e.shiftKey||e.buttons===4||D.dim===2){pan[0]+=2*dx/H;pan[1]-=2*dy/H}
else R=mul(mul(turn('x',dy*.008),turn('y',dx*.008)),R);draw()});
for(const n of['pointerup','pointercancel'])cv.addEventListener(n,e=>{ptr.delete(e.pointerId);gap=0});
cv.addEventListener('pointerleave',()=>{tip.style.display='none'});
cv.addEventListener('wheel',e=>{e.preventDefault();const r=cv.getBoundingClientRect(),f=Math.exp(-e.deltaY*.0012),
x=(e.clientX-r.left-W/2)*2/H,y=(H/2-e.clientY+r.top)*2/H;pan=[x+(pan[0]-x)*f,y+(pan[1]-y)*f];zoom*=f;draw()},
{passive:false});
cv.addEventListener('keydown',e=>{const k={ArrowLeft:['y',-.1],ArrowRight:['y',.1],ArrowUp:['x',-.1],
ArrowDown:['x',.1]}[e.key];if(k&&D.dim===3)R=mul(turn(...k),R);else if(e.key==='+')zoom*=1.15;
else if(e.key==='-')zoom/=1.15;else return;e.preventDefault();draw()});
sc.onchange=pick;sf.onchange=field;sd.oninput=draw;lines.onchange=draw;cap.oninput=()=>{scale();draw()};
document.querySelectorAll('[data-view]').forEach(b=>b.onclick=()=>home(b.dataset.view));
let on=false;const step=t=>{if(!wave.checked){on=false;phase=1;draw();return}phase=Math.sin(t*.004);draw();
requestAnimationFrame(step)};wave.onchange=()=>{if(wave.checked&&!on){on=true;requestAnimationFrame(step)}};
W=box.clientWidth;H=box.clientHeight;pick();home('');new ResizeObserver(draw).observe(box)})();
"""


def _n(v: Any) -> str:
    return "–" if v is None else f"{v:.5g}" if isinstance(v, int | float) else _e(v)


def _at(v: Any) -> str:
    return "–" if v is None else ", ".join(f"{x:.4g}" for x in v)


def _table(head: list[str], rows: list[list[str]], numbers: tuple[int, ...] = ()) -> str:
    h = "".join(f"<th{' class=n' if i in numbers else ''}>{_e(t)}</th>" for i, t in enumerate(head))
    body = "".join("<tr>" + "".join(f"<td{' class=n' if i in numbers else ''}>{c}</td>" for i, c in enumerate(r))
                   + "</tr>" for r in rows)
    return f"<div class=scroll><table><thead><tr>{h}</tr></thead><tbody>{body}</tbody></table></div>"


def _card(title: str, inner: str) -> str:
    return f"<section class=card><h2>{_e(title)}</h2>{inner}</section>"


def _limits(r: Mapping[str, Any]) -> str:
    sign = {"PASS": "✓", "FAIL": "✕", "UNVERIFIED": "?"}
    rows = [[f"<span class='v {q['verdict']}'>{sign[q['verdict']]} {q['verdict']}</span>",
             _e(q["what"]) + (f"<br><span class=dim>{_e(q['why'])}</span>" if q.get("why") else ""),
             _n(q["value"]), _n(q["limit"]) + (f" / {q['safety']:g}" if q.get("safety", 1.0) != 1.0 else ""),
             _n(q["reserve"]), f"{100 * q['uncertainty']:.1f} %", _e(q["case"] or "–"), _at(q["at"])]
            for q in r["limits"]]
    text = ("<p class=dim>A verdict compares the numbers of this model with the limit of the file. UNVERIFIED: the "
            "uncertainty of the value reaches the limit, the largest stress still grows when the mesh is refined, or "
            "the strength of a material is missing. An index of failure is 1 where the material fails.</p>")
    return _card("Limits", _table(["", "what", "value", "limit", "reserve factor", "uncertainty", "case", "place"],
                                  rows, (2, 3, 4, 5)) + text)


def _meshes(r: Mapping[str, Any]) -> str:
    """The study on several meshes: what the numbers do, and every share of what they may be off by."""
    if "mesh study" not in r:
        return ""
    t = r["mesh study"]
    size = [m["size"] for m in t["meshes"]]
    rows, curves = [], ""
    for q in (*t["limits"], *t["results"]):
        numbers = all(isinstance(v, int | float) for v in q["values"])
        rows.append([_e(q["what"]) + (f"<br><span class=dim>{_e(q['case'])}</span>" if q["case"] else ""),
                     *(_n(v) for v in q["values"]), "–" if q["order"] is None else f"{q['order']:.2f}",
                     _n(q["limit"]), "unknown" if q["uncertainty"] is None else "±\u00a0" + _n(q["uncertainty"]),
                     _e(q["why"])])
        if numbers and len(curves) < 60_000:
            x, y = list(size), [float(v) for v in q["values"]]
            if q["limit"] is not None:
                x, y = [0.0, *x], [q["limit"], *y]
            curves += _curve(q["what"] + (f", {q['case']}" if q["case"] else ""), "size of the cells", x, y, zero=False)
    n = len(t["meshes"])
    head = ["number", *(f"{m['cells']} cells" for m in t["meshes"]), "order", "tends to", "cells", "why"]
    text = _table(head, rows, tuple(range(1, n + 4)))
    budget = []
    for q in t["limits"]:
        for i, s in enumerate(q["shares"]):
            first = "" if i else f"<span class='v {q['verdict']}'>{q['verdict']}</span> {_e(q['what'])}"
            budget.append([first, _e(s["source"]), "unknown" if s["size"] is None else _n(s["size"]), _e(s["known"]),
                           _e(s["basis"])])
        budget.append(["", "<b>sum of the known</b>", _n(q.get("total")), "", _e(q["verdict why"])])
    text += "<h3>What the limits may be off by</h3>" + _table(["limit", "share", "size", "known by", "basis"], budget,
                                                              (2,))
    return _card("On several meshes", text + f"<div class=curves>{curves}</div><p class=dim>The point at size zero is "
                 "the extrapolated value. The uncertainty of the cells is 1.25 times the distance to it, and is given "
                 "only where the numbers follow an order. Shares are added as they are; an estimate is no bound, and "
                 "what is unknown is not in the sum.</p>" + "".join(f"<p>{_e(v)}</p>" for v in t["notes"]))


def _scatter(r: Mapping[str, Any]) -> str:
    """How often the limits are missed when numbers of the file scatter, and which of them matter."""
    if "scatter" not in r:
        return ""
    t, rows, more = r["scatter"], [], []
    for q in t["limits"]:
        a, b = q["interval"]
        at = {v["at"]: v for v in q["quantiles"]}
        rows.append([f"<span class='v {q['verdict']}'>{q['verdict']}</span>",
                     _e(q["what"]) + (f"<br><span class=dim>{_e(q['why'])}</span>" if q["why"] else ""),
                     f"{100 * q['missed']:.3g} %", f"{100 * a:.2g} – {100 * b:.2g} %", _n(q["mean"]),
                     _n(q["deviation"]),
                     *("–" if k not in at else _n(at[k]["value"]) + ("" if at[k]["reliable"] else " ?")
                       for k in (0.05, 0.5, 0.95))])
        more += [[_e(q["what"]) if i == 0 else "", _e(v["place"]), f"{v['partial']:+.2f}", f"{v['rank']:+.2f}"]
                 for i, v in enumerate(sorted(q["influence"], key=lambda v: -abs(v["partial"])))]
    text = _table(["", "limit", "missed", "95 % interval", "mean", "deviation", "5 %", "median", "95 %"], rows,
                  tuple(range(2, 9)))
    text += "<h3>Which numbers matter</h3>" + _table(["limit", "number", "partial", "plain"], more, (2, 3))
    who = f"; those of the table are like the next one after {t['specimens']} specimens" if t["specimens"] else ""
    lost = f" {t['failed']} draws failed and count as missed." if t["failed"] else ""
    return _card("Numbers that scatter", text + f"<p class=dim>{t['samples']} independent draws{who}. A limit is met "
                 f"if the upper end of the interval is not above {100 * t['probability']:.3g} %.{lost} A question "
                 "mark: fewer than ten draws lie beyond this quantile. Correlations are those of ranks with the "
                 "reserve; the "
                 "partial ones have the effect of the other numbers taken out. The scatter is that of the input: "
                 "errors of the mesh and of the model are not in it.</p>")


def _cases(r: Mapping[str, Any]) -> str:
    rows = [[_e(k), _n(c["largest displacement"]), _n(c["largest von Mises stress"]), _at(c["stress at"]),
             f"{100 * c['stress spread']:.1f} %", f"{100 * c['energy error']:.2f} %", f"{c['balance error']:.0e}"]
            for k, c in r["cases"].items()]
    text = ("<p class=dim>Spread: how far the stresses of the single cells are from the smooth stress at its largest "
            "place. Energy error: estimated part of the strain energy norm that the mesh misses. Balance: what is left "
            "of loads and reactions.</p>")
    return _card("States" if "history" in r else "Load cases", _table(
        ["state" if "history" in r else "case", "largest displacement", "largest von Mises stress", "place", "spread",
         "energy error", "balance"], rows, (1, 2, 4, 5, 6)) + text)


def _curve(title: str, across: str, x: list[float], y: list[float], zero: bool = True) -> str:
    """One line of the steps of a history; every step is a mark that tells its values, of many steps some. ``zero``:
    the scale holds the zero."""
    w, h, x0, x1, y0, y1 = 520, 250, 66, 500, 18, 206
    if len(x) < 2 or max(x) <= min(x) or not np.isfinite([*x, *y]).all():
        return ""
    lo, hi = (min(*y, 0.0), max(*y, 0.0)) if zero else (min(y), max(y))
    hi = hi if hi > lo else lo + 1.0

    def X(v: float) -> float:
        return x0 + (x1 - x0) * (v - min(x)) / (max(x) - min(x))

    def Y(v: float) -> float:
        return y1 - (y1 - y0) * (v - lo) / (hi - lo)
    out = [f'<line x1="{x0}" x2="{x1}" y1="{Y(m):.1f}" y2="{Y(m):.1f}" stroke="var(--line)"/><text x="{x0 - 8}" '
           f'y="{Y(m) + 4:.1f}" text-anchor="end">{m:.4g}</text>' for m in _ticks(lo, hi)]
    out += [f'<text x="{X(m):.1f}" y="{y1 + 18}" text-anchor="middle">{m:.4g}</text>' for m in _ticks(min(x), max(x))]
    d = "L".join(f"{X(a):.1f} {Y(b):.1f}" for a, b in zip(x, y, strict=True))
    out.append(f'<path d="M{d}" fill="none" stroke="var(--s1)" stroke-width="2" stroke-linejoin="round"/>')
    out += [f'<circle cx="{X(a):.1f}" cy="{Y(b):.1f}" r="3.5" fill="var(--s1)"><title>{_e(across)} {a:.5g}: {b:.5g}'
            '</title></circle>' for a, b in list(zip(x, y, strict=True))[::max(1, len(x) // 100)]]
    return (f'<figure class=curve><figcaption>{_e(title)}</figcaption><svg viewBox="0 0 {w} {h}" role="img" '
            f'aria-label="{_e(title)} over {_e(across)}; the table has the numbers">{"".join(out)}'
            f'<text x="{(x0 + x1) / 2}" y="{h - 6}" text-anchor="middle">{_e(across)}</text></svg></figure>')


def _history(r: Mapping[str, Any]) -> str:
    """Curves of the steps, the states of the report, and every step in a table."""
    if "history" not in r:
        return ""
    h, b = r["history"], r["history"]["beyond"]
    every = h["log"]
    log = every if b is None else [q for q in every if q["t"] <= b["start"]]
    t, u = [q["t"] for q in log], [q["displacement"] for q in log]
    curves = _curve("Largest displacement", "time", [0.0, *t], [0.0, *u])
    curves += _curve("Largest von Mises stress in a point of a cell", "time", [0.0, *t],
                     [0.0, *(q["von Mises"] for q in log)])
    if any(q["plastic strain"] for q in log):
        curves += _curve("Largest equivalent plastic strain", "time", [0.0, *t],
                         [0.0, *(q["plastic strain"] or 0.0 for q in log)])
    if b is not None:
        curves += _curve(f"Factor of {b['case']}, beyond t = {_n(b['start'])} as it was found", "largest displacement",
                         [0.0, *(q["displacement"] for q in every)], [0.0, *b["factors"]])
    states = [[_e(k), _n(c["time"]), _n(c.get("largest plastic strain")), _n(c["work"]["loads"]
              + c["work"]["supports"]), _n(c["work"]["stored"]), _n(c["work"]["dissipated"]),
              f"{100 * c['energy imbalance']:.1f} %"] for k, c in r["cases"].items()]
    steps = [[_n(q["t"]), str(q["iterations"]), str(q["rejected"]), f"{q['residual']:.0e}", _n(q["displacement"]),
              _n(q["von Mises"]), _n(q["plastic strain"])] for q in every]
    if b is not None:
        steps = [[*row, _n(f)] for row, f in zip(steps, b["factors"], strict=True)]
    end = "" if h["stopped"] is None else (f"<p class=bad>The history ends at t = {_n(t[-1])}, before its last time: "
                                           f"{_e(h['stopped'])}.</p>")
    text = ("<p class=dim>Time puts the loads in order. Work: of loads and supports since the start. Difference: work "
            "minus the energies (and minus the work against thermal expansion), over the largest work; an error of the "
            "time steps.</p>")
    return _card("Load history", f"{end}<div class=curves>{curves}</div>" + _table(
        ["state", "time", "largest plastic strain", "work", "stored", "dissipated", "difference"], states,
        (1, 2, 3, 4, 5, 6)) + text + f"<details><summary>All {len(every)} steps</summary>" + _table(
        ["time", "iterations", "made shorter", "residual", "largest displacement", "largest von Mises stress",
         "largest plastic strain", *([] if b is None else [f"factor of {_e(b['case'])}"])], steps,
        tuple(range(7 + (b is not None)))) + "</details>")


def _heat(r: Mapping[str, Any]) -> str:
    if "heat" not in r:
        return ""
    h = r["heat"]
    if "states" in h:
        return _heat_in_time(h)
    rows = [[_e(k), _n(v)] for k, v in h["heat into the part"].items()]
    text = (f"<p>Temperatures from {_n(h['coldest'])} at ({_at(h['coldest at'])}) to {_n(h['hottest'])} at "
            f"({_at(h['at'])}).</p><p class=dim>Heat per time that enters through each boundary (negative: leaves); "
            f"together they miss {h['balance error']:.0e} of the sum. Estimated part of the heat flux that the mesh "
            f"misses: {100 * h['energy error']:.2f} %.</p>")
    return _card("Heat", _table(["boundary", "heat into the part"], rows, (1,)) + text + _heat_between(h, h))


def _heat_between(h: Mapping[str, Any], state: Mapping[str, Any]) -> str:
    """The joints of a state and the rooms whose faces see each other."""
    out = ""
    if state.get("joints"):
        out += _table(["joint", "heat across", "area", "mean step of the temperature", "resistance"], [
            [_e(k), _n(v["heat"]), _n(v["area"]), _n(v["drop"]), _n(v["resistance"])]
            for k, v in state["joints"].items()], (1, 2, 3, 4))
    for name, r in h.get("rooms", {}).items():
        out += _table([f"{name}: from", *(f"view of {k}" for k in r["faces"]),
                       *([] if r["closed"] else ["view of the surroundings"])], [
            [_e(k), *(_n(v) for v in row), *([] if r["closed"] else [_n(1.0 - sum(row))])]
            for k, row in zip(r["faces"], r["view"], strict=True)], tuple(range(1, len(r["faces"]) + 2)))
    return out + ("<p class=dim>View: the part of the heat from one face that arrives at the other, if it leaves "
                  "evenly in all directions.</p>" if h.get("rooms") else "")


def _heat_in_time(h: Mapping[str, Any]) -> str:
    """Curves of the steps, the states of the report with the heat through every boundary, and all steps in a table."""
    log, states = h["log"], h["states"]
    t = [q["t"] for q in log]
    total = list(np.cumsum([q["stored"] for q in log]))
    curves = _curve("Hottest place of the part", "time", t, [q["hottest"] for q in log], False)
    curves += _curve("Coldest place of the part", "time", t, [q["coldest"] for q in log], False)
    curves += _curve("Heat stored since the start", "time", [0.0, *t], [0.0, *total])
    rows = [[_e(k), _n(v["time"]), _n(v["coldest"]), _n(v["hottest"]), "–" if v["time error"] is None else
             f"{v['time error']:.2g}", f"{100 * v['energy error']:.1f} %", *(_n(p) for p in v["heat into the part"]
                                                                            .values()), _n(v["stored"])]
            for k, v in states.items()]
    through = [f"through {k}" for k in next(iter(states.values()))["heat into the part"]]
    own = ["from work"] if "from work" in log[0] else []
    steps = [[_n(q["t"]), str(q["iterations"]), _n(q["coldest"]), _n(q["hottest"]), _n(q["held"]), _n(q["convection"]),
              _n(q["radiation"]), _n(q["given"]), *(_n(q[k]) for k in own), _n(q["stored"]), f"{q['balance']:.0e}"]
             for q in log]
    text = (f"<p>Over all steps the temperatures reach from {_n(h['coldest'])} at ({_at(h['coldest at'])}), "
            f"t = {_n(h['coldest time'])}, to {_n(h['hottest'])} at ({_at(h['at'])}), t = {_n(h['hottest time'])}.</p>"
            "<p class=dim>Heat per time that enters through each boundary at the time of the state (negative: leaves), "
            "and what the part stores of it. Error of the steps: largest difference to a run with half as many, for a "
            "method of first order. Error of the mesh: estimated part of the heat flux.</p>")
    return _card("Heat in time", f"<div class=curves>{curves}</div>" + _table(
        ["state", "time", "coldest", "hottest", "error of the steps", "error of the mesh", *through, "stored"], rows,
        tuple(range(1, 7 + len(through)))) + text + f"<details><summary>All {len(log)} steps</summary>" + _table(
        ["time", "iterations", "coldest", "hottest", "heat from held places", "from convection", "from radiation",
         "given", *own, "stored", "missing"], steps, tuple(range(10 + len(own)))) + "</details>"
        + _balance(log[-1]) + _heat_between(h, max(states.values(), key=lambda v: v["time"])))


def _balance(q: Mapping[str, Any]) -> str:
    """Where the work and the heat of a part that heats itself have gone."""
    if "sum of work" not in q:
        return ""
    rows = [("work of loads and supports", "work", 1), ("heat that came in", "heat", 1),
            ("elastic energy", "stored", -1), ("work that stays in the material", "rest", -1),
            ("energy of Kelvin's effect, T α : σ", "kelvin", -1), ("warmth", "warmth", -1)]
    return _table(["energy since the start", "in", "out"], [
        [name, *(_n(q[f"sum of {k}"]) if side == way else "" for side in (1, -1))]
        for name, k, way in rows], (1, 2)) + f"<p class=dim>Missing: {q['missing']:.0e} of the largest of them.</p>"


def _reactions(r: Mapping[str, Any]) -> str:
    rows = [[_e(k), _e(name), _at(f["force"]), _at(f["moment about the origin"])]
            for k, c in r["cases"].items() for name, f in c["reactions"].items()]
    rows += [[_e(k), _e(name), _at(v), "displacements and rotations, or shortening and force of a bolt"]
             for k, c in r["cases"].items() for name, v in c["points"].items()]
    return _card("Reactions and points", _table(["case", "support", "force on the part", "moment about the origin"],
                                                rows)) if rows else ""


def _results(r: Mapping[str, Any]) -> str:
    def value(v: Mapping[str, Any]) -> str:
        if "parts" in v:
            return "<br>".join(f"{_e(p)}: {_n(x)}" for p, x in zip(v["parts"], v["value"], strict=True))
        return _at(v["value"]) if isinstance(v["value"], list) else _n(v["value"])
    rows = [[_e(q["name"]), _e(k), value(v), _at(v.get("at"))] for q in r["results"] for k, v in q["cases"].items()]
    return _card("Results asked for", _table(["result", "case", "value", "place"], rows, (2,))) if rows else ""


def _contacts(r: Mapping[str, Any]) -> str:
    """What passes between faces that touch, case by case."""
    if "contacts" not in r:
        return ""
    rows = [[_e(case), _e(name), _n(t["normal force"]), _n(t["friction"]),
             f"{100 * t['friction used']:.0f} %" if t["friction used"] else "–", f"{100 * t['closed']:.0f} %",
             _n(t["largest pressure"]), _at(t["at"]), _n(t["largest gap"]), _n(t["largest slip"])]
            for case, pairs in r["contacts"].items() for name, t in pairs.items()]
    return _card("Contact", _table(["case", "faces", "presses with", "friction", "of what it can", "touches", "largest "
                                    "pressure", "place", "largest gap", "slip"], rows, (2, 3, 4, 5, 6, 8, 9))
                 + "<p class=dim>Every case and every combination is calculated for itself, the cases of a combination "
                   "one after the other in the order of the file: what friction holds depends on the order, and the "
                   "results of contact do not add up. Pressures are means over the cells around a node.</p>")


def _refinement(r: Mapping[str, Any]) -> str:
    if "refinement" not in r:
        return ""
    q, goal = r["refinement"], r["refinement"].get("goal")
    rows = [[str(i + 1), str(t["cells"]), str(t["unknowns"]), f"{100 * t['error']:.2f} %", _n(t["largest stress"]),
             _at(t["at"]), *([] if goal is None else [f"{t['goal']:.6g}", f"{t['goal error']:+.2g}"])]
            for i, t in enumerate(q["rounds"])]
    end = "The wanted accuracy was reached." if q["reached"] else "The wanted accuracy was not reached."
    if goal is not None:
        end = (f"The mesh was made for one number, the {_e(goal['name'])}"
               + (f" of case {_e(goal['case'])}" if goal["case"] else "") + f": {goal['value']:.6g}, to which the mesh "
               f"probably owes another {goal['error']:+.2g}. This is an estimate and no bound, and says nothing about "
               f"other numbers. {end}")
    return _card("Refinement", _table(["round", "cells", "unknowns", "estimated error", "largest stress", "place",
                                       *([] if goal is None else ["goal", "its error"])],
                                      rows, (0, 1, 2, 3, 4, 6, 7)) + f"<p class=dim>{end}</p>")


def _deviation(r: Mapping[str, Any]) -> str:
    """By how much the part is not the drawn one."""
    if "imperfection" not in r:
        return ""
    rows = [[_e(q["case"]) + (f" with {_e(q['held'])}" if q["held"] else ""), str(q["shape"]), f"{q['size']:g}",
             f"{q['factor']:.5g}"] for q in r["imperfection"] if "file" not in q]
    seen = [[_e(q["file"]), str(q["points"]), f"{q['size']:.4g}", f"{q['mean']:.4g}", f"{q['beyond']} of {q['nodes']}"]
            for q in r["imperfection"] if "file" in q]
    end = ("The history starts from a part that is crooked like this" + ("" if "residual" in r else
           " and free of stress; stresses from its making are not in it") + ", and another shape can carry less.")
    return _card("Deviation from the drawing", (_table(
        ["buckling shape under", "number", "size where it moves most", "factor of the straight part"], rows, (1, 2, 3))
        if rows else "") + (_table(["measured", "points", "largest", "root mean square",
                                    "nodes without a point near them"], seen, (1, 2, 3, 4)) if seen else "")
        + f"<p class=dim>{end}</p>")


def _before(r: Mapping[str, Any]) -> str:
    """Stresses in the part before any load comes."""
    if "residual" not in r:
        return ""
    q = r["residual"]
    rows = [["largest von Mises stress given", f"{q['given']:.5g}"], ["the same in balance", f"{q['left']:.5g}"],
            ["taken away, share of the field", f"{100 * q['changed']:.2g} %"],
            ["largest way on the way there", f"{q['moved']:.3g}"]]
    if q["plastic"] is not None:
        rows.append(["largest plastic strain", f"{q['plastic']:.3g}"])
    return _card("Stresses before the loads", _table(["", ""], rows, (1,)) + "<p class=dim>Stresses that are given or "
                 "measured are not in balance to the last digit. The part finds its balance before the loads come; if "
                 "nothing yields this is the balanced field nearest to the given one, measured by its energy.</p>")


def _records(r: Mapping[str, Any]) -> str:
    """Materials of the catalogue: every number with its source."""
    out = []
    for region, v in r.get("records", {}).items():
        rows = [[_e(q["property"]), (f"law from {q['range'][0]:g} to {q['range'][1]:g} K, " if q["value"] is None else
                                     f"{q['value']:.6g} ") + _e(q["unit"] if q["unit"] != "1" else ""), _e(q["source"])]
                for q in v["values"].values()]
        gone = "; ".join(f"{k}: {why}" for k, why in v["left out"].items())
        at = "at room temperature" if v["at"] is None else f"at {v['at']:g} K"
        out.append(f"<p><b>{_e(region)}</b>: {_e(v['name'])} ({_e(v['id'])}), {_e(v['condition'])}, {at}</p>"
                   + _table(["property", "value", "source"], rows, (1,))
                   + (f"<p class=dim>Left out: {_e(gone)}.</p>" if gone else ""))
    if not out:
        return ""
    return _card("Material data", "".join(out) + "<p class=dim>A basis: 99 % of the material is at least as strong, "
                 "with 95 % confidence; B basis: 90 %. Taken from the sources that are named, not from tests of this "
                 "material; not for the substantiation of airworthiness.</p>")


def _buckling(b: Mapping[str, Any]) -> str:
    """The factors of one load case."""
    title = f"Buckling under {b['case']}" + (f" with {b['held']} acting all the time" if b["held"] else "")
    if not b["factors"]:
        return _card(title, "<p>These loads do not buckle the part in their own direction"
                     + ("" if b["reverse"] is None else f"; turned around they do at {b['reverse']:.4g} times their "
                                                        "size") + ".</p>")
    with_ = {i: [k for k in g if k != i] for g in b["together"] for i in g}
    pressed = b["turning pressure"] is not None
    rows = [[str(i + 1), f"{f:.5g}", f"{100 * e:.2g} %", ", ".join(map(str, with_.get(i + 1) or [])) or "–"]
            for i, (f, e) in enumerate(zip(b["factors"], b["errors"], strict=True))]
    text = ("<p class=dim>The load times a factor makes the part, as straight and as elastic as it was drawn, leave "
            "its shape for the one shown above. A real part is crooked and yields; thin shells collapse at a small "
            "part of the factor. Shapes with the same factor belong together: any mixture of them is one, too.</p>")
    if pressed:
        both = [", ".join(f"{v:.5g}" for v in b[k]) or "none" for k in ("turning pressure", "straight pressure")]
        text = (f"<p>With pressures that turn with their faces: {both[0]}. With pressures that keep their direction: "
                f"{both[1]}. The case that buckles first is shown.</p>") + text
    known = {True: "✓ counted: no smaller factor was missed", False: "! a factor was missed",
             None: "? it could not be counted whether a factor was missed"}[b["counted"]]
    return _card(title, _table(["shape", "factor", "estimated error", "same as"], rows, (0, 1, 2)) + f"<p>{known}</p>"
                 + text)


def _response(q: Mapping[str, Any]) -> str:
    """One load, or the supports, that swing: curves on logarithmic scales, the largest amplitudes, the stresses."""
    act = f"{q['load']} swings" if q["base"] is None else (
        f"all supports move with an acceleration of {q['base']['acceleration']:g} along "
        f"({', '.join(f'{v:g}' for v in q['base']['along'])})")
    how = f"every mode with {100 * q['damping']:g} % of critical damping" if q["damping"] is not None else (
        "loss factor " + (", ".join(f"{k} {v:g}" for k, v in q["loss"].items()) if isinstance(q["loss"], Mapping)
                          else f"{q['loss']:g}"))
    m = q["modes"]
    head = (f"<p>{_e(act)} between {q['from']:g} and {q['to']:g} Hz" + (
        f" while {_e(q['under'])} acts" if q["under"] else "") + f"; {_e(how)}. {m['in the band']} natural "
        f"frequencies lie in the band, {m['used']} modes and the static answer of the others make the curves.</p>")
    curves = "".join(_spectrum(f"{w['name']}: {w['take']} along {w['along']}", w["curve"]["frequency"],
                               w["curve"]["size"], w["frequency"], w["value"]) for w in q["watch"])
    rows = [[_e(w["name"]), f"{w['take']} {w['along']}", f"{w['value']:.5g}", f"{w['frequency']:.6g} Hz",
             f"{w['bounds'][0]:.5g} to {w['bounds'][1]:.5g}", f"{w['check']:.1g}"] for w in q["watch"]]
    s = q["stress"]
    text = (f"<p>Largest von Mises stress {_n(s['value'])} at {s['frequency']:.6g} Hz, {_at(s['at'])}, among those at "
            "the natural frequencies in the band, at its ends and where a watched place moves most.</p>"
            f"<p class=dim>The largest amplitude lies between the bounds; no sweep can miss it. The last column is "
            f"the difference from a second way ({_e(q['checked'])}).</p>")
    return _card(f"Response to {q['name']}", head + curves + _table(
        ["place", "motion", "largest", "at", "proven between", "difference"], rows, (2, 3, 4, 5)) + text)


def _spectrum(title: str, x: list[float], y: list[float], at: float, top: float) -> str:
    """An amplitude over the frequency, both on logarithmic scales, with its largest value marked."""
    w, h, x0, x1, y0, y1 = 520, 250, 66, 500, 18, 206
    v = np.maximum(np.asarray(y, float), 1e-300)
    a, b = np.log10(np.asarray(x, float)), np.log10(v)
    hi = math.ceil(max(float(b.max()), math.log10(max(top, 1e-300))) - 1e-9)
    lo = max(math.floor(float(b.min()) + 1e-9), hi - 6)
    lo = lo if lo < hi else hi - 1

    def X(u: float) -> float:
        return x0 + (x1 - x0) * (u - float(a[0])) / (float(a[-1]) - float(a[0]))

    def Y(u: float) -> float:
        return y1 - (y1 - y0) * (max(u, lo) - lo) / (hi - lo)
    out = [f'<line x1="{x0}" x2="{x1}" y1="{Y(m):.1f}" y2="{Y(m):.1f}" stroke="var(--line)"/><text x="{x0 - 8}" '
           f'y="{Y(m) + 4:.1f}" text-anchor="end">1e{m}</text>' for m in range(lo, hi + 1)]
    marks = [k * 10.0 ** p for p in range(math.floor(float(a[0])), math.ceil(float(a[-1])) + 1) for k in (1, 2, 5)]
    marks = [m for m in marks if x[0] <= m <= x[-1]]
    marks = marks if len(marks) <= 7 else [m for m in marks if f"{m:e}"[0] == "1"]
    out += [f'<text x="{X(math.log10(m)):.1f}" y="{y1 + 18}" text-anchor="middle">{m:g}</text>' for m in marks]
    d = "L".join(f"{X(p):.1f} {Y(q):.1f}" for p, q in zip(a.tolist(), b.tolist(), strict=True))
    out.append(f'<path d="M{d}" fill="none" stroke="var(--s1)" stroke-width="2" stroke-linejoin="round"/>')
    px, py = X(math.log10(at)), Y(math.log10(max(top, 1e-300)))
    side = "end" if px > 0.7 * x1 else "start"
    out.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="4.5" fill="var(--s1)" stroke="var(--card)" stroke-width="2">'
               f'<title>{top:.5g} at {at:.6g} Hz</title></circle><text x="{px + (-9 if side == "end" else 9):.1f}" '
               f'y="{max(py + 4, 14):.1f}" text-anchor="{side}">{top:.4g} at {at:.4g} Hz</text>')
    return (f'<figure class=curve><figcaption>{_e(title)}</figcaption><svg viewBox="0 0 {w} {h}" role="img" '
            f'aria-label="{_e(title)} over the frequency; the table has the largest value">{"".join(out)}'
            f'<text x="{(x0 + x1) / 2}" y="{h - 6}" text-anchor="middle">frequency in Hz</text></svg></figure>')


def _life(t: Mapping[str, Any]) -> str:
    """The worst place of one programme of loads: life, the cycles there, and the curve of the material with them."""
    title = f"Life under {t['name']}"
    if "at" not in t:
        return _card(title, "<p>No material of the part has a life curve.</p>")
    n = "normal to (" + _at(t["normal"]) + ")"
    plane = f"the normal stress of the plane {n}" if t["kind"] == "normal" else \
        f"twice the shear stress of the plane {n} in the direction ({_at(t['direction'])})"
    said = "Without end: no cycle does damage" if t["life"] is None else f"{t['life']:.3g} programmes" + (
        "" if t["least"] is None else f", at least {t['least']:.3g}") + (
        "" if t["most"] is None else f" and at most {t['most']:.3g}")
    rows = [[_n(c["count"]), _n(c["amplitude"]), _n(c["mean"]), _n(c["equivalent"]), "without end" if c["life"] is None
             else _n(c["life"]), f"{100 * c['share']:.1f} %",
             _e("; ".join(", ".join(f"{k} {v:g}" for k, v in c[w].items() if v != 0.0) or "no load"
                          for w in ("from", "to")))] for c in t["cycles"]]
    c = t["curve"]
    more = "" if t["kinds of cycles"] <= len(rows) else f" The {len(rows)} that do most of {t['kinds of cycles']}."
    head = f"<p>{_e(said)}, at ({_at(t['at'])}), by {_e(plane)}.</p>"
    text = (f"<p class=dim>Cycles of one programme there, those between its blocks included.{more} Equivalent: the "
            f"fully reversed amplitude that does the same, mean stress by {_e(c['mean'])}. At least and at most: "
            "without the prolonged part of the curve, and with the stress larger and smaller by "
            f"{100 * t['mesh']:.1f} %, the difference between single cells and the smooth stress at this place. "
            "Miner's rule: the order of the loads does not count. Curve: "
            f"{_e(c['source'] or 'the file does not say where it comes from')}.</p>")
    names = ["cycles", "amplitude", "mean", "equivalent", "cycles to failure", "share of the damage",
             "between the loads"]
    return _card(title, head + _life_chart(t) + _table(names, rows, (0, 1, 2, 3, 4, 5)) + text)


def _life_chart(t: Mapping[str, Any]) -> str:
    """Amplitude over cycles, both logarithmic: the curve, prolonged where it has no data, and how often every cycle
    comes in one programme."""
    N, s = np.array(t["curve"]["cycles"]), np.array(t["curve"]["amplitude"])
    own = [(c["count"], c["equivalent"], c["life"]) for c in t["cycles"] if c["equivalent"] and c["share"] > 1e-6]
    if not own:
        return ""
    w, h, x0, x1, y0, y1 = 520, 270, 66, 500, 18, 222
    slope = [math.log(s[i + 1] / s[i]) / math.log(N[i + 1] / N[i]) for i in (0, len(N) - 2)]
    low, high = min(1.0, *(q[0] for q in own)), max(N[-1], *(q[2] or 0.0 for q in own)) * 2.0
    left = s[0] * (low / N[0]) ** slope[0]
    right = s[-1] * (high / N[-1]) ** slope[1]
    ends = [math.log10(v) for v in (low, high)]
    top = min(left, 3.0 * max(s[0], *(q[1] for q in own)))
    up = [math.log10(0.8 * min(right, *(q[1] for q in own))), math.log10(1.2 * top)]

    def X(v: float) -> float:
        return x0 + (x1 - x0) * (math.log10(v) - ends[0]) / (ends[1] - ends[0])

    def Y(v: float) -> float:
        return y1 - (y1 - y0) * (math.log10(v) - up[0]) / (up[1] - up[0])
    out = [f'<line x1="{x0}" x2="{x1}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" stroke="var(--line)"/><text x="{x0 - 8}" '
           f'y="{Y(v) + 4:.1f}" text-anchor="end">{v:.4g}</text>' for v in _decades(up)]
    step = max(1, math.ceil((ends[1] - ends[0]) / 7))
    out += [f'<text x="{X(10.0 ** k):.1f}" y="{y1 + 18}" text-anchor="middle">10<tspan dy="-5" font-size="9">{k}'
            '</tspan></text>' for k in range(math.ceil(ends[0]), math.floor(ends[1]) + 1, step)]

    def line(points: list[tuple[float, float]], dash: str = "") -> str:
        d = "L".join(f"{X(a):.1f} {Y(b):.1f}" for a, b in points)
        return f'<path d="M{d}" fill="none" stroke="var(--s1)" stroke-width="2"{dash} stroke-linejoin="round"/>'
    start = max(low, N[0] * (top / s[0]) ** (1.0 / slope[0]))
    beyond = ' stroke-dasharray="3 5"'
    if start < N[0]:
        out.append(line([(start, s[0] * (start / N[0]) ** slope[0]), (N[0], s[0])], beyond))
    out += [line(list(zip(N, s, strict=True))), line([(N[-1], s[-1]), (high, right)], beyond)]
    out += [f'<circle cx="{X(n):.1f}" cy="{Y(e):.1f}" r="4.5" fill="var(--s2)" stroke="var(--card)" stroke-width="2">'
            f'<title>{n:.5g} cycles of the equivalent amplitude {e:.5g}</title></circle>' for n, e, _ in own]
    key = ('<p class=dim><svg width=26 height=10 aria-hidden=true><path d="M1 5H25" stroke="var(--s1)" stroke-width=2 '
           '/></svg> life curve, dotted where it has no data &ensp; <svg width=12 height=12 aria-hidden=true><circle '
           'cx=6 cy=6 r=4.5 fill="var(--s2)"/></svg> cycles of one programme; the farther left of the curve, the less '
           "damage</p>")
    return (f'<figure class=curve><figcaption>Equivalent amplitude over cycles</figcaption><svg viewBox="0 0 {w} {h}" '
            f'role="img" aria-label="life curve and the cycles of one programme; the table has the numbers">'
            f'{"".join(out)}<text x="{(x0 + x1) / 2}" y="{h - 6}" text-anchor="middle">cycles</text></svg></figure>'
            + key)


def _growth(t: Mapping[str, Any]) -> str:
    """How a crack grows under a programme: its length over the programmes, the way, what happens on it."""
    head = "".join(f"<p>{_e(line.strip())}</p>" for line in describe_growth(t)[:1])
    c = t.get("curve")
    chart = "" if c is None else _curve("Length of the crack", "programmes", c["rounds"], c["length"], zero=False)
    events = [[_n(e["rounds"]), _n(e["length"]), _e(e["what"])] for e in t["events"]]
    steps = [[_n(s["grown"]), _at(s["at"]), f"{round(s['turn'], 1) + 0.0:.1f}°", _n(s["K"]),
              f"{100 * s['uncertainty']:.1f} %",
              "–" if s["rounds"] is None else _n(s["rounds"])] for s in t["steps"]]
    text = ("<p class=dim>Every line of the lower table is a mesh of its own with the crack one piece longer. K: the "
            "largest one of the programme, for the direction that the crack takes there. At least: without the effect "
            "of overloads, inside the measured range of the law, with K larger by its error, and to the end of small "
            "plastic zones. The scatter of a law of crack growth, often a factor of two between tests, is in none of "
            "these numbers; the safety of a limit is for that.</p>")
    return _card(f"Growth of crack {t['crack']} under {t['programme']}", head + chart
                 + (_table(["programmes", "length", "what happens"], events, (0, 1)) if events else "")
                 + _table(["grown", "tip at", "turns by", "K", "error of K", "programmes"], steps, (0, 2, 3, 4, 5))
                 + text)


def _motion(t: Mapping[str, Any]) -> str:
    """A motion step by step: energies, forces of the contacts, watched places, the stresses over the time."""
    s, e, c = t["stress"], t["energy"], t["curves"]
    how = [f"{t['steps']} steps of {t['step']:.4g}"]
    if t["start"]:
        how.append(f"let go from {t['start']}")
    if t["loads"]:
        how.append(f"under {', '.join(t['loads'])}")
    if t["contacts"]:
        how.append(f"restitution of the nodes that meet {t['restitution']:g}")
    if t["damping"]:
        how.append(f"damping {100 * t['damping']['ratio']:g} % at {t['damping']['at']:g} Hz, more above and less below")
    head = (f"<p>{_e(', '.join(how))}. Largest von Mises stress <b>{_n(s['value'])}</b> at the time {s['time']:.5g}, "
            f"({_at(s['at'])}).</p>")
    x = [v[0] for v in s["each"]]
    charts = _curve("Largest von Mises stress of the part", "time", x, [v[1] for v in s["each"]]) + _two_curves(
        "Energy", c["time"], c["kinetic"], c["strain"], "kinetic", "strain", False, "time")
    charts += "".join(_curve(f"Force of {k}, mean over {v['over']:.3g}", "time", c["time"], v["curve"])
                      for k, v in t["contacts"].items() if v["first"] is not None)
    charts += "".join(_curve(f"{w['name']}: {w['take']} {w['along']}", "time", c["time"], w["curve"])
                      for w in t["watch"])
    rows = [[f"{w['take']} {w['along']} of {_e(w['name'])}", _n(w["value"]), f"{w['time']:.5g}",
             f"{100 * w['step']:.2g} %"] for w in t["watch"]]
    rows.append(["von Mises stress", _n(s["value"]), f"{s['time']:.5g}", f"{100 * s['step']:.2g} %"])
    rows += [[f"impulse of {_e(k)}", _n(v["impulse"]), "–" if v["first"] is None else
              f"{v['first']:.5g} to {v['last']:.5g}", f"{100 * v['step']:.2g} %"] for k, v in t["contacts"].items()]
    parts = [[k, _n(e[k])] for k in ("kinetic at the start", "strain at the start", "work of the loads",
                                     "largest strain energy", "kinetic at the end", "strain at the end", "damped",
                                     "lost in impacts")]
    text = (f"<p class=dim>The stresses are those of {s['instants']} instants, the largest strain energy and the "
            "largest force among them; for a moment between them a stress can be larger. The last column is the change "
            "when the steps are twice as long. An impact takes energy or leaves it, it never adds any: the balance "
            f"closes to {e['balance']:.0e} of the largest energy. Small displacements: a part that turns while it "
            "flies is not described.</p>")
    return _card(f"Motion {t['name']}", head + charts + _table(["largest", "value", "at the time", "twice the step"],
                                                               rows, (1, 2, 3)) + _table(["energy", ""], parts, (1,))
                 + text)


def _modal_test(t: Mapping[str, Any]) -> str:
    """A vibration test beside the calculation: the measured response with the modes that were found in it, the pairs,
    the sensors that were held back, the numbers that were sought."""
    rows = []
    for i, v in enumerate(t["modes"], 1):
        mine = ["–"] * 4 if v["calculated"] is None else [
            str(v["mode"]), f"{v['calculated']:.6g} Hz", f"{100 * (v['calculated'] / v['measured'] - 1.0):+.2f} %",
            f"{v['mac']:.2f}"]
        rows.append([str(i), f"{v['measured']:.6g} ± {v['error']:.1g} Hz",
                     f"{100 * v['damping']:.3g} ± {100 * v['damping error']:.1g} %", *mine])
    how = f"{t['blows']} blows" if t["blows"] else f"{t['segments']:.3g} segments" if math.isfinite(t["segments"]) \
        else "responses"
    head = (f"<p>{_e(t['data'])}: {how}, lines {t['spacing']:.3g} Hz apart, {len(rows)} modes between "
            f"{t['band'][0]:g} and {t['band'][1]:g} Hz." + (f" Source: {_e(t['source'])}." if t["source"] else "") + (
                " <b>The data were made by a program.</b>" if t["kind"] == "synthetic" else "") + "</p>")
    weak = [f"{v['mode']} ({v['calculated']:.5g} Hz, {100 * v['strength']:.2g} % as strong as the strongest)"
            for v in t["not measured"]]
    text = f"<p>Calculated in this band and not found in the test: mode {_e(', '.join(weak))}.</p>" if weak else ""
    if t["hold_out"]:
        text += _table(["sensor that was held back", "not explained", "alike"], [
            [_e(v["sensor"]), f"{100 * v['far']:.2g} %", f"{v['frac']:.3f}"] for v in t["hold_out"]], (1, 2))
    if t["update"]:
        u = t["update"]
        text += "<h3>Numbers that would agree with the test</h3>" + _table(
            ["number of the file", "there", "sought", "error bar over the one before"],
            [[_e(v["place"]), _n(v["of the file"]), f"{v['sought']:.5g} ± {v['error']:.2g}", f"{v['seen']:.2g}"]
             for v in u["numbers"]], (1, 2, 3)) + _table(
            ["measured", "before", "with these numbers", "MAC"],
            [[f"{v['measured']:.6g} Hz", f"{100 * (v['before'] / v['measured'] - 1.0):+.2f} %",
              f"{100 * (v['after'] / v['measured'] - 1.0):+.3f} %", f"{v['mac']:.2f}"] for v in u["modes"]],
            (0, 1, 2, 3))
    text += ("<p class=dim>Shapes are compared at the sensors only (MAC, 1: alike). Error bars are those of scatter; "
             "an error that every segment has is not in them. A sensor that was held back had no part in anything "
             "above; its response is compared with the calculated shapes and masses at the measured frequencies and "
             "dampings. The analysis itself was made with the numbers of the file.</p>")
    c = t["curves"]
    return _card(f"Modal test {t['name']}", head + _two_curves(
        "Response, root mean square over the sensors and forces", c["f"], c["measured"], c["modes"], "measured",
        "sum of the modes found") + _table(["", "measured", "damping", "calculated mode", "frequency", "off", "MAC"],
                                           rows, (0, 1, 2, 3, 4, 5, 6)) + text)


def _two_curves(title: str, x: list[float], y: list[float], z: list[float], one: str, other: str,
                logs: bool = True, across: str = "frequency in Hz") -> str:
    """Two quantities, a thick line and a thin one on it; ``logs``: on a logarithmic scale of their size."""
    w, h, x0, x1, y0, y1 = 520, 270, 66, 500, 34, 226
    both = np.array([y, z], float)
    marks: list[tuple[float, str]]
    if logs:
        both = np.log10(np.maximum(both, 1e-300))
        hi = float(math.ceil(float(both.max()) - 1e-9))
        lo = max(float(math.floor(float(both.min()) + 1e-9)), hi - 6.0)
        lo = lo if lo < hi else hi - 1.0
        marks = [(float(m), f"1e{m}") for m in range(int(lo), int(hi) + 1)]
    else:
        lo, hi = min(float(both.min()), 0.0), max(float(both.max()), 1e-300)
        marks = [(m, f"{m:.4g}") for m in _ticks(lo, hi)]

    def X(v: float) -> float:
        return x0 + (x1 - x0) * (v - x[0]) / (x[-1] - x[0])

    def Y(v: float) -> float:
        return y1 - (y1 - y0) * (max(v, lo) - lo) / (hi - lo)
    out = [f'<line x1="{x0}" x2="{x1}" y1="{Y(m):.1f}" y2="{Y(m):.1f}" stroke="var(--line)"/><text x="{x0 - 8}" '
           f'y="{Y(m) + 4:.1f}" text-anchor="end">{told}</text>' for m, told in marks]
    out += [f'<text x="{X(m):.1f}" y="{y1 + 18}" text-anchor="middle">{m:.4g}</text>' for m in _ticks(x[0], x[-1])]
    for row, colour, wide in ((both[0], "var(--s1)", 4.5), (both[1], "var(--s2)", 1.6)):
        d = "L".join(f"{X(a):.1f} {Y(b):.1f}" for a, b in zip(x, row.tolist(), strict=True))
        out.append(f'<path d="M{d}" fill="none" stroke="{colour}" stroke-width="{wide}" stroke-linejoin="round"/>')
    for i, (name, colour, wide) in enumerate(((one, "var(--s1)", 4.5), (other, "var(--s2)", 1.6))):
        at = x0 + 170 * i
        out.append(f'<line x1="{at}" x2="{at + 22}" y1="16" y2="16" stroke="{colour}" stroke-width="{wide}"/>'
                   f'<text x="{at + 28}" y="20">{_e(name)}</text>')
    return (f'<figure class=curve><figcaption>{_e(title)}</figcaption><svg viewBox="0 0 {w} {h}" role="img" '
            f'aria-label="{_e(title)}: {_e(one)} and {_e(other)}; the table has the numbers">'
            f'{"".join(out)}<text x="{(x0 + x1) / 2}" y="{h - 6}" text-anchor="middle">{_e(across)}</text></svg>'
            "</figure>")


def _breaking(t: Mapping[str, Any]) -> str:
    """How a part breaks: its load over the way, the stiffness that is left, the meshes that were tried."""
    p, k = t["path"], int(np.argmax(t["path"]["load"]))
    head = "".join(f"<p>{_e(line)}</p>" for line in describe_breaking(t))
    chart = _curve("Load until it is broken", "way that does work with the loads", p["moved"], p["load"]) + _curve(
        "Stiffness left over the energy of the crack", "energy of the crack", p["crack"], p["left"])
    rounds = [[str(q["cells"]), _n(q["width"]), _n(q["carries"])] for q in t["rounds"]]
    e = t["energy"]
    rows = [["energy of the crack at the end", _n(e["crack"])], ["work that did not come back", _n(e["dissipated"])],
            ["work until the largest load", _n(e["work to the peak"])],
            ["lost over the energy of the crack, at the largest load", _n(e["over the crack at the peak"])],
            ["the crack began at", ", ".join(_n(v) for v in t["began"] or [])],
            ["E energy / strength²", _n(t["length of the material"])], ["steps", str(len(p["load"]))],
            ["step with the largest load", str(k)]]
    text = ("<p class=dim>The load is not given but follows the crack: every step gives the crack a little more energy "
            "and finds the load that goes with it, also where the part would break at once on a machine. The part was "
            "broken anew on every mesh, with a crack half as wide; how much the last two answers differ is the "
            "uncertainty. fields: breaking_….vtu has the damage. The strength is one number for the whole part: real "
            "brittle parts scatter, and large ones are weaker than small ones.</p>")
    return _card(f"Breaking under {t['case']}", head + chart + _table(
        ["cells", "width of the crack", "carries"], rounds, (0, 1, 2)) + _table(["", ""], rows, (1,)) + text)


def _decades(up: list[float]) -> list[float]:
    """Round values for a logarithmic axis from 10^up[0] to 10^up[1]."""
    marks = [m * 10.0 ** k for k in range(math.floor(up[0]), math.ceil(up[1]) + 1) for m in (1, 2, 5)]
    marks = [v for v in marks if up[0] <= math.log10(v) <= up[1]]
    return marks if len(marks) <= 7 else [v for v in marks if f"{v:e}"[0] == "1"]


def _model(o: Outcome) -> str:
    r, a = o.summary, o.analysis
    m = r["mesh"]
    unit = "as given in the file (one consistent set)"
    if r["units"]:
        unit = f"length {r['units'][0]}, force {r['units'][1]}, time s"

    def said(sign: str, v: Any) -> str:
        if not isinstance(v, Mapping):
            return f"{sign} = {v:g}"
        t = v.get("table")
        return f"{sign} = law {v['law']}" if t is None else f"{sign} = {t[0][1]:g} at {t[0][0]:g} to {t[-1][1]:g} at " \
            f"{t[-1][0]:g} ({len(t)} pairs)"
    mats = "; ".join((f"{k}: " if k else "") + ", ".join(
        said(sign, v[key]) for sign, key in (("E", "E"), ("ν", "nu"), ("ρ", "rho"), ("α", "alpha"), ("k", "k"),
                                             ("c", "c"))
        if v.get(key) is not None and (v[key] or key in ("E", "nu"))) for k, v in a.spec["materials"].items())
    solver = r.get("solver", {})
    how = solver.get("method", "–") + (f", {solver['iterations']} iterations" if "iterations" in solver else "") + (
        f", backward error {solver['backward_error']:.0e}" if "backward_error" in solver else "")
    around = a.spec["plane"] == "axisymmetric"
    kind = "solid" if a.dim == 3 else "body of revolution; x is the distance from the axis, stress σzz is around " \
        "it, forces are those of the whole turn" if around else \
        f"plane {a.spec['plane']}, thickness {a.spec['thickness']:g}"
    rows = [["mesh", f"{m['cells']} cells {m['element']}, {m['nodes']} nodes, {m['unknowns']} unknowns"],
            ["material", _e(mats)], ["solver", _e(how)], ["units", _e(unit)],
            *([["strengths", _e(_strengths(a.spec["materials"]))]] if o.criteria() else []),
            *([["laws", _e(_laws(a.spec["materials"]))]] if a.spec["history"] is not None else []),
            ["kind", _e(kind)],
            ["time", f"{r['seconds']:.1f} s"]]
    if not a.is_elastic:
        return _card("Model", _table(["", ""], rows) + "<p class=dim>Steady conduction; conductivities do not depend "
                     "on the temperature. Faces without a condition are insulated. No radiation.</p>")
    if a.spec["history"] is not None:
        text = ("Large displacements: equilibrium of the deformed part, true stresses, pressures turn with their "
                "faces, other loads keep their direction. " if a.spec["history"]["large"] else "Small displacements "
                "and strains, loads that do not follow the part. ")
        return _card("Model", _table(["", ""], rows) + f"<p class=dim>{text}The laws are as good as their numbers; "
                     "nothing here was compared with a test of the material. No creep, no rate effects, no damage, no "
                     "contact. Stresses at sharp corners grow with every refinement as long as the material hardens."
                     "</p>")
    touch = bool(touching(a.spec))
    left = [] if touch else ["contact"]
    left += ["yielding"] + ["buckling"] * (not a.spec["buckling"]) + ["fatigue"] * (not a.spec["fatigue"])
    words = " and ".join([", ".join(left[:-1])] * (len(left) > 1) + left[-1:])
    far = any(c.get("sliding") == "finite" for c in a.spec["connections"])
    text = ("<p class=dim>Linear elastic material, small displacements" + (
            "" if not touch else ", faces that touch and slide, small turns" if far else
            ", faces that touch and slide by less than their cells are large") +
            ", loads that do not follow the part and do not change in time. "
            f"{words[0].upper()}{words[1:]} {'are' if len(left) > 1 else 'is'} not looked at. Stresses at sharp inner "
            "corners and at the ends of supports are infinite in this theory; the numbers there only depend on the "
            "mesh.</p>")
    return _card("Model", _table(["", ""], rows) + text)


def _strengths(materials: Mapping[str, Any]) -> str:
    def one(v: Mapping[str, Any]) -> str:
        q = v.get("strength")
        if not q:
            y = v.get("yield")
            return "yield " + ("not given" if not y else "by the temperature" if isinstance(y, Mapping) else f"{y:g}")
        return ", ".join(f"{k} {q[k]:g}" for k in ("tension", "compression") if q.get(k)) + \
            f" ({q['basis'] or 'the file does not say whether these are means or minima'})"
    return "; ".join((f"{k}: " if k else "") + one(v) for k, v in materials.items())


def _laws(materials: Mapping[str, Any]) -> str:
    def one(v: Mapping[str, Any]) -> str:
        q = v["law"]
        if q is None:
            return "elastic"
        own = {"yield": v["yield"]} if v["yield"] is not None else {}
        return f"{q['type']} (" + ", ".join(f"{k} = {x:g}" if isinstance(x, float) else f"{k} = {x}" for k, x in {
            **own, **q}.items() if k != "type" and x is not None) + ")"
    return "; ".join((f"{k}: " if k else "") + one(v) for k, v in materials.items())


def _findings(r: Mapping[str, Any]) -> str:
    if not r["findings"]:
        return _card("Checks of the model", "<p>Nothing noticeable.</p>")
    items = "".join(f"<li><b class={'bad' if f['level'] == 'error' else 'warn' if f['level'] == 'warning' else 'dim'}>"
                    f"{_e(f['level'])}</b> {_e(f['text'])}" + ("" if f["at"] is None else f" at ({_at(f['at'])})")
                    + "</li>" for f in r["findings"])
    return _card("Checks of the model", f"<ul class=find>{items}</ul>")


def _assumed(r: Mapping[str, Any]) -> str:
    sign = {"holds": ("PASS", "✓ holds"), "does not hold": ("FAIL", "✕ does not hold"),
            "accepted": ("UNVERIFIED", "○ accepted"), "open": ("UNVERIFIED", "? open")}
    order = list(sign)
    rows = []
    for q in sorted(r.get("assumptions", ()), key=lambda q: (order.index(q["state"]) + 3) % 4):
        kind, text = sign[q["state"]]
        rows.append([f"<span class='v {kind}'>{text}</span>", f"{_e(q['says'])}<br><code>{_e(q['name'])}</code>",
                     _e(q["looked at"]) + (f"<br><b>Reason in the file:</b> {_e(q['reason'])}" if q["reason"] else ""),
                     _e(q["otherwise"])])
    text = ("<p class=dim>Holds and does not hold were calculated. Open means that the program cannot know it: whoever "
            "uses this result has to, and can write the reason into the section <code>assumptions</code> of the file. "
            "<code>toporlogy assumptions NAME</code> shows what else rests on one of them.</p>")
    return "" if not rows else _card("What this calculation takes for granted", _table(
        ["", "assumption", "what was looked at", "if it does not hold"], rows) + text)


def _evidence(r: Mapping[str, Any]) -> str:
    rows = [[f"<span class='v {'UNVERIFIED' if e['because'] else 'PASS'}'>"
             f"{'? NOT VERIFIED' if e['because'] else '✓ confirmed'}</span>",
             _e(e["statement"]) + (f"<br><span class=dim>{_e('; '.join(e['because']))}</span>" if e["because"] else ""),
             _e(e["shown for"]), _e(e["not shown"])] for e in r["evidence"]]
    text = ("<p class=dim>Main claims of the library that speak of what this calculation used. Confirmed: their tests "
            "were passed by exactly this code. <code>toporlogy evidence</code> shows the tests, numbers and sources. "
            "They speak of the method; whether the model describes the real part is for you to judge.</p>")
    return _card("What is known about the method", _table(["", "claim", "shown for", "not shown"], rows) + text)


def write_analysis_report(path: str | Path, o: Outcome) -> Path:
    """Write the page (module notes)."""
    r = o.summary
    data = json.dumps(_data(o), separators=(",", ":")).replace("</", "<\\/")
    warnings = sum(f["level"] == "warning" for f in r["findings"])
    ok = r["status"] == "ok" and not warnings
    text = "✓ nothing to report" if ok else "! needs a look" if r["status"] != "ok" else \
        f"! {warnings} warning{'s' if warnings > 1 else ''}, see the checks"
    tag = f"<span class='tag {'good' if ok else 'warn'}'>{text}</span>"
    tools = ("<div class=tools><label>Show <select id=case aria-label='load case or mode'></select></label>"
             "<label>Colour <select id=field aria-label='quantity'></select></label>"
             "<label>up to <input id=cap type=number min=0 step=any placeholder=largest></label>"
             "<label>Deformation <input id=def type=range min=0 max=200 value=60></label>"
             "<label><input id=lines type=checkbox checked> cells</label>"
             "<label hidden><input id=wave type=checkbox> move</label><span>"
             + ("" if o.model.dim == 2 else "".join(f"<button data-view={v}>{v}</button> " for v in "xyz"))
             + "<button data-view=home>whole part</button></span></div>")
    hint = "drag to move" if o.model.dim == 2 else "drag to turn, shift and drag to move"
    view = (f"<section class=card><h2>Deformed part</h2>{tools}<div class=view><canvas tabindex=0 role=img "
            "aria-label='the deformed part in the colours of the chosen quantity; the tables below have the largest "
            "values'>"
            "</canvas><div class=scale><div class=bar></div><div class=ticks></div></div><div class='pin max'></div>"
            f"<div class=tip></div></div><p class=dim>The deformation is enlarged for the eye; {hint}, wheel to zoom, "
            "point at a place to read its value. Colours change in 12 steps.</p></section>")
    body = [f"<h1>{_e(r['name'])}</h1><p>{tag} <span class=dim>analysis with toporlogy</span></p>"]
    if r["limits"]:
        body.append(_limits(r))
        body.append(_meshes(r))
        body.append(_scatter(r))
    body.append(view)
    if r["cases"]:
        body.append(_cases(r))
    body += [_deviation(r), _before(r), _history(r), _heat(r), *(_life(t) for t in r.get("fatigue", ())),
             *(_growth(t) for t in r.get("growth", ())), *(_breaking(t) for t in r.get("breaking", ()))]
    if r["frequencies"]:
        known = r["modes counted"]
        rows = [[str(f["mode"]), f"{f['frequency']:.6g} Hz", f"{100 * f['error']:.2f} %",
                 *(f"{100 * v:.1f} %" for v in f.get("mass", ()))] for f in r["frequencies"]]
        axes = ["x", "y", "z"][:len(r["frequencies"][0].get("mass", ()))]
        under = f" while {r['frequencies under']} acts" if "frequencies under" in r else ""
        note = ("✓ counted: none was missed. The shares are the parts of the mass that a mode moves along the axes; a "
                "support that shakes along an axis drives the modes with a large share there.") if known else \
            "? not counted whether one was missed"
        body.append(_card(f"Natural frequencies{under}", _table(
            ["mode", "frequency", "estimated error", *(f"mass along {k}" for k in axes)], rows,
            tuple(range(3 + len(axes)))) + f"<p class=dim>{note}</p>"))
    body += [*(_modal_test(t) for t in r.get("modal_test", ())), _contacts(r),
             *(_motion(t) for t in r.get("motion", ())), *(_response(q) for q in r.get("response", ()))]
    body += [_buckling(b) for b in r["buckling"]]
    body += [_results(r), _reactions(r), _refinement(r), _findings(r), _assumed(r), _model(o), _records(r),
             _evidence(r)]
    page = ("<!doctype html><html lang=en><meta charset=utf-8><meta name=viewport content='width=device-width,"
            f"initial-scale=1'><title>{_e(r['name'])} – analysis</title><style>{_CSS}{_STYLE}</style><main>"
            + "".join(body) + f"</main><script type='application/json' id=data>{data}</script>"
            f"<script>{_VIEW}</script></html>\n")
    p = Path(path)
    p.write_text(page, encoding="utf-8")
    return p
