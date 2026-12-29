/* gl3d: a small WebGL2 scene renderer shared by the kagome pages. No dependencies.
   Primitives: ray-traced spheres, tapered tubes (bonds, arrows, cones), triangle meshes.
   The projection is the page's own (yaw, pitch, distance D, focal scale F in pixels), so a 2D
   overlay canvas drawn with the same numbers lines up with the scene exactly.
     x' = right, y' = up, z' = distance away;  screen = centre + F * (x', -y') / (D + z')
   GL3(canvas) returns null when WebGL2 is missing; callers fall back to 2D drawing. */
(function(root){
"use strict";
const HEAD=`#version 300 es
precision highp float;
uniform vec4 uCam;   // cos yaw, sin yaw, cos pitch, sin pitch
uniform vec4 uPrj;   // 2F/W, 2F/H, D, unused
uniform vec2 uNF;    // near, far
uniform vec3 uTgt;`;
const VS=HEAD+`
vec3 toView(vec3 p){p-=uTgt;float x=p.x*uCam.x-p.y*uCam.y,y=p.x*uCam.y+p.y*uCam.x;return vec3(x,p.z*uCam.z+y*uCam.w,y*uCam.z-p.z*uCam.w);}
vec4 toClip(vec3 v){float w=uPrj.z+v.z;return vec4(v.x*uPrj.x,v.y*uPrj.y,((uNF.y+uNF.x)*w-2.*uNF.x*uNF.y)/(uNF.y-uNF.x),w);}`;
const FS=HEAD+`
uniform vec4 uBg;    // background rgb, fog strength
uniform vec3 uFog;   // fog start, fog end (view depth), dim towards background
out vec4 oCol;
vec3 shade(vec3 c,vec3 n,vec3 v){
  vec3 L=normalize(vec3(-.45,.75,-.65)),V=normalize(vec3(-v.xy,-uPrj.z-v.z));
  float d=max(dot(n,L),0.),b=max(dot(n,normalize(vec3(.6,-.2,-.5))),0.),s=pow(max(dot(n,normalize(L+V)),0.),42.);
  c=c*(.5+.1*n.y+.52*d+.1*b)+vec3(.22*s);
  c=mix(c,uBg.rgb,clamp((v.z-uFog.x)/(uFog.y-uFog.x),0.,1.)*uBg.a);
  return mix(c,uBg.rgb,uFog.z);}`;
const SPH_V=VS+`
layout(location=0) in vec2 aQ;layout(location=1) in vec4 aP;layout(location=2) in vec4 aC;
out vec3 vV;flat out vec3 vO;flat out float vR;flat out vec4 vC;
void main(){vO=toView(aP.xyz);vR=aP.w;vC=aC;vV=vO+vec3(aQ*vR*1.25,-vR*.5);gl_Position=toClip(vV);}`;
const SPH_F=FS+`
in vec3 vV;flat in vec3 vO;flat in float vR;flat in vec4 vC;
void main(){vec3 o=vec3(0,0,-uPrj.z),d=normalize(vV-o),m=o-vO;float b=dot(m,d),q=b*b-dot(m,m)+vR*vR;if(q<0.)discard;
  vec3 h=o+d*(-b-sqrt(q));float w=uPrj.z+h.z;gl_FragDepth=.5+.5*((uNF.y+uNF.x)*w-2.*uNF.x*uNF.y)/((uNF.y-uNF.x)*w);
  oCol=vec4(shade(vC.rgb,(h-vO)/vR,h),vC.a);}`;
const TUB_V=VS+`
layout(location=0) in vec3 aQ;layout(location=1) in vec4 aA;layout(location=2) in vec4 aB;layout(location=3) in vec4 aC;
out vec3 vV;out vec3 vN;flat out vec4 vC;
void main(){vec3 a=toView(aA.xyz),b=toView(aB.xyz),t=b-a;float l=max(length(t),1e-6);t/=l;
  vec3 u=normalize(cross(t,abs(t.y)<.9?vec3(0,1,0):vec3(1,0,0))),w=cross(t,u),e=aQ.x*u+aQ.y*w;
  vV=mix(a,b,aQ.z)+e*mix(aA.w,aB.w,aQ.z);vN=e+t*(aA.w-aB.w)/l;vC=aC;gl_Position=toClip(vV);}`;
const TUB_F=FS+`
in vec3 vV;in vec3 vN;flat in vec4 vC;
void main(){vec3 n=normalize(vN);if(dot(n,vec3(vV.xy,uPrj.z+vV.z))>0.)n=-n;oCol=vec4(shade(vC.rgb,n,vV),vC.a);}`;
const MSH_V=VS+`
layout(location=0) in vec3 aP;layout(location=1) in vec4 aC;layout(location=2) in vec3 aN;
out vec3 vV;out vec4 vC;out vec3 vN;
void main(){vV=toView(aP);vC=aC;vN=dot(aN,aN)>0.?toView(aN+uTgt):vec3(0);gl_Position=toClip(vV);}`;
const MSH_F=FS+`
in vec3 vV;in vec4 vC;in vec3 vN;uniform float uFlat;
void main(){vec3 n=dot(vN,vN)>1e-6?normalize(vN):normalize(cross(dFdx(vV),dFdy(vV)));
  if(dot(n,vec3(vV.xy,uPrj.z+vV.z))>0.)n=-n;
  oCol=vec4(uFlat>.5?mix(vC.rgb,uBg.rgb,uFog.z):shade(vC.rgb,n,vV),vC.a);}`;

/* growable float buffer */
class Batch{constructor(stride){this.s=stride;this.a=new Float32Array(stride*256);this.n=0;}
  clear(){this.n=0;return this;}
  room(){const o=this.n*this.s;if(o+this.s>this.a.length){const b=new Float32Array(this.a.length*2);b.set(this.a);this.a=b;}this.n++;return o;}}
class Spheres extends Batch{constructor(){super(8);}
  add(x,y,z,r,c,al){const o=this.room(),a=this.a;a[o]=x;a[o+1]=y;a[o+2]=z;a[o+3]=r;a[o+4]=c[0];a[o+5]=c[1];a[o+6]=c[2];a[o+7]=al===undefined?1:al;}}
class Tubes extends Batch{constructor(){super(12);}
  add(x1,y1,z1,x2,y2,z2,r1,r2,c,al){const o=this.room(),a=this.a;a[o]=x1;a[o+1]=y1;a[o+2]=z1;a[o+3]=r1;a[o+4]=x2;a[o+5]=y2;a[o+6]=z2;a[o+7]=r2;a[o+8]=c[0];a[o+9]=c[1];a[o+10]=c[2];a[o+11]=al===undefined?1:al;}
  arrow(x,y,z,dx,dy,dz,r,c,al){const k=.58;this.add(x,y,z,x+dx*k,y+dy*k,z+dz*k,r,r,c,al);this.add(x+dx*k,y+dy*k,z+dz*k,x+dx,y+dy,z+dz,r*2.6,0,c,al);}}
class Mesh extends Batch{constructor(){super(10);}
  v(x,y,z,c,al,nx,ny,nz){const o=this.room(),a=this.a;a[o]=x;a[o+1]=y;a[o+2]=z;a[o+3]=c[0];a[o+4]=c[1];a[o+5]=c[2];a[o+6]=al===undefined?1:al;a[o+7]=nx||0;a[o+8]=ny||0;a[o+9]=nz||0;}
  tri(p,q,r,c,al){this.v(p[0],p[1],p[2],c,al);this.v(q[0],q[1],q[2],c,al);this.v(r[0],r[1],r[2],c,al);}}

/* any CSS colour -> [r,g,b,a] in 0..1, cached */
const cache=new Map(),pc=document.createElement('canvas').getContext('2d',{willReadFrequently:true});
function rgb(s){let v=cache.get(s);if(v)return v;if(cache.size>4000)cache.clear();
  pc.canvas.width=pc.canvas.height=1;pc.fillStyle='#000';pc.fillStyle=s;const t=pc.fillStyle;
  if(t[0]==='#')v=[parseInt(t.slice(1,3),16)/255,parseInt(t.slice(3,5),16)/255,parseInt(t.slice(5,7),16)/255,1];
  else{const m=t.match(/[\d.]+/g).map(Number);v=[m[0]/255,m[1]/255,m[2]/255,m[3]===undefined?1:m[3]];}
  cache.set(s,v);return v;}

function GL3(canvas){
  const gl=canvas.getContext('webgl2',{antialias:true,alpha:false,powerPreference:'high-performance'});
  if(!gl)return null;
  let P,quad,ring,buf,lost=false;const RN=12;
  function prog(vs,fs){const p=gl.createProgram();for(const [t,s] of [[gl.VERTEX_SHADER,vs],[gl.FRAGMENT_SHADER,fs]]){const o=gl.createShader(t);gl.shaderSource(o,s);gl.compileShader(o);
      if(!gl.getShaderParameter(o,gl.COMPILE_STATUS)&&!gl.isContextLost())throw new Error(gl.getShaderInfoLog(o));gl.attachShader(p,o);}
    gl.linkProgram(p);const u={};for(const n of ['uCam','uPrj','uNF','uTgt','uBg','uFog','uFlat'])u[n]=gl.getUniformLocation(p,n);return {p,u};}
  function init(){
    P={s:prog(SPH_V,SPH_F),t:prog(TUB_V,TUB_F),m:prog(MSH_V,MSH_F)};
    quad=gl.createBuffer();gl.bindBuffer(gl.ARRAY_BUFFER,quad);gl.bufferData(gl.ARRAY_BUFFER,new Float32Array([-1,-1,1,-1,-1,1,1,1]),gl.STATIC_DRAW);
    const g=[];for(let i=0;i<=RN;i++){const a=2*Math.PI*i/RN;g.push(Math.cos(a),Math.sin(a),0,Math.cos(a),Math.sin(a),1);}
    ring=gl.createBuffer();gl.bindBuffer(gl.ARRAY_BUFFER,ring);gl.bufferData(gl.ARRAY_BUFFER,new Float32Array(g),gl.STATIC_DRAW);
    buf=gl.createBuffer();gl.enable(gl.DEPTH_TEST);gl.blendFuncSeparate(gl.SRC_ALPHA,gl.ONE_MINUS_SRC_ALPHA,gl.ONE,gl.ONE_MINUS_SRC_ALPHA);
  }
  try{init();}catch(e){console.warn('gl3d:',e.message);return null;}
  const R={lost:()=>lost,onrestore:null};
  canvas.addEventListener('webglcontextlost',e=>{e.preventDefault();lost=true;});
  canvas.addEventListener('webglcontextrestored',()=>{init();lost=false;if(R.onrestore)R.onrestore();});
  let S=null;
  function use(q){gl.useProgram(q.p);const u=q.u;gl.uniform4f(u.uCam,Math.cos(S.yaw),Math.sin(S.yaw),Math.cos(S.pitch),Math.sin(S.pitch));
    gl.uniform4f(u.uPrj,2*S.F/S.W,2*S.F/S.H,S.D,0);gl.uniform2f(u.uNF,S.near,S.far);gl.uniform3f(u.uTgt,S.tgt[0],S.tgt[1],S.tgt[2]);
    gl.uniform4f(u.uBg,S.bg[0],S.bg[1],S.bg[2],S.fog);gl.uniform3f(u.uFog,-S.ext,S.ext*1.4,S.dim);}
  function attr(loc,size,stride,off,div){gl.enableVertexAttribArray(loc);gl.vertexAttribPointer(loc,size,gl.FLOAT,false,stride*4,off*4);gl.vertexAttribDivisor(loc,div);}
  function mode(o){const tr=!!(o&&o.translucent);if(tr)gl.enable(gl.BLEND);else gl.disable(gl.BLEND);gl.depthMask(!tr);}
  R.begin=o=>{ // W,H css px; dpr; yaw,pitch,D,F; tgt; bg css colour; ext = scene radius; fog 0..1; dim 0..1
    S=Object.assign({fog:.45,dim:0,tgt:[0,0,0],ext:5},o);S.bg=rgb(o.bg);S.near=Math.max(S.D*.02,S.D-S.ext*3);S.far=S.D+S.ext*4;
    const w=Math.max(1,Math.round(S.W*S.dpr)),h=Math.max(1,Math.round(S.H*S.dpr));if(canvas.width!==w||canvas.height!==h){canvas.width=w;canvas.height=h;}
    gl.viewport(0,0,w,h);gl.depthMask(true);gl.clearColor(S.bg[0],S.bg[1],S.bg[2],1);gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);};
  R.dim=v=>{S.dim=v;};
  R.overlay=()=>{gl.depthMask(true);gl.clear(gl.DEPTH_BUFFER_BIT);}; // later draws sit on top of earlier ones
  R.spheres=(b,o)=>{if(!b.n)return;mode(o);use(P.s);gl.bindBuffer(gl.ARRAY_BUFFER,quad);attr(0,2,2,0,0);
    gl.bindBuffer(gl.ARRAY_BUFFER,buf);gl.bufferData(gl.ARRAY_BUFFER,b.a.subarray(0,b.n*8),gl.STREAM_DRAW);attr(1,4,8,0,1);attr(2,4,8,4,1);gl.disableVertexAttribArray(3);
    gl.drawArraysInstanced(gl.TRIANGLE_STRIP,0,4,b.n);};
  R.tubes=(b,o)=>{if(!b.n)return;mode(o);use(P.t);gl.bindBuffer(gl.ARRAY_BUFFER,ring);attr(0,3,3,0,0);
    gl.bindBuffer(gl.ARRAY_BUFFER,buf);gl.bufferData(gl.ARRAY_BUFFER,b.a.subarray(0,b.n*12),gl.STREAM_DRAW);attr(1,4,12,0,1);attr(2,4,12,4,1);attr(3,4,12,8,1);
    gl.drawArraysInstanced(gl.TRIANGLE_STRIP,0,2*(RN+1),b.n);};
  R.mesh=(b,o)=>{if(!b.n)return;mode(o);use(P.m);gl.uniform1f(P.m.u.uFlat,o&&o.flat?1:0);
    gl.bindBuffer(gl.ARRAY_BUFFER,buf);gl.bufferData(gl.ARRAY_BUFFER,b.a.subarray(0,b.n*10),gl.STREAM_DRAW);attr(0,3,10,0,0);attr(1,4,10,3,0);attr(2,3,10,7,0);gl.disableVertexAttribArray(3);
    gl.drawArrays(gl.TRIANGLES,0,b.n);};
  return R;
}
/* CPU twin of the shader projection, for labels and picking */
function projector(S){const cy=Math.cos(S.yaw),sy=Math.sin(S.yaw),cp=Math.cos(S.pitch),sp=Math.sin(S.pitch),t=S.tgt||[0,0,0];
  return (x,y,z)=>{x-=t[0];y-=t[1];z-=t[2];const x1=x*cy-y*sy,y1=x*sy+y*cy,k=S.F/(S.D+y1*cp-z*sp);return [S.W/2+x1*k,S.H/2-(z*cp+y1*sp)*k,k,y1*cp-z*sp];};}
/* drag to orbit, wheel or pinch to zoom; onclick gets a press that did not move */
function orbit(el,cam,redraw,onclick,onhover){
  const pts=new Map();let start=null,pinch=0;
  el.style.touchAction='none';el.style.cursor='grab';
  el.addEventListener('pointerdown',e=>{pts.set(e.pointerId,[e.clientX,e.clientY]);el.setPointerCapture(e.pointerId);start={x:e.clientX,y:e.clientY,yaw:cam.yaw,pitch:cam.pitch,m:0};pinch=0;});
  el.addEventListener('pointermove',e=>{if(!pts.has(e.pointerId)){if(onhover)onhover(e);return;}pts.set(e.pointerId,[e.clientX,e.clientY]);
    if(pts.size===2){const [a,b]=[...pts.values()],d=Math.hypot(a[0]-b[0],a[1]-b[1]);if(pinch)cam.zoom=Math.min(8,Math.max(.3,cam.zoom*d/pinch));pinch=d;start.m=9;redraw();return;}
    const dx=e.clientX-start.x,dy=e.clientY-start.y;start.m=Math.max(start.m,Math.abs(dx)+Math.abs(dy));cam.yaw=start.yaw-dx*.008;cam.pitch=Math.min(Math.PI/2,Math.max(cam.min===undefined?-Math.PI/2:cam.min,start.pitch+dy*.006));redraw();});
  const up=e=>{const was=start&&start.m<4&&pts.size===1;pts.delete(e.pointerId);if(was&&e.type==='pointerup'&&onclick)onclick(e);if(pts.size===1){const p=[...pts.values()][0];start={x:p[0],y:p[1],yaw:cam.yaw,pitch:cam.pitch,m:9};}};
  el.addEventListener('pointerup',up);el.addEventListener('pointercancel',up);
  el.addEventListener('wheel',e=>{e.preventDefault();cam.zoom=Math.min(8,Math.max(.3,cam.zoom*Math.exp(-e.deltaY*.0012)));redraw();},{passive:false});
}
root.gl3d={GL3,Spheres,Tubes,Mesh,rgb,projector,orbit};
})(window);
