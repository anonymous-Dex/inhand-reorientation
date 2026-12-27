export const SUB=8, L=0.02, MASS=0.10985, FRAC=0.5, G=9.81, DAMP={loose:200,slosh:2};
export const qmul=(a,b)=>{const[x1,y1,z1,w1]=a,[x2,y2,z2,w2]=b;return[w1*x2+x1*w2+y1*z2-z1*y2,w1*y2-x1*z2+y1*w2+z1*x2,w1*z2+x1*y2-y1*x2+z1*w2,w1*w2-x1*x2-y1*y2-z1*z2]};
const conj=q=>[-q[0],-q[1],-q[2],q[3]], aa=(i,t)=>{const q=[0,0,0,Math.cos(t/2)];q[i]=Math.sin(t/2);return q}, clip=(v,a,b)=>Math.min(b,Math.max(a,v));
function rng(s){return()=>{s=s+0x6D2B79F5|0;let t=Math.imul(s^s>>>15,1|s);t=t+Math.imul(t^t>>>7,61|t)^t;return((t^t>>>14)>>>0)/4294967296}}
const half=h=>{const s=h&32768?-1:1,e=h>>10&31,f=h&1023;return e===0?s*f*5.960464477539063e-8:s*2**(e-15)*(1+f/1024)};
export function parsePolicy(buf,emb){
  const n=88+(emb?32:0),mean=new Float32Array(buf,0,88),vr=new Float32Array(buf,352,88),h=new Uint16Array(buf,704);let p=0;
  const take=k=>{const o=new Float32Array(k);for(let i=0;i<k;i++)o[i]=half(h[p++]);return o};
  const e=emb?take(32):null,D=[[512,n],[256,512],[128,256],[16,128]].map(([r,c])=>({r,c,w:take(r*c),b:take(r)}));
  return o=>{let x=new Float32Array(n);for(let i=0;i<88;i++)x[i]=clip((clip(o[i],-5,5)-mean[i])/Math.sqrt(vr[i]+1e-5),-5,5);if(e)x.set(e,88);
    D.forEach((l,k)=>{const y=new Float32Array(l.r);for(let i=0,q=0;i<l.r;i++){let a=l.b[i];for(let j=0;j<l.c;j++)a+=l.w[q++]*x[j];y[i]=k<3?(a>0?a:Math.expm1(a)):clip(a,-1,1)}x=y});return x}}
export class Env{
  constructor(mj,m){this.mj=mj;this.m=m;this.d=new mj.MjData(m);const r=m.jnt_range;this.lo=[];this.hi=[];for(let i=0;i<16;i++){this.lo.push(r[2*i]);this.hi.push(r[2*i+1])}this.cid=m.nbody-1}
  rrot(){const a=2*this.r()-1,b=2*this.r()-1;return qmul(aa(0,a*Math.PI),aa(1,b*Math.PI))}
  reset(seed,mode){const{mj,m,d}=this,u=()=>2*this.r()-1;this.r=rng(seed*7919+13);this.mode=mode;mj.mj_resetData(m,d);
    for(let i=0;i<16;i++){const q=.2*(this.lo[i]+(this.hi[i]-this.lo[i])*.5*(u()+1));d.qpos[i]=q;d.ctrl[i]=q}
    [0,-.2,.56].forEach((v,i)=>d.qpos[16+i]=v+.01*u());const o=this.rrot();d.qpos[19]=o[3];for(let i=0;i<3;i++)d.qpos[20+i]=o[i];
    this.p=mode==='fixed'?[u()*L,u()*L,u()*L]:[0,0,0];this.v=[0,0,0];this.goal=this.rrot();this.act=new Float32Array(16);this.succ=0;this.t=0;mj.mj_forward(m,d)}
  q(){const a=this.d.qpos;return[a[20],a[21],a[22],a[19]]}
  rot(v,t){const R=this.d.xmat,o=9*this.cid,r=[0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)r[i]+=(t?R[o+3*j+i]:R[o+3*i+j])*v[j];return r}
  err(){const e=qmul(this.q(),conj(this.goal));return 2*Math.asin(Math.min(1,Math.hypot(e[0],e[1],e[2])))}
  obs(){const{d,lo,hi}=this,o=[],q=this.q(),w=this.rot([d.qvel[19],d.qvel[20],d.qvel[21]]);
    for(let i=0;i<16;i++)o.push((2*d.qpos[i]-hi[i]-lo[i])/(hi[i]-lo[i]));for(let i=0;i<16;i++)o.push(.2*d.qvel[i]);for(let i=0;i<16;i++)o.push(0);
    o.push(d.qpos[16],d.qpos[17],d.qpos[18],...q,d.qvel[16],d.qvel[17],d.qvel[18],.2*w[0],.2*w[1],.2*w[2],0,-.2,.52,...this.goal,...qmul(q,conj(this.goal)),...this.act);return o}
  step(a){const{mj,m,d,lo,hi,cid}=this,h=1/30/SUB;this.act=a;for(let i=0;i<16;i++)d.ctrl[i]=clip(.5*(a[i]+1)*(hi[i]-lo[i])+lo[i],lo[i],hi[i]);
    for(let k=0;k<SUB;k++){if(this.mode!=='rigid'){
        if(this.mode!=='fixed'){const g=this.rot([0,0,-G],1);for(let i=0;i<3;i++){this.v[i]=(this.v[i]+g[i]*h)/(1+DAMP[this.mode]*h);const n=this.p[i]+this.v[i]*h,c=clip(n,-L,L);if(c!==n)this.v[i]=0;this.p[i]=c}}
        const w=this.rot(this.p),f=FRAC*MASS*G;d.xfrc_applied[6*cid+3]=-w[1]*f;d.xfrc_applied[6*cid+4]=w[0]*f;d.xfrc_applied[6*cid+5]=0}
      mj.mj_step(m,d);for(let i=0;i<16;i++)d.qvel[i]=clip(d.qvel[i],-6.283,6.283)}
    mj.mj_forward(m,d);this.t++;const e=this.err(),hit=e<=.1;if(hit){this.succ++;this.goal=this.rrot()}
    const x=Math.hypot(d.qpos[16],d.qpos[17]+.2,d.qpos[18]-.52);let u=0;for(let i=0;i<16;i++)u+=a[i]*a[i];return{hit,err:e,rew:-10*x+1/(Math.abs(e)+.1)-.0002*u+(hit?250:0),fell:x>=.24}}
}
export async function loadModel(mj,get,list){const v=new mj.MjVFS();for(const n of list)v.addBuffer(n,new Uint8Array(await get(n)));const x=new TextDecoder().decode(await get('scene.xml'));return mj.MjModel.from_xml_string(x,v)}
