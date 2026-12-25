/* Calculs des insertions CNC : champ de distance, profondeurs, matière, trajectoires et G-code. Unités : mm.
   Repère d'une face : y = le long de la pièce, q = en travers. Un champ F contient sd = distance signée au bord du motif (positive dedans). */
(function(root){
const INF=1e20,clamp=(v,a,b)=>Math.min(b,Math.max(a,v));
function edt1(g,o,st,n,f,v,z){v[0]=0;z[0]=-INF;z[1]=INF;f[0]=g[o];for(let q=1,k=0,s=0;q<n;q++){f[q]=g[o+q*st];const q2=q*q;do{const r=v[k];s=(f[q]-f[r]+q2-r*r)/(q-r)/2}while(s<=z[k]&&--k>-1);k++;v[k]=q;z[k]=s;z[k+1]=INF}
 for(let q=0,k=0;q<n;q++){while(z[k+1]<q)k++;const r=v[k],d=q-r;g[o+q*st]=f[r]+d*d}}
function edt(g,w,h){const n=Math.max(w,h),f=new Float64Array(n),v=new Int32Array(n),z=new Float64Array(n+1);for(let x=0;x<w;x++)edt1(g,x,w,h,f,v,z);for(let y=0;y<h;y++)edt1(g,y*w,1,w,f,v,z)}
/* a : couverture 0..1 par pixel. Résultat en mm. */
function sdf(a,w,h,px){const n=w*h,O=new Float64Array(n),I=new Float64Array(n),s=new Float32Array(n);let any=false;
 for(let i=0;i<n;i++){const c=a[i];if(c>0)any=true;if(c>=1){O[i]=0;I[i]=INF}else if(c<=0){O[i]=INF;I[i]=0}else{const d=.5-c;O[i]=d>0?d*d:0;I[i]=d<0?d*d:0}}
 if(!any){s.fill(-1e3);return s}edt(O,w,h);edt(I,w,h);for(let i=0;i<n;i++)s[i]=(Math.sqrt(Math.min(I[i],1e8))-Math.sqrt(Math.min(O[i],1e8)))*px;return s}
const cover=(s,lv,px,sg)=>{const a=new Float32Array(s.length);for(let i=0;i<a.length;i++)a[i]=clamp(.5+sg*(s[i]-lv)/px,0,1);return a};
/* Zone qu'une fraise cylindrique de rayon r peut atteindre ; close : arrondit aussi les creux pour que le mâle passe partout */
function round(s,w,h,px,r,close){s=sdf(cover(s,r,px,1),w,h,px);s=sdf(cover(s,-r,px,1),w,h,px);if(close){s=sdf(cover(s,-r,px,1),w,h,px);s=sdf(cover(s,r,px,1),w,h,px)}return s}
function sample(F,y,q){const u=clamp((y-F.y0)/F.px-.5,0,F.w-1.001),v=clamp((q-F.q0)/F.px-.5,0,F.h-1.001),i=u|0,j=v|0,a=u-i,b=v-j,o=j*F.w+i,s=F.sd;return(s[o]*(1-a)+s[o+1]*a)*(1-b)+(s[o+F.w]*(1-a)+s[o+F.w+1]*a)*b}
/* P : {mode:'res'|'mf', cut:'v'|'d', Z, SD, FD, ta, e, jeu} */
const female=(P,s)=>P.cut=='v'?clamp((s+P.e)/P.ta,0,P.Z):s>0?P.Z:0;
const male=(P,s)=>P.cut=='v'?clamp(P.SD-(s+P.e)/P.ta,0,P.SD+P.FD):s>P.jeu?0:P.SD+P.FD;
/* Matière à la profondeur t sous la face : 0 bois de la pièce, 1 insertion, 2 vide */
function fill(P,s,t){if(t<0||t>=female(P,s))return 0;if(P.mode=='res')return 1;return t<P.SD&&(P.cut=='v'||s>P.jeu)?1:2}

/* Courbes de niveau de sd, chaînées et simplifiées */
function contours(F,lv,tol){const{w,h,sd}=F,adj=new Map(),pt=new Map(),L=(k,a)=>{const x=adj.get(k);x?x.push(a):adj.set(k,[a])};
 const P=(k,i,j,hz)=>{if(!pt.has(k)){const o=j*w+i,a=sd[o]-lv,b=sd[hz?o+1:o+w]-lv,t=a/(a-b);pt.set(k,[F.y0+(i+.5+(hz?t:0))*F.px,F.q0+(j+.5+(hz?0:t))*F.px])}return k};
 for(let j=0;j<h-1;j++)for(let i=0,o=j*w;i<w-1;i++,o++){const c=(sd[o]>lv?1:0)|(sd[o+1]>lv?2:0)|(sd[o+w+1]>lv?4:0)|(sd[o+w]>lv?8:0);if(c==0||c==15)continue;
  const T=()=>P(2*o,i,j,1),B=()=>P(2*(o+w),i,j+1,1),G=()=>P(2*o+1,i,j,0),D=()=>P(2*(o+1)+1,i+1,j,0),S=(a,b)=>{L(a,b);L(b,a)};
  if(c==5){S(T(),D());S(G(),B())}else if(c==10){S(T(),G());S(D(),B())}else{const e=[];if((c&1)!=((c>>1)&1))e.push(T());if(((c>>1)&1)!=((c>>2)&1))e.push(D());if(((c>>2)&1)!=((c>>3)&1))e.push(B());if(((c>>3)&1)!=(c&1))e.push(G());S(e[0],e[1])}}
 const out=[],seen=new Set(),walk=k=>{const l=[k];seen.add(k);for(;;){const n=adj.get(l[l.length-1]).find(x=>!seen.has(x));if(n===undefined)break;seen.add(n);l.push(n)}return l};
 for(const[k,a]of adj)if(a.length==1&&!seen.has(k))out.push({p:walk(k),c:false});for(const k of adj.keys())if(!seen.has(k))out.push({p:walk(k),c:true});
 return out.filter(l=>l.p.length>2).map(l=>{const q=l.p.map(k=>pt.get(k));if(l.c)q.push(q[0]);return{p:simp(q,tol||.015),c:l.c}}).filter(l=>l.p.length>1)}
function simp(p,tol){const n=p.length;if(n<4)return p;const keep=new Uint8Array(n);keep[0]=keep[n-1]=1;const m=n>>1;keep[m]=1;const st=[[0,m],[m,n-1]];
 while(st.length){const[a,b]=st.pop();let d=0,k=-1;const ax=p[a][0],ay=p[a][1],dx=p[b][0]-ax,dy=p[b][1]-ay,l=Math.hypot(dx,dy);for(let i=a+1;i<b;i++){const e=l<1e-9?Math.hypot(p[i][0]-ax,p[i][1]-ay):Math.abs((p[i][0]-ax)*dy-(p[i][1]-ay)*dx)/l;if(e>d){d=e;k=i}}if(d>tol){keep[k]=1;st.push([a,k],[k,b])}}
 return p.filter((_,i)=>keep[i])}
/* Lignes parallèles à la pièce où ok(sd) est vrai, dans le rectangle R */
function raster(F,R,step,ok){const out=[],n=Math.max(1,Math.ceil((R.q1-R.q0)/step)),d=Math.max(.1,F.px);for(let k=0;k<=n;k++){const q=R.q0+(R.q1-R.q0)*k/n,L=[];let a=null,m=Math.ceil((R.y1-R.y0)/d);for(let i=0;i<=m;i++){const y=R.y0+(R.y1-R.y0)*i/m,g=ok(sample(F,y,q));if(g&&a===null)a=y;if(a!==null&&(!g||i==m)){const b=g?y:y-(R.y1-R.y0)/m;if(b-a>.05)L.push({p:[[a,q],[b,q]],c:false});a=null}}if(k%2)L.reverse().forEach(l=>l.p.reverse());out.push(...L)}return out}
/* Coupe une ligne là où keep(point) est faux */
function clip(l,keep){const o=[];let c=[];for(let i=0;i<l.p.length;i++){const a=l.p[i],b=l.p[i+1],n=b?Math.max(1,Math.ceil(Math.hypot(b[0]-a[0],b[1]-a[1])/.15)):1;for(let k=0;k<n;k++){const p=k?[a[0]+(b[0]-a[0])*k/n,a[1]+(b[1]-a[1])*k/n]:a;if(keep(p))c.push(p);else{if(c.length>1)o.push({p:simp(c,.01),c:false});c=[]}}}if(c.length>1)o.push(c.length==l.p.length&&l.c?l:{p:simp(c,.01),c:false});return o}
const span=(z,pas)=>{const n=Math.max(1,Math.ceil(z/pas-1e-6));return Array.from({length:n},(_,i)=>z*(i+1)/n)};
function maxOf(F){let m=-1e9;for(const v of F.sd)if(v>m)m=v;return m}
/* Zones que la fraise d'ébauche n'a pas pu nettoyer : reprise à la fraise en V */
function rest(F,base,dir,r,z,R,rs){const a=new Float32Array(F.sd.length);let any=false;for(let i=0;i<a.length;i++){a[i]=clamp(.5+(dir*(F.sd[i]-base)-r)/F.px,0,1);if(a[i]>.5)any=true}
 const C=any?{...F,sd:sdf(a,F.w,F.h,F.px)}:null,keep=p=>(!C||sample(C,p[0],p[1])<-r+.1)&&(!R||(p[0]>=R.y0&&p[0]<=R.y1&&p[1]>=R.q0&&p[1]<=R.q1)),out=[];
 for(let i=1,miss=0;i<=300&&miss<4;i++){const lv=base+dir*i*rs,c=contours(F,lv).flatMap(l=>clip(l,keep));if(c.length){miss=0;c.forEach(l=>out.push({...l,z}))}else miss++}return out}
/* Trajectoires. T : {r (rayon ébauche ou fraise droite), pasV, pasZ, reco}. Rend [{tool:'v'|'d', lines:[{p,c,z}]}] */
function pathsFemale(F,P,T){const ops=[],mx=maxOf(F);if(mx<=0)return ops;
 if(P.cut=='d'){const lines=[],C=[];for(let s=T.r;s<mx;s+=2*T.r*T.reco){const c=contours(F,s);if(!c.length)break;C.unshift(...c)}for(const z of span(P.Z,T.pasZ))for(const c of C)lines.push({...c,z});if(lines.length)ops.push({tool:'d',lines});return ops}
 const base=P.Z*P.ta-P.e,C=[];for(let s=base+T.r;s<mx;s+=2*T.r*T.reco){const c=contours(F,s);if(!c.length)break;C.unshift(...c)}
 if(C.length){const lines=[];for(const z of span(P.Z,T.pasZ))for(const c of C)lines.push({...c,z});ops.push({tool:'d',lines})}
 const v=[];for(const z of span(P.Z,T.pasV))for(const c of contours(F,z*P.ta-P.e))v.push({...c,z});if(mx>base)v.push(...rest(F,base,1,T.r,P.Z,null,clamp(P.ta*(P.mode=='mf'?P.Z-P.SD:1),.08,.4)));if(v.length)ops.push({tool:'v',lines:v});return ops}
function pathsMale(F,P,T,R){const ops=[],mx=maxOf(F);if(mx<=0)return ops;const Zt=P.SD+P.FD,r=T.r,big={y0:R.y0-r,y1:R.y1+r,q0:R.q0-r,q1:R.q1+r},far={y0:R.y0-2*r,y1:R.y1+2*r,q0:R.q0-2*r,q1:R.q1+2*r},inR=p=>p[0]>=far.y0&&p[0]<=far.y1&&p[1]>=far.q0&&p[1]<=far.q1;
 const base=P.cut=='d'?P.jeu:-P.FD*P.ta-P.e,edge=contours(F,base-r).flatMap(l=>clip(l,inR)),ras=raster(F,big,2*r*T.reco,s=>s<=base-r),lines=[];
 for(const z of span(Zt,T.pasZ)){for(const c of ras)lines.push({...c,z});for(const c of edge)lines.push({...c,z})}ops.push({tool:'d',lines});
 if(P.cut=='v'){const v=[];for(const z of span(Zt,T.pasV))for(const c of contours(F,(P.SD-z)*P.ta-P.e))v.push({...c,z});v.push(...rest(F,base,-1,r,Zt,R,clamp(P.ta*P.FD,.08,.4)));ops.push({tool:'v',lines:v})}return ops}
/* G-code. mir : le mâle est gravé en miroir. X = longueur, Y = travers, Z0 = dessus du bois, origine o. */
function gcode(lines,o){const f=v=>{const s=v.toFixed(3).replace(/\.?0+$/,'');return s=='-0'?'0':s},X=p=>p[0]-o.cy,Y=p=>(o.mir?1:-1)*(p[1]-o.cq),out=[...o.head.map(h=>`(${h.normalize('NFD').replace(/[\u0300-\u036f]/g,'').replace(/[()]/g,' ').replace(/[^\x20-\x7e]/g,' ')})`),'G21 G90 G17 G94',`G0 Z${f(o.safe)}`,`M3 S${Math.round(o.S)}`,'G4 P3'];
 let cur=null,zc=null,len=0,rap=0,lastF=null;const left=[];const byZ=[];for(const l of lines){const b=byZ[byZ.length-1];if(b&&b[0].z==l.z)b.push(l);else byZ.push([l])}
 const near=(a,b)=>Math.hypot(a[0]-b[0],a[1]-b[1]);
 for(const g of byZ){const L=g.slice();while(L.length){let bi=0,bd=1e9,bk=0;if(cur&&o.sort)for(let i=0;i<L.length;i++){const p=L[i].p;if(L[i].c){for(let k=0;k<p.length-1;k+=Math.max(1,p.length>>6)){const d=near(p[k],cur);if(d<bd){bd=d;bi=i;bk=k}}}else{const d=near(p[0],cur),e=near(p[p.length-1],cur);if(d<bd){bd=d;bi=i;bk=0}if(e<bd){bd=e;bi=i;bk=-1}}}
   const l=L.splice(bi,1)[0];let p=l.p;if(l.c&&bk>0)p=[...p.slice(bk,-1),...p.slice(0,bk+1)];else if(!l.c&&bk==-1)p=[...p].reverse();
   let link=cur&&near(p[0],cur)<=o.link;if(link&&o.ok)for(let k=1;k<=4&&link;k++)link=o.ok([cur[0]+(p[0][0]-cur[0])*k/4,cur[1]+(p[0][1]-cur[1])*k/4])>=l.z-.03;if(link){out.push(`G1 X${f(X(p[0]))} Y${f(Y(p[0]))} Z${f(-l.z)} F${Math.round(o.Fz)}`);len+=near(p[0],cur)*o.F/o.Fz}else{if(cur)out.push(`G0 Z${f(o.safe)}`);out.push(`G0 X${f(X(p[0]))} Y${f(Y(p[0]))}`,`G1 Z${f(-l.z)} F${Math.round(o.Fz)}`);rap+=cur?near(p[0],cur)+2*o.safe:0;len+=(l.z+o.safe)*o.F/o.Fz}
   for(let i=1;i<p.length;i++){out.push(`G1 X${f(X(p[i]))} Y${f(Y(p[i]))}`+(i==1?` F${Math.round(o.F)}`:''));len+=near(p[i],p[i-1])}cur=p[p.length-1]}}
 out.push(`G0 Z${f(o.safe)}`,'M5','G0 X0 Y0','M30');return{txt:out.join('\n')+'\n',min:len/o.F+rap/3000}}
/* Ce que donne le tournage. rAt(y) : rayon fini, b : rayon de perçage */
function check(F,P,W,L,rAt,b,k){const st=k||Math.max(1,Math.round(.25/F.px)),o={motif:0,vu:0,vide:0,surf:0,trou:0,ouvre:0,mur:1e9,tmax:0,qmax:0,yv:null,hors:0,bois:1e9};let best=-1;
 for(let i=0;i<F.w;i+=st){const y=F.y0+(i+.5)*F.px,inL=Math.abs(y)<=L/2,R=inL?rAt(y):0;let row=0;for(let j=0;j<F.h;j+=st){const s=F.sd[j*F.w+i];const D=female(P,s);if(D<=0&&s<=0)continue;const q=F.q0+(j+.5)*F.px;if(s>0){if(!inL||Math.abs(q)>W/2){o.hors++;continue}o.motif++}else if(!inL||Math.abs(q)>W/2)continue;
   const t=Math.abs(q)<R?W/2-Math.sqrt(R*R-q*q):1e9,pl=P.mode=='mf'?Math.min(D,P.SD):D;if(s>0){if(t<1e8)o.tmax=Math.max(o.tmax,t);o.qmax=Math.max(o.qmax,Math.abs(q));if(t<pl)o.vu++}
   if(D>0)o.bois=Math.min(o.bois,Math.hypot(q,W/2-D)-b);
   if(P.mode=='mf'&&D>P.SD+1e-6){const top=Math.hypot(q,W/2-P.SD);if(t>=D)continue;o.vide++;row++;if(t>P.SD)o.surf++;else if(top<=b)o.trou++;else{o.mur=Math.min(o.mur,R-top);if(Math.hypot(q,Math.max(0,W/2-D))<b)o.ouvre++}}}
  if(row>best&&row>0){best=row;o.yv=y}}return o}
root.CNC={sdf,round,sample,female,male,fill,contours,raster,pathsFemale,pathsMale,gcode,check,maxOf,clamp};
})(typeof self!='undefined'?self:globalThis);
