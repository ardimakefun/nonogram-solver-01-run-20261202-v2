// Clean-room deterministic Nonogram solver: CNF CDCL (1-UIP, LBD, CSR) + live linear damped BP.
import{existsSync as E,mkdirSync as K,readdirSync as D,readFileSync as R,writeFileSync as W}from'node:fs';
import{join as J}from'node:path';
const I=Int32Array,F=Float64Array,U=Uint8Array,S=Int8Array,{abs:A,exp:X,log:G,max:X1,min:N1,floor:L0}=Math,Z=1e-9;
const ps0=s=>{
const a=s.trim().split('\n'),[w,h]=a[0].trim().split(/\s+/).map(Number),r=[],c=[],p=t=>(t=t.trim())==='0'||!t?new I(0):I.from(t.split(/\s+/).map(Number));
for(let y=0;y<h;y++)r.push(p(a[1+y]));for(let x=0;x<w;x++)c.push(p(a[1+h+x]));return{W:w,H:h,R:r,C:c};
};
const pp=(L,c)=>{
const k=c.length,e=new I(k),l=new I(k);
if(k){for(let j=1;j<k;j++)e[j]=e[j-1]+c[j-1]+1;l[k-1]=L-c[k-1];for(let j=k-2;j>=0;j--)l[j]=l[j+1]-c[j]-1;}
return{c,k,e,l};
};
function mBP({W,H,R,C}){
const N=W*H,m=X1(W,H),cp=N1(9.5,650/m); // exp(-cp)^m>=exp(-650) prevents Float64 underflow
const pr=R.map(c=>pp(W,c)),pc=C.map(c=>pp(H,c)),rc=new F(N),cr=new F(N),bl=new F(N);
let mk=0;for(const r of R)if(r.length>mk)mk=r.length;for(const c of C)if(c.length>mk)mk=c.length;
const p0=new F(m),p1=new F(m),xt=new F(m),ou=new F(m),eb=new I(m+1),fb=new I(m+1),f0=new F(m+1),f1=new F(m+1),s0=new F(m+1),fw=new F((mk+1)*(m+1)),bw=new F((mk+1)*(m+1));
const mg=(L,{c,k,e,l},v,bs,st)=>{
if(!k){for(let i=0;i<L;i++){if(v[1+bs+i*st]===1)return 0;ou[i]=Z;}return 1;}
f0[0]=f1[0]=1;eb[0]=fb[0]=0;
for(let i=0;i<L;i++){
let g=v[1+bs+i*st],v0,v1,a=0,b=0;
if(g===1){v0=0;v1=1;a=1;}else if(g===-1){v0=1;v1=0;b=1;}else{const x=xt[i];v1=1/(1+X(-(x>cp?cp:x<-cp?-cp:x)));v0=1-v1;}
p0[i]=v0;p1[i]=v1;eb[i+1]=eb[i]+a;fb[i+1]=fb[i]+b;f0[i+1]=a?f0[i]:f0[i]*v0;f1[i+1]=b?f1[i]:f1[i]*v1;
}
s0[L]=1;for(let i=L-1;i>=0;i--)s0[i]=eb[i+1]>eb[i]?0:s0[i+1]*p0[i];
const w1=L+1;fw.fill(0,0,(k+1)*w1);for(let i=0;i<=L;i++)fw[i]=eb[i]?0:f0[i];
for(let j=1;j<=k;j++){
const n=c[j-1],r=j*w1,p=(j-1)*w1,lm=j===k?L:l[j];
for(let i=e[j-1]+n;i<=lm;i++){
let w=p0[i-1]>0?fw[r+i-1]*p0[i-1]:0,s=i-n;
if(s<=l[j-1]&&fb[i]===fb[s]){const bk=f1[i]/f1[s];if(j===1){if(!eb[s])w+=f0[s]*bk;}else if(p0[s-1]>0)w+=fw[p+s-1]*p0[s-1]*bk;}
fw[r+i]=w;
}
}
const tot=fw[k*w1+L];if(tot<=0)return 0;
bw.fill(0,0,(k+1)*w1);for(let i=0;i<=L;i++)bw[k*w1+i]=s0[i];
for(let j=k-1;j>=0;j--){
const n=c[j],r=j*w1,no=(j+1)*w1,lo=j?e[j-1]+c[j-1]+1:0;
for(let i=l[j];i>=lo;i--){
let w=p0[i]>0?bw[r+i+1]*p0[i]:0;
if(i>=e[j]){const nd=i+n;if(fb[nd]===fb[i]){const bk=f1[nd]/f1[i];if(j===k-1){if(s0[nd]>0)w+=s0[nd]*bk;}else if(p0[nd]>0)w+=bw[no+nd+1]*p0[nd]*bk;}}
bw[r+i]=w;
}
}
for(let x=0;x<L;x++){
const g=v[1+bs+x*st];if(g===1){ou[x]=1-Z;continue;}if(g===-1){ou[x]=Z;continue;}
let we=0;for(let j=0;j<=k;j++){if(j>0&&x<e[j-1]+c[j-1])break;if(j<k&&x+1>l[j])continue;we+=fw[j*w1+x]*bw[j*w1+x+1];}
ou[x]=1-N1(1-Z,X1(Z,(we*p0[x])/tot));
}
return 1;
};
const ps=(v,ir,dm)=>{
const cn=ir?H:W,L=ir?W:H,st=ir?1:W,cl=ir?pr:pc,sr=ir?cr:rc,ds=ir?rc:cr;
for(let id=0;id<cn;id++){
const bs=ir?id*W:id;let uk=0;for(let i=0;i<L;i++){const po=bs+i*st;xt[i]=sr[po];if(!v[1+po])uk=1;}
if(!uk)continue;if(!mg(L,cl[id],v,bs,st))return 0;
for(let i=0;i<L;i++){const po=bs+i*st;if(!v[1+po])ds[po]=dm*X1(-9.2,N1(9.2,G(ou[i]/(1-ou[i]))-sr[po]))+(1-dm)*ds[po];}
}
return 1;
};
return{bl,rs:()=>{rc.fill(0);cr.fill(0);},rn(v,it,dm,cf){
for(let t=0;t<it;t++)if(cf?!ps(v,0,dm)||!ps(v,1,dm):!ps(v,1,dm)||!ps(v,0,dm))return 0;
for(let i=0;i<N;i++){const g=v[1+i];bl[i]=g===1?1:g===-1?0:1/(1+X(-(rc[i]+cr[i])));}return 1;
}};
}
function sv(pz){
const{W,H,R,C}=pz,N=W*H;let nv=N;
const un=[],b0=[],b1=[],bg=[],ac=l=>l.length===1?un.push(l[0]):l.length===2?(b0.push(l[0]),b1.push(l[1])):bg.push(l);
const el=(cv,cl)=>{
const L=cv.length,{c,k,e,l}=pp(L,cl);if(!k){for(let i=0;i<L;i++)un.push(-cv[i]);return;}
const sl=l[0]-e[0];if(sl<0){bg.push([]);return;}
if(!sl){const fx=new U(L);for(let j=0;j<k;j++)for(let t=e[j];t<e[j]+c[j];t++)fx[t]=1;for(let i=0;i<L;i++)un.push(fx[i]?cv[i]:-cv[i]);return;}
const P=[],B=[];
for(let j=0;j<k;j++){
const pj=new I(sl),bj=new I(sl+1);for(let d=0;d<sl;d++)pj[d]=++nv;bj[0]=pj[0];bj[sl]=-pj[sl-1];
for(let d=1;d<sl;d++){const b=++nv;bj[d]=b;ac([-pj[d-1],pj[d]]);ac([-b,pj[d]]);ac([-b,-pj[d-1]]);ac([-pj[d],pj[d-1],b]);}
P.push(pj);B.push(bj);
}
for(let j=0;j<k-1;j++)for(let d=0;d<sl;d++)ac([-P[j+1][d],P[j][d]]);
const co=Array.from({length:L},()=>[]);
for(let j=0;j<k;j++){
const n=c[j],ej=e[j],pj=P[j],bj=B[j];
for(let d=0;d<=sl;d++){const s=ej+d,b=bj[d];for(let t=s;t<s+n;t++){ac([-b,cv[t]]);co[t].push(b);}if(s>0)ac([-b,-cv[s-1]]);if(s+n<L)ac([-b,-cv[s+n]]);}
if(n>=2)for(let i=0;i<L;i++){const dl=X1(0,i-n+1-ej),dh=N1(sl,i-ej);if(dl<dh)ac(!dl&&dh===sl?[cv[i]]:!dl?[-pj[dh],cv[i]]:dh===sl?[pj[dl-1],cv[i]]:[pj[dl-1],-pj[dh],cv[i]]);}
}
for(let i=0;i<L;i++)ac([-cv[i],...co[i]]);
};
const eAll=(A0,B0,m1,m2,Z0)=>{for(let a=0;a<A0;a++){const v=new I(B0);for(let b=0;b<B0;b++)v[b]=1+a*m1+b*m2;el(v,Z0[a]);}};
eAll(H,W,W,1,R);eAll(W,H,1,W,C);
const ec=x=>x>0?x<<1:((-x)<<1)|1,nL=(nv+1)*2,vl=new S(nv+1),ph=new S(nv+1),lv0=new I(nv+1),rs=new I(nv+1).fill(-1),tr=new I(nv),tl=[];
let tn=0,qh=0;
const lv=l=>{const x=vl[l>>1];return!x?0:l&1?-x:x;},ag=(l,r,d)=>{const x=l>>1,s=l&1?-1:1;vl[x]=ph[x]=s;lv0[x]=d;rs[x]=r;tr[tn++]=l;};
for(const u of un){const l=ec(u),x=lv(l);if(x===-1)return vl;if(!x)ag(l,-1,0);}
const bd=new I(nL);for(let i=0;i<b0.length;i++){bd[ec(-b0[i])]++;bd[ec(-b1[i])]++;}
const bs=new I(nL+1);for(let l=0;l<nL;l++)bs[l+1]=bs[l]+bd[l];
const bt=new I(bs[nL]),bc=bs.slice();for(let i=0;i<b0.length;i++){const a=ec(b0[i]),b=ec(b1[i]);bt[bc[a^1]++]=b;bt[bc[b^1]++]=a;}
const cs=[],cb=[],ca=[],ws=Array.from({length:nL},()=>[]);
for(const rc of bg){if(!rc.length)return vl;const c=new I(rc.length);for(let i=0;i<rc.length;i++)c[i]=ec(rc[i]);const id=cs.length;cs.push(c);cb.push(0);ca.push(1);ws[c[0]].push(id,c[1]);ws[c[1]].push(id,c[0]);}
const oc=cs.length,va=new F(nv+1),hp=new I(N),ho=new I(nv+1).fill(-1);let vi=1,hs=0;
const up=i=>{const v=hp[i],a=va[v];while(i>0){const p=(i-1)>>1,q=hp[p];if(va[q]>=a)break;hp[i]=q;ho[q]=i;i=p;}hp[i]=v;ho[v]=i;};
const dn=i=>{const v=hp[i],a=va[v];while(1){let c=(i<<1)+1;if(c>=hs)break;if(c+1<hs&&va[hp[c+1]]>va[hp[c]])c++;const q=hp[c];if(a>=va[q])break;hp[i]=q;ho[q]=i;i=c;}hp[i]=v;ho[v]=i;};
const hU=v=>{if(v<=N&&ho[v]<0){ho[v]=hs;hp[hs++]=v;up(hs-1);}},hO=()=>{const t=hp[0];ho[t]=-1;if(--hs>0){hp[0]=hp[hs];ho[hp[0]]=0;dn(0);}return t;};
const bm=v=>{va[v]+=vi;if(va[v]>1e100){for(let i=1;i<=nv;i++)va[i]*=1e-100;vi*=1e-100;}if(ho[v]>=0)up(ho[v]);};
for(let v=1;v<=N;v++)if(!vl[v])hU(v);
let ct=0,ci=-1,cA=0,cB=0;
const pp2=()=>{
const d=tl.length;
while(qh<tn){
const p=tr[qh++],be=bs[p+1];
for(let bi=bs[p];bi<be;bi++){const o=bt[bi],ov=lv(o);if(ov===-1){ct=1;cA=p^1;cB=o;qh=tn;return 1;}if(!ov)ag(o,-2-(p^1),d);}
const fl=p^1,w=ws[fl];let i=0,j=0;
while(i<w.length){
const id=w[i++],bl=w[i++];if(!ca[id])continue;if(lv(bl)===1){w[j++]=id;w[j++]=bl;continue;}
const c=cs[id];if(c[0]===fl){c[0]=c[1];c[1]=fl;}const v0=lv(c[0]);if(v0===1){w[j++]=id;w[j++]=c[0];continue;}
let ok=0;for(let k=2;k<c.length;k++)if(lv(c[k])!==-1){c[1]=c[k];c[k]=fl;ws[c[1]].push(id,c[0]);ok=1;break;}
if(ok)continue;w[j++]=id;w[j++]=c[0];
if(v0===-1){while(i<w.length){const ri=w[i++],rb=w[i++];if(ca[ri]){w[j++]=ri;w[j++]=rb;}}w.length=j;ct=0;ci=id;qh=tn;return 1;}else ag(c[0],id,d);
}
w.length=j;
}
return 0;
};
const sn=new U(nv+1),ls=new U(nv+1),ol=[],cl2=[],t2=new I(2);
const rd2=lt=>{
const st=[lt],ad=[],pq=q=>{const v=q>>1;if(sn[v]||lv0[v]<=0)return 1;if(rs[v]===-1)return 0;sn[v]=1;ad.push(v);st.push(q);return 1;};
while(st.length){
const r=rs[st.pop()>>1];
if(r===-1){for(const v of ad)sn[v]=0;return 0;}
if(r<-1){if(!pq(-(r+2))){for(const v of ad)sn[v]=0;return 0;}}
else{const rc=cs[r];for(let j=1;j<rc.length;j++)if(!pq(rc[j])){for(const v of ad)sn[v]=0;return 0;}}
}
for(const a of ad)cl2.push(a);return 1;
};
const an=()=>{
ol.length=0;ol.push(0);cl2.length=0;let pc=0,p=-1,ix=tn-1,f=1;const d=tl.length;
while(1){
let c,st;if(f){f=0;c=ct?(t2[0]=cA,t2[1]=cB,t2):cs[ci];st=0;}else{const r=rs[p>>1];c=r<-1?(t2[0]=p,t2[1]=-(r+2),t2):cs[r];st=1;}
for(let j=st;j<c.length;j++){const q=c[j],v=q>>1;if(!sn[v]&&lv0[v]>0){bm(v);sn[v]=1;if(lv0[v]>=d)pc++;else{ol.push(q);cl2.push(v);}}}
while(!sn[tr[ix--]>>1]);p=tr[ix+1];sn[p>>1]=0;if(--pc<=0)break;
}
ol[0]=p^1;let kp=1;for(let i=1;i<ol.length;i++)if(!rd2(ol[i]))ol[kp++]=ol[i];ol.length=kp;
let btL=0,lbd=1;for(let i=1;i<ol.length;i++){const dl=lv0[ol[i]>>1];if(dl>btL)btL=dl;if(!ls[dl]){ls[dl]=1;lbd++;}}
for(let i=1;i<ol.length;i++)ls[lv0[ol[i]>>1]]=0;for(let i=0;i<cl2.length;i++)sn[cl2[i]]=0;
if(ol.length>1){let mx=1;for(let i=2;i<ol.length;i++)if(lv0[ol[i]>>1]>lv0[ol[mx]>>1])mx=i;const t=ol[1];ol[1]=ol[mx];ol[mx]=t;}
return[btL,lbd];
};
const bt2=t=>{while(tl.length>t){const lm=tl.pop();while(tn>lm){const l=tr[--tn],v=l>>1;vl[v]=0;rs[v]=-1;hU(v);}}qh=tn;};
let aL=0,mL=3000;
const rDB=()=>{const lk=new U(cs.length);for(let i=0;i<tn;i++){const r=rs[tr[i]>>1];if(r>=oc)lk[r]=1;}const c2=[];for(let id=oc;id<cs.length;id++)if(ca[id]&&!lk[id]&&cb[id]>2)c2.push(id);c2.sort((a,b)=>cb[b]-cb[a]||cs[b].length-cs[a].length);for(let i=0;i<(c2.length>>1);i++){ca[c2[i]]=0;aL--;}mL=L0(mL*1.1)+300;};
const lu=i=>{let z=1,q=0;while(z<i+1){q++;z=2*z+1;}while(z-1!==i){z=(z-1)>>1;q--;i%=z;}return 1<<q;};
const bp=mBP(pz),sh=[[25,6,20,.35,250,0],[20,5,15,.35,400,1],[35,6,12,.3,600,0],[15,4,25,.4,12000,1]],mC=N<=1000?15000:10000;
let tc=0,si=0,sc=0,ri=0,nr=256,dc=999,cln=0,rn=0,cm=0,bq=[],bi=0;
const rf2=(it,dm,cf,rt)=>{
rn++;if(rt)bp.rs();if(!bp.rn(vl,it,dm,cf)){cm=1;cln=dc=0;return;}
bq=[];for(let i=0;i<N;i++)if(!vl[1+i]){const b=bp.bl[i],f=A(b-.5);ph[1+i]=b>=.5?1:-1;if(!va[1+i])va[1+i]=f;bq.push({v:1+i,c:f});}
bq.sort((a,b)=>b.c-a.c);bi=dc=cm=0;
};
while(tc<mC){
if(pp2()){
tc++;sc++;cln=0;cm=1;if(!tl.length)return vl;
const[btL,lbd]=an(),lr=I.from(ol);bt2(btL);
if(lr.length===1)ag(lr[0],-1,0);else{const id=cs.length;cs.push(lr);cb.push(lbd);ca.push(1);aL++;ws[lr[0]].push(id,lr[1]);ws[lr[1]].push(id,lr[0]);ag(lr[0],id,btL);}
vi/=.95;if(aL>mL)rDB();const s=sh[si];
if(sc>=s[4]&&si<3){bt2(0);si++;sc=rn=cm=cln=0;va.fill(0);vi=1;ri=0;nr=tc+256;}
else if(si===3&&tc>=nr){bt2(0);ri++;nr=tc+256*lu(ri);rn=cm=cln=0;}
}else{
const s=sh[si];if(!rn)rf2(s[0],s[3],s[5],1);else if(((cm&&cln>=15)||(!cm&&dc>=s[2]))&&rn<180)rf2(s[1],s[3],s[5],0);
let v=0;if(!cm)while(bi<bq.length){const c=bq[bi++].v;if(!vl[c]){v=c;break;}}
if(!v)while(hs>0){const c=hO();if(!vl[c]){v=c;break;}}
if(!v)return vl;dc++;cln++;tl.push(tn);ag((v<<1)|(ph[v]===1?0:1),-1,tl.length);
}
}
return vl;
}
const IN=process.env.MAKEFUN_INPUT_DIR??'/input',OUT=process.env.MAKEFUN_OUTPUT_DIR??'/output';
for(const id of D(IN,{withFileTypes:true}).filter(d=>d.isDirectory()&&E(J(IN,d.name,'puzzle.txt'))).map(d=>d.name).sort()){
const pz=ps0(R(J(IN,id,'puzzle.txt'),'utf8')),v=sv(pz),rw=[];
for(let y=0;y<pz.H;y++){let s='';const b=1+y*pz.W;for(let x=0;x<pz.W;x++)s+=v[b+x]===1?'#':'.';rw.push(s);}
K(J(OUT,id),{recursive:true});W(J(OUT,id,'solution.txt'),rw.join('\n')+'\n');
}
