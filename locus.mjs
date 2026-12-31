// SPDX-License-Identifier: MIT
// Standalone ES module from the Locus browser application.
// All arrays use the same variant order. Alleles must be aligned upstream.

const Regional=(()=>{
 const sum=v=>v.reduce((x,y)=>x+y,0)
 const lse=v=>{const a=Math.max(...v);return a===-Infinity?a:a+Math.log(sum(v.map(x=>Math.exp(x-a))))}
 const logadd=(x,y)=>x===-Infinity?y:y===-Infinity?x:Math.max(x,y)+Math.log1p(Math.exp(-Math.abs(x-y)))

 // Compute H0–H4 posteriors using log-space sums of approximate Bayes factors.
 function coloc(rows,p12=1e-5,sd=1){
  if(rows.length<10)throw Error('Fewer than 10 shared variants. Try a wider region.')
  if(!(sd>0&&sd<=100&&p12>0&&p12<=1e-4))throw Error('Check the prior probabilities and expression standard deviation.')
  const abf=(b,se,w)=>{const r=w*w/(w*w+se*se);return .5*(Math.log(se*se/(se*se+w*w))+r*(b/se)**2)}
  const a=rows.map(t=>abf(t.bx,t.sx,.15*sd)),b=rows.map(t=>abf(t.by,t.sy,.2))
  const joint=a.map((x,i)=>x+b[i]), z=lse(joint)
  let pa=-Infinity,pb=-Infinity,h3=-Infinity
  for(let i=0;i<a.length;i++){
   h3=logadd(h3,logadd(a[i]+pb,b[i]+pa))
   pa=logadd(pa,a[i]);pb=logadd(pb,b[i])
  }
  const hp=[0,Math.log(1e-4)+pa,Math.log(1e-4)+pb,Math.log(1e-8)+h3,Math.log(p12)+z],den=lse(hp)
  const pp=hp.map(x=>Math.exp(x-den))
  if(!pp.every(Number.isFinite))throw Error('Colocalization results are outside the numerical range.')
  return {pp,weights:joint.map(x=>Math.exp(x-z)),p12,sd}
 }

 // Jacobi diagonalization for the small HEIDI covariance matrix. Mutates A.
 function eigen(A){
  const n=A.length
  for(let k=0;k<85*n*n;k++){
   let max=0,p=0,q=0
   for(let i=1;i<n;i++)for(let j=0;j<i;j++)if(Math.abs(A[i][j])>max){p=i;q=j;max=Math.abs(A[i][j])}
   if(max<1e-12)return A.map((r,i)=>r[i])
   const a=A[p][p],b=A[q][q],c=A[p][q],t=.5*Math.atan2(2*c,b-a),co=Math.cos(t),si=Math.sin(t)
   for(let j=0;j<n;j++)if(j!==q&&j!==p){
    const u=A[j][p],v=A[j][q]
    A[p][j]=A[j][p]=co*u-si*v;A[q][j]=A[j][q]=si*u+co*v
   }
   A[p][p]=co*co*a+si*si*b-2*si*co*c;A[q][q]=si*si*a+co*co*b+2*si*co*c
   A[p][q]=A[q][p]=0
  }
  throw Error('Could not compute correlation matrix eigenvalues.')
 }
 function normTail(z){
  const x=Math.abs(z)/Math.SQRT2,t=1/(1+.5*x)
  let r=.17087277
  for(const c of [-.82215223,1.48851587,-1.13520398,.27886807,-.18628806,.09678418,.37409196,1.00002368])r=c+t*r
  const p=.5*Math.min(1,t*Math.exp(-x*x-1.26551223+t*r))
  return z<0?1-p:p
 }

 // Evaluate the upper tail of a weighted chi-square mixture.
 function mix(q,e){
  if(q<=1e-16)return 1
  const d=Math.max(...e),l=e.map(u=>u/d),x=q/d
  let left=Math.min(...l)<0?.499995/Math.min(...l):-.5*l.length/x,right=.499995
  for(let k=0;k<96;k++){
   const t=(left+right)/2
   if(sum(l.map(v=>v/(1-2*t*v)))<x)left=t;else right=t
  }
  const t=(left+right)/2
  if(Math.abs(t)<1e-4){
   const a=sum(e)**2/sum(e.map(x=>x*x))/2,y=q*sum(e)/(2*sum(e.map(x=>x*x)))
   let term=1/a,series=term,logg=0,b=a
   while(b<16){logg-=Math.log(b);b++}
   logg+=(b-.5)*Math.log(b)-b+.5*Math.log(2*Math.PI)+1/(12*b)-1/(360*b**3)+1/(1260*b**5)
   for(let k=1;k<=180;k++){term*=y/(a+k);series+=term;if(term<1e-16)break}
   return Math.max(0,1-series*Math.exp(-y+a*Math.log(y)-logg))
  }
  const w=Math.sign(t)*Math.sqrt(2*t*x+sum(l.map(a=>Math.log1p(-2*t*a))))
  const v=t*Math.sqrt(2*sum(l.map(a=>(a/(1-2*t*a))**2)))
  // Match the SMR implementation of the normal tail in Kuonen's approximation.
  const z=w+Math.log(v/w)/w,u=1/(1+.2316419*Math.abs(z))
  const tail=Math.exp(-.5*z*z)/Math.sqrt(2*Math.PI)*u*(.31938153+u*(-.356563782+u*(1.781477937+u*(-1.821255978+1.330274429*u))))
  return z>=0?tail:1-tail
 }

 // Estimate the lead-variant effect and, when possible, test heterogeneity.
 function smr(rows,ld){
  const z=rows.map(r=>r.bx/r.sx),byZ=(a,b)=>Math.abs(z[b])-Math.abs(z[a]),idx=rows.map((_,i)=>i).sort(byZ)
  const top=idx[0],t=rows[top],pX=2*normTail(Math.abs(z[top]))
  if(pX>=5e-8||t.px>=5e-8)return {top,pX,why:'The lead eQTL does not meet P < 5 × 10⁻⁸.'}
  const beta=t.by/t.bx,se=Math.hypot(t.sy/t.bx,beta*t.sx/t.bx)
  const res={top,beta,se,pX,p:2*normTail(Math.abs(beta/se))}
  if(!ld)return {...res,why:'HEIDI requires a signed LD matrix.'}
  let a=idx.filter(i=>z[i]**2>10.000001).slice(0,500).filter(i=>i===top||(ld[top][i]**2>.05&&ld[top][i]**2<.9)).sort((a,b)=>a-b)
  const edges=[],degree=new Uint16Array(rows.length)
  for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)if(ld[a[i]][a[j]]**2>.9){
   edges.push([a[i],a[j]]);degree[a[i]]++;degree[a[j]]++
  }
  const rm=new Set(edges.map(([i,j])=>degree[i]>=degree[j]?i:j))
  a=a.filter(i=>!rm.has(i)).sort(byZ).slice(0,20)
  res.used=a
  if(a.length<3)return {...res,why:'HEIDI requires at least three variants after LD pruning.'}
  const r=rows.map(t=>t.by/t.bx)
  const cov=(i,j)=>ld[i][j]*(rows[i].sy*rows[j].sy/(rows[i].bx*rows[j].bx)+r[i]*r[j]/(z[i]*z[j]))-r[i]*r[j]/(z[i]*z[j])**2
  const sub=a.slice(1),m=sub.map(i=>sub.map(j=>cov(top,top)+cov(i,j)-cov(top,i)-cov(top,j)+(i===j?1e-8:0)))
  const varD=m.map((v,i)=>v[i])
  if(varD.some(v=>!Number.isFinite(v)||v<=0))return {...res,why:'Nonpositive variance. Check the LD matrix.'}
  const q=sum(sub.map((i,k)=>(r[top]-r[i])**2/varD[k]))
  const e=eigen(m.map((v,i)=>v.map((x,j)=>x/Math.sqrt(varD[i]*varD[j]))))
  if(e.some(v=>v<-.00001))return {...res,why:'The variance matrix derived from LD is invalid.'}
  const h=mix(q,e)
  return Number.isFinite(h)&&h>=0&&h<=1?{...res,h,q}:{...res,why:'Heterogeneity statistic outside the numerical range.'}
 }

 // Check shape, labels and numeric ranges before a regional calculation.
 function validate(data){
  const {rows,ld}=data
  if(!Array.isArray(rows)||rows.length<10||rows.length>3500)throw Error('Provide 10–3,500 shared variants in a single region.')
  const ids=new Set(),pos=new Set()
  for(const t of rows){
   if(!/^rs[1-9]\d{0,14}$/.test(t.id)||ids.has(t.id)||pos.has([t.pos,t.ea,t.oa].join('_'))||!/^(?:[1-9]|1\d|2[0-2])$/.test(t.chr)||String(t.chr)!==String(rows[0].chr)||!Number.isInteger(t.pos)||t.pos<1||!/^[ACGT]{2}$/.test(t.ea+t.oa)||t.ea===t.oa||![t.bx,t.by,t.sy,t.sx,t.px,t.py].every(Number.isFinite)||t.sx<=0||t.sy<=0||t.px<0||t.py<0||t.px>1||t.py>1||Math.max(Math.abs(t.bx/t.sx),Math.abs(t.by/t.sy))>1e5)throw Error('Invalid rsID, chromosome, alleles or summary statistics · '+String(t.id).slice(0,25))
   ids.add(t.id);pos.add([t.pos,t.ea,t.oa].join('_'))
  }
  if(ld){
   if(ld.length!==rows.length)throw Error('Unexpected LD matrix size.')
   for(let i=0;i<ld.length;i++){
    const line=ld[i]
    if(line.length!==ld.length||Math.abs(line[i]-1)>1e-5||line.some((x,j)=>!Number.isFinite(x)||Math.abs(x)>1.000001||Math.abs(x-ld[j][i])>1e-5))throw Error('Verify that the LD correlation matrix is symmetric.')
   }
  }
  return data
 }
 return {coloc,smr,validate}
})()

const SweepStats=(()=>{
 const key=t=>[t.pos,t.oa,t.ea].join('-')
 function assert(ok,msg){if(!ok)throw Error(msg)}

 // Prepare a reusable exposure panel. This method sets panel.leadID.
 function verify(panel){
  const {rows,ld}=panel
  Regional.validate({ld,rows:rows.map(r=>({...r,by:0,sy:1,py:1}))})
  assert(ld&&rows.length<=2000&&rows.every((v,i)=>Number.isFinite(v.afLD)&&v.afLD>=.01&&v.afLD<=.99&&(!i||rows[i-1].pos<=v.pos)),'Could not verify the LD reference and variant alignment.')
  const lead=rows.reduce((s,t)=>Math.abs(s.bx/s.sx)>=Math.abs(t.bx/t.sx)?s:t)
  panel.leadID=lead.id
  const test=Regional.smr(rows.map(r=>({...r,by:0,sy:1})),null)
  assert(test.p!=null,'No expression instrument meets P < 5 × 10⁻⁸ in this region. Try a different tissue.')
  return panel
 }
 function eligibility(t,x){
  const [beta,se,p,af]=x
  return x.every(Number.isFinite)&&se>0&&p>=0&&p<=1&&af>=.01&&af<=.99&&Math.abs(t.afLD-af)<=.1&&Math.abs(beta/se)<1e5
 }

 // Read one outcome stored as consecutive [effect, SE, P, allele frequency] tuples.
 function subset(panel,vector){
  const idx=[],rows=[]
  panel.rows.forEach((t,i)=>{
   const x=vector.subarray(i*4,i*4+4)
   if(x.length===4&&eligibility(t,x)){
    rows.push({...t,by:x[0],sy:x[1],py:x[2],afY:x[3]})
    idx.push(i)
   }
  })
  return {rows,idx}
 }
 function matrix(panel,idx){return idx.length===panel.rows.length?panel.ld:idx.map(i=>idx.map(j=>panel.ld[i][j]))}

 // Compute one outcome and cache its LD submatrix for repeated masks.
 function calc(panel,vector){
  const {rows,idx}=subset(panel,vector),n=rows.length
  if(n<10)return {n,why:'Fewer than 10 shared variants.'}
  if(!rows.some(x=>x.id===panel.leadID))return {n,why:'The lead eQTL lacks GWAS statistics or falls outside the allele frequency limits.'}
  // The indices in LD stay in genomic order even for outcomes with different missing rows.
  let ld=panel.ld
  if(n!==panel.rows.length){
   const hash=idx.join(',')
   if(panel.lastIndex!==hash){panel.lastIndex=hash;panel.lastLD=matrix(panel,idx)}
   ld=panel.lastLD
  }
  const res={n}
  try{
   const a=Regional.coloc(rows)
   if(!Number.isFinite(a.pp?.[4])||a.pp[4]<0||a.pp[4]>1)throw Error('PP4 out of range')
   res.pp=a.pp;res.h4=a.pp[4]
  }catch(e){res.colocHold='Colocalization on hold · '+e.message}
  try{
   const r=Regional.smr(rows,ld)
   assert(rows[r.top].id===panel.leadID,'Lead eQTL mismatch')
   Object.assign(res,{p:r.p,h:r.h,beta:r.beta,se:r.se,k:r.used?.length||0})
   if(![r.p,r.h,r.beta,r.se].every(Number.isFinite))res.why=r.why||'Insufficient data for testing'
  }catch(e){res.why=e.message}
  return res
 }
 function vectorAt(flat,n,j){
  const out=new Float64Array(flat.length/n)
  for(let i=0;i<out.length;i+=4){const p=i*n+j*4;out[i]=flat[p];out[i+1]=flat[p+1];out[i+2]=flat[p+2];out[i+3]=flat[p+3]}
  return out
 }
 function ukVariant(d,t,meta,index){
  assert(d&&String(d.chrom)===String(t.chr)&&Number(d.pos)===t.pos&&d.ref===t.oa&&d.alt===t.ea&&String(d.rsids).split(/[;,|\s]+/).includes(t.id)&&Array.isArray(d.phenos),'UKB variant or allele mismatch')
  const v=new Float64Array(meta.length*4).fill(NaN),seen=new Set()
  for(const a of d.phenos){
   const j=index.get(String(a.phenocode))
   if(j===undefined)continue
   assert(!seen.has(j),'Duplicate phenotype')
   seen.add(j)
   const m=meta[j]
   if(m.name!==a.phenostring||m.ncase!==a.num_cases||m.ncontrol!==a.num_controls)continue
   const x=[a.beta,a.sebeta,a.pval,a.af]
   if(x.every(Number.isFinite))v.set(x,4*j)
  }
  return v
 }
 function fgVariant(panel,iter){
  const v=new Float64Array(panel.rows.length*4).fill(NaN)
  const index=new Map(panel.rows.map((t,i)=>[key(t),i]))
  let saw=0,found=0
  for(const line of iter){
   const f=line.split('\t')
   if(f.length!==13||f[0]!==String(panel.rows[0].chr))continue
   saw++
   const i=index.get([f[1],f[2],f[3]].join('-'))
   if(i===undefined||!f[4].split(/[,; ]/).includes(panel.rows[i].id))continue
   const x=[f[8],f[9],f[6],f[10]]
   if(x.every(s=>s.trim()!==''&&Number.isFinite(+s))){v.set(x.map(Number),4*i);found++}
  }
  assert(saw>0&&found>0,'No FinnGen variants could be aligned in this region.')
  return v
 }

 // Assign screening flags in place. The caller must specify the full test count m.
 function classify(records,m,method='bf'){
  const prob=x=>Number.isFinite(x)&&x>=0&&x<=1
  const paired=records.filter(t=>!t.why&&prob(t.p)&&prob(t.h))
  const valid=paired.filter(t=>prob(t.h4))
  const ranked=paired.slice().sort((a,b)=>a.p-b.p)
  let q=1
  for(let i=ranked.length-1;i>=0;i--){const t=ranked[i];q=Math.min(q,t.p*m/(i+1));t.bh=q}
  let count=[0,0,0],accepted=[],two=[],rawTwo=[]
  for(const t of paired){
   t.adj=method==='bh'?t.bh:Math.min(1,t.p*m)
   const s=t.adj<.05,h=t.h>=.01,c=prob(t.h4)&&t.h4>=.8
   t.pair=s&&h;t.rawPair=t.p<.05&&h
   if(t.pair)two.push(t)
   if(t.rawPair)rawTwo.push(t)
   t.pass=t.pair&&c
   t.miss=[s?'':'Adjusted SMR',h?'':'HEIDI',c?'':'PP4'].filter(Boolean).join(' · ')
   if(s){count[0]++;if(h){count[1]++;if(c){count[2]++;accepted.push(t)}}}
  }
  return {valid,accepted,count,two,rawTwo,paired}
 }
 return {verify,calc,subset,matrix,vectorAt,ukVariant,fgVariant,classify}
})()

export { Regional, SweepStats }
