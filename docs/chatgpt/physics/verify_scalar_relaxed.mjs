// DERIVED: exact verification only; no numerical libraries or eigensolver.
import {readFileSync} from "node:fs";

function compositions(n,k){if(k===1)return [[n]];const out=[];for(let j=0;j<=n;j++)for(const r of compositions(n-j,k-1))out.push([j,...r]);return out;}
function isqrt(n){if(n<2n)return n;let x=n,y=(x+1n)/2n;while(y<x){x=y;y=(x+n/x)/2n;}return x;}
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;}
function need(ok,message){if(!ok)throw Error(message);}
function verify(data){
 need(data.L==="-237/100"&&data.ell==="46/5"&&data.beta==="100/1157","wrong parameters");
 const states=compositions(12,4).filter(m=>m[0]!==12),idx=new Map(states.map((m,i)=>[m.join(","),i]));
 need(states.length===454&&data.v.length===454,"wrong dimension");
 need(data.v.every(z=>typeof z==="string"&&/^[1-9][0-9]*$/.test(z)),"witness must contain positive integers");
 const v=data.v.map(BigInt),Q=1000000000000n,D=115700n,den=2n*Q*D;
 const diagonal=states.map(s=>{
  const s1=s.reduce((a,c,n)=>a+c*n,0),s2=s.reduce((a,c,n)=>a+c*n*n,0);
  return D*BigInt(s2)+5785n*BigInt(s1)-10000n*BigInt(s[3])+274209n;
 });
 const row=diagonal.map((d,i)=>d*2n*Q*v[i]),neighbors=Array.from({length:454},()=>[]);
 let edges=0;
 states.forEach((m,j)=>{for(let n=0;n<3;n++)if(m[n]){
  const dest=[...m];dest[n]--;dest[n+1]++;
  const i=idx.get(dest.join(","));
  if(i!==undefined){
   const k=BigInt((n+1)*m[n]*(m[n+1]+1)),u=isqrt(k*Q*Q)+1n;
   need((u-1n)**2n<=k*Q*Q&&k*Q*Q<u*u,"invalid radical enclosure");
   row[i]-=u*D*v[j];row[j]-=u*D*v[i];
   neighbors[i].push([j,u]);neighbors[j].push([i,u]);edges++;
  }
 }});
 need(edges===1091,"wrong number of edges");
 need(row.every(z=>z>0n),"nonpositive integer row");
 // A second row implementation uses reduced rational pairs.
 function add(a,b){const p=a[0]*b[1]+b[0]*a[1],q=a[1]*b[1],g=gcd(p,q);return [p/g,q/g];}
 for(let i=0;i<454;i++){
  let r=[diagonal[i]*v[i],D];
  for(const [j,u] of neighbors[i])r=add(r,[-u*v[j],2n*Q]);
  need(r[0]>0n&&r[0]*den===row[i]*r[1],"fraction/integer discrepancy");
 }
 let m=0;for(let i=1;i<454;i++)if(row[i]*v[m]<row[m]*v[i])m=i;
 const numer=row[m],d=den*v[m],g=gcd(numer,d);
 const cnum=1793n*400n-79n*9072n,cden=9072n*400n,cg=gcd(cnum,cden);
 need(cnum/cg===2n&&cden/cg===14175n,"gap arithmetic failed");
 return {status:"PASS",matrix_order:454,edges,fraction_rows:454,integer_rows:454,
 minimum_exact_scaled_row_margin:(numer/g)+"/"+(d/g),
 asymptotic_excess_energy_gap:"2/14175",
 scope:"fixed interiors; arbitrary scalar states and graph-scalar entanglement; U=mu=K=tau=1, W>=0"};
}

const file=process.argv[2]??new URL("./scalar-relaxed-isolation-witness.json",import.meta.url);
console.log(JSON.stringify(verify(JSON.parse(readFileSync(file,"utf8"))),null,2));
