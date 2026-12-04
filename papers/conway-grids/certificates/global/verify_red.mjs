/* Independent BigInt verifier for the 107-grid bound. Use Node.js, no packages. */
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';

import {spawnSync} from 'node:child_process';
import {fileURLToPath} from 'node:url';
const variant=process.argv[2];
if (variant===undefined) {
  for (const branch of ['low','high']) {
    const child=spawnSync(process.execPath,[fileURLToPath(import.meta.url),branch],{stdio:'inherit',windowsHide:true});
    assert.equal(child.status,0);
  }
  process.exit(0);
}
assert(['low','high','sixteen'].includes(variant));
const lo=variant==='sixteen'?16:15;
const g=Math.ceil(16*lo/3);
const certFile=lo===16?'red-flag-dual-16.json':'tier-witness-15-5-'+variant+'.json';
const cert=JSON.parse(readFileSync(new URL(certFile,import.meta.url),'ascii'));
const types = [1, 2, 3, 4, 6];
const weights = new Map();
for (const [index, coeff] of cert.terms) {
  assert(Number.isSafeInteger(index) && index >= 0 && index < cert.rows && !weights.has(index));
  assert(Number.isSafeInteger(coeff) && coeff !== 0);
  weights.set(index, BigInt(coeff));
}
let nRows = 0;
let right = 0n;
const left = [];
function variable() {
  left.push(0n);
  return left.length - 1;
}
function term(row, column, coeff) {
  const w = weights.get(row);
  if (w !== undefined && coeff !== 0) left[column] += w * BigInt(coeff);
}
function row(rhs = 0, equality = false, entries = []) {
  const index = nRows++;
  const w = weights.get(index) ?? 0n;
  assert(equality || w >= 0n);
  right += w * BigInt(rhs);
  for (const [col, coeff] of entries) term(index, col, coeff);
  return index;
}
function eq(rhs = 0, entries = []) {
  return row(rhs, true, entries);
}
const cmp = (a,b) => a-b;
const sum = a => a.reduce((s,x) => s+x, 0);
const bin = x => x*(x-1)/2;
const freq = (a,x) => a.reduce((s,k) => s+Number(k === x),0);
const kind = (a,b) => 7*Math.min(a,b)+Math.max(a,b);
function lex(a,b) {
  for (let i=0; i<Math.min(a.length,b.length); i++) {
    if (a[i] !== b[i]) return a[i]-b[i];
  }
  return a.length-b.length;
}

// Visit every labeled graph once in Gray-code order. The Python verifier
// instead builds graphs by choosing neighbours for each degree sequence.
function allPointGraphs() {
  const edges = [];
  for (let a=0; a<7; a++) for (let b=a+1; b<7; b++) edges.push([a,b]);
  const degrees = Array(7).fill(0);
  const counts = new Uint8Array(49);
  const found = new Map();
  let mask = 0;
  for (let i=0; i<(1<<21); i++) {
    if (i > 0) {
      const flip = i & -i;
      mask ^= flip;
      const [a,b] = edges[31-Math.clz32(flip)];
      const delta = (mask & flip) ? 1 : -1;
      degrees[a] += delta;
      degrees[b] += delta;
    }
    if (degrees.includes(5)) continue;
    counts.fill(0);
    for (let x=mask; x; x &= x-1) {
      const [a,b] = edges[31-Math.clz32(x & -x)];
      counts[kind(degrees[a], degrees[b])]++;
    }
    const d = degrees.slice().sort(cmp);
    const signature = d.join('') + '|' + String.fromCharCode(...counts);
    if (found.has(signature)) continue;
    const profile = [];
    const ordering = [];
    for (let p=0; p<counts.length; p++) if (counts[p]) {
      profile.push([p,counts[p]]);
      ordering.push(p,counts[p]);
    }
    found.set(signature,{d,profile,ordering,e:sum(d)/2,u:freq(d,6)});
  }
  return Array.from(found.values()).sort((a,b) => lex(a.d,b.d) || lex(a.ordering,b.ordering));
}

const points=allPointGraphs();
const kinds=Array.from(new Set(points.flatMap(p=>p.profile.map(([k])=>k)))).sort(cmp);
const pcount=eq(99), deficit=eq(9*(121-g)), redPoints=eq(), gcount=eq(g);
const redGrids=eq(), doubleRed=eq(), direction=row(252*(121-g)), crossing=row(252*(121-g)), redLoad=row();
const loads=new Map(types.map(t=>[t,row()]));
const use=new Map(types.map(t=>[t,row()]));
const sphere=row(99*g);
const number=new Map(kinds.map(k=>[k,eq()]));
const moment=new Map(kinds.map(k=>[k,eq()]));
const range=new Map(kinds.map(k=>[k,[Infinity,-Infinity]]));
for (const p of points) {
  const {d,profile,e,u}=p;
  const x=variable();
  p.col=x;
  const disjoint=bin(e)-sum(d.map(bin));
  const w=4*(disjoint-5*e+35)+sum(d.map(a=>Math.max(0,2-a)*(12-2*a)));
  for (const [index,value] of [[pcount,1],[deficit,11-e],[redPoints,u],
      [direction,w],[crossing,w],[doubleRed,-bin(u)],[sphere,e*e]]) term(index,x,value);
  for (const t of types) {
    term(loads.get(t),x,-(48-t)*freq(d,t));
    term(use.get(t),x,-Math.min(2,t)*(12-2*t)*freq(d,t));
  }
  for (const [k,n] of profile) {
    term(number.get(k),x,-n);
    term(moment.get(k),x,-e*n);
    const lim=range.get(k);
    lim[0]=Math.min(lim[0],e);
    lim[1]=Math.max(lim[1],e);
  }
}

const triples=[];
for (const a of types) for (const b of types) for (const c of types) {
  if (a<=b && b<=c) triples.push([a,b,c]);
}
const fields=[];
for (let i=0; i<triples.length; i++) for (let j=0; j<=i; j++) {
  const rt=triples[i], st=triples[j];
  const rr=Array.from(new Set(rt)), ss=Array.from(new Set(st));
  if (rr.some(r=>ss.some(s=>!number.has(kind(r,s))))) continue;
  const y=variable(), a=freq(rt,6), b=freq(st,6);
  term(gcount,y,1);
  term(redGrids,y,a+b);
  term(doubleRed,y,a*b);
  term(redLoad,y,a*(sum(rt)-6)+b*(sum(st)-6));
  const gridBudget=row(0,false,[[y,-99]]);
  for (const t of types) term(loads.get(t),y,3*(freq(rt,t)*(sum(rt)-t)+freq(st,t)*(sum(st)-t)));
  const cells=new Map();
  for (const r of rr) for (const s of ss) {
    const h=variable(), v=variable(), e=variable();
    cells.set(7*r+s,{r,s,h,v,e});
    const k=kind(r,s), n=freq(rt,r)*freq(st,s), c=r+s-1;
    term(number.get(k),y,n);
    term(moment.get(k),e,n);
    term(gridBudget,e,n);
    const [lo,hi]=range.get(k);
    row(0,false,[[e,-1],[y,lo]]);
    row(0,false,[[e,1],[y,-hi]]);
    row(0,false,[[h,1],[e,-1],[y,c]]);
    row(0,false,[[v,1],[e,-1],[y,c]]);
    row(0,false,[[h,-1],[v,-1],[e,1],[y,-c]]);
    for (const [col,value] of [[h,2*n],[v,2*n],[e,-2*n],[y,2*n*c]]) term(direction,col,value);
  }
  for (const {r,s} of cells.values()) {
    const n=freq(rt,r)*freq(st,s);
    const sides=[
      [s,ss.map(k=>[cells.get(7*r+k).v,freq(st,k)-Number(k===s)])],
      [r,rr.map(k=>[cells.get(7*k+s).h,freq(rt,k)-Number(k===r)])]
    ];
    for (const [deg,entries] of sides) {
      row(0,false,[...entries,[y,-(12-2*deg)]]);
      for (const [col,c] of entries) term(use.get(deg),col,n*c);
      if (deg<=2) {
        term(direction,y,n*(12-2*deg));
        for (const [col,c] of entries) term(direction,col,-n*c);
      }
    }
  }
  fields.push({rt,st,y,cells});
}

const tags=[];
const pointHist=new Map();
const allowed=new Map(kinds.map(k=>[k,new Set()]));
for (const p of points) for (const [k,n] of p.profile) {
  const value=p.e*8+p.u;
  const key=k*256+value;
  if (!pointHist.has(key)) pointHist.set(key,eq());
  term(pointHist.get(key),p.col,-n);
  allowed.get(k).add(value);
}
for (const {rt,st,y,cells} of fields) for (const {r,s,h,v,e} of cells.values()) {
  const k=kind(r,s), n=freq(rt,r)*freq(st,s);
  const rOther=rt.slice(), sOther=st.slice();
  rOther.splice(rOther.indexOf(r),1);
  sOther.splice(sOther.indexOf(s),1);
  const hMax=12-2*Math.max(...rOther), vMax=12-2*Math.max(...sOther);
  const mass=eq(0,[[y,-1]]), pointSum=eq(0,[[e,-1]]);
  const hUpper=row(0,false,[[h,1]]), vUpper=row(0,false,[[v,1]]);
  const hLower=row(0,false,[[h,-1]]), vLower=row(0,false,[[v,-1]]);
  for (const value of Array.from(allowed.get(k)).sort(cmp)) {
    const edges=Math.floor(value/8), red=value%8, l=edges-r-s+1;
    if (l<0 || l>hMax+vMax || red<Number(r===6)+Number(s===6)) continue;
    const z=variable();
    tags.push({z,y,r,s,edges,red,n});
    term(pointHist.get(k*256+value),z,n);
    for (const [index,c] of [[mass,1],[pointSum,edges],[hUpper,-Math.min(l,hMax)],
        [vUpper,-Math.min(l,vMax)],[hLower,Math.max(0,l-vMax)],[vLower,Math.max(0,l-hMax)]]) {
      term(index,z,c);
    }
  }
}
const R=variable(), t=variable();
for (const [index,c] of [[deficit,9],[gcount,-1],[direction,252],[crossing,252],[sphere,-99]]) term(index,t,c);
for (const [index,c] of [[redPoints,-3],[redGrids,-6],[redLoad,-42]]) term(index,R,c);
row(107-g,false,[[t,1]]);
row(-lo,false,[[R,-1]]);
for (const p of points) if (p.e>14) row(0,false,[[p.col,1]]);
const ties=row(0,false,[[R,-2]]);
const redAxes=new Map(), numRed=new Map();
for (const {rt,st,y} of fields) {
  const aa=freq(rt,6),bb=freq(st,6);
  redAxes.set(y,[aa,bb]);
  numRed.set(y,aa+bb);
  term(ties,y,3*(Number(aa===2)+Number(bb===2))+6*(Number(aa===3)+Number(bb===3)));
  if (aa*bb) row(0,false,[[y,1]]);
}
row(20,false,[[R,1]]);
const covered=row(0,false,[[R,-1]]), five=row();
for (const {rt,st,y} of fields) for (const ds of [rt,st]) {
  const aa=freq(ds,6);
  if (aa===2 || aa===3) {term(covered,y,aa);term(five,y,5*aa);}
  if (aa===1 && !ds.includes(4)) term(five,y,-1);
}
for (const d of [1,2,3,4]) {
  const k=row();
  for (const p of points) term(k,p.col,-freq(p.d,d));
  for (const {rt,st,y} of fields) {
    term(k,y,3*((rt.includes(6)?freq(rt,d):0)+(st.includes(6)?freq(st,d):0)));
  }
}
const loRow=row(lo*lo,false,[[R,2*lo+17]]), hiRow=row(-lo*20,false,[[R,-lo-20-17]]);
for (const cell of tags) {
  const v=numRed.get(cell.y)*cell.n*Number(cell.red>0);
  term(loRow,cell.z,-v);term(hiRow,cell.z,v);
}
for (const [y,j] of numRed) {
  const v=-4*Number(j===2)-12*Number(j===3);
  term(loRow,y,-v);term(hiRow,y,v);
}
if (lo===15) {
  const caps=new Map();
  const key=(e,u,d)=>(e*8+u)*8+d;
  for (const p of points) for (const d of [1,2,3,4]) {
    const index=key(p.e,p.u,d);
    if (!caps.has(index)) caps.set(index,row());
    term(caps.get(index),p.col,-freq(p.d,d));
  }
  for (const cell of tags) {
    const [a,b]=redAxes.get(cell.y);
    if ((a>0)===(b>0)) continue;
    const d=a?cell.r:cell.s;
    if (d!==6) term(caps.get(key(cell.edges,cell.red,d)),cell.z,cell.n);
  }
  const triples=fields.filter(f=>redAxes.get(f.y).includes(3));
  if (variant==='low') row(4,false,triples.map(f=>[f.y,1]));
  else {
    row(-5,false,triples.map(f=>[f.y,-1]));
    for (const p of points) {
      const small=p.d.filter(d=>d>=1&&d<=3).length;
      if (small<5-Number(p.u>0)) row(0,false,[[p.col,1]]);
    }
  }
}
assert.equal(nRows,cert.rows);
assert.equal(left.length,cert.columns);
assert.equal(cert.bound,3000);
const correction=left.reduce((s,c)=> s+(c<0n ? -c : 0n),0n);
assert.equal(correction,BigInt(cert.correction));
const score=right+3000n*correction;
assert.equal(score,BigInt(cert.upper));
assert(score<0n);
console.log(JSON.stringify({labeled_graphs:1<<21,point_types:points.length,grid_types:fields.length,
  rows:nRows,columns:left.length,nonzero_row_multipliers:weights.size,correction_sum:Number(correction),
  corrected_rhs:Number(score),variant,excluded_from:lo}));
