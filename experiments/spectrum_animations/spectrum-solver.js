// Real nonsymmetric eigenvalues for custom offline scans. The matrix is consumed.
// Return real roots and the upper member of each conjugate pair.
function eigenUpper(h) {
  const n=h.length, v=new Float64Array(n), roots=[];
  // Apply the same Householder reflection to rows and columns.
  function reflect(k,len,first,bottom,end){
    let norm=0;
    for(let i=0;i<len;i++) norm+=v[i]*v[i];
    if(norm===0)return;
    const s=Math.sqrt(norm)*(v[0]<0?-1:1);
    v[0]+=s;
    const beta=1/(s*v[0]);
    for(let j=first;j<=end;j++){
      let d=0;
      for(let i=0;i<len;i++) d+=v[i]*h[k+i][j];
      d*=beta;
      for(let i=0;i<len;i++) h[k+i][j]-=d*v[i];
    }
    for(let j=0;j<=bottom;j++){
      const row=h[j];
      let d=0;
      for(let i=0;i<len;i++) d+=v[i]*row[k+i];
      d*=beta;
      for(let i=0;i<len;i++) row[k+i]-=d*v[i];
    }
  }
  // Upper Hessenberg reduction.
  for(let k=1;k<n-1;k++){
    for(let i=k;i<n;i++) v[i-k]=h[i][k-1];
    reflect(k,n-k,k-1,n-1,n-1);
    for(let i=k+1;i<n;i++) h[i][k-1]=0;
  }
  let end=n-1, steps=0;
  while(end>=0){
    let start=end;
    while(start>0){
      const scale=Math.abs(h[start][start])+Math.abs(h[start-1][start-1]);
      if(Math.abs(h[start][start-1])<=Number.EPSILON*(scale||1)){
        h[start][start-1]=0;
        break;
      }
      start--;
    }
    const d=h[end][end];
    if(start===end){
      roots.push([d,0]); end--; steps=0; continue;
    }
    const a=h[end-1][end-1], bc=h[end][end-1]*h[end-1][end];
    if(start===end-1){
      const mid=(a+d)/2, disc=((a-d)/2)**2+bc;
      if(disc<0) roots.push([mid,Math.sqrt(-disc)]);
      else roots.push([mid+Math.sqrt(disc),0],[mid-Math.sqrt(disc),0]);
      end-=2; steps=0; continue;
    }
    // Francis double shift from the trailing 2x2 block.
    let trace=a+d, det=a*d-bc;
    if(++steps>200)throw Error('QR did not converge');
    if(steps%16===0){
      const shift=d+Math.abs(h[end][end-1]);
      trace=2*shift; det=shift*shift;
    }
    const x=h[start][start], y=h[start+1][start];
    v[0]=x*(x-trace)+det+y*h[start][start+1];
    v[1]=y*(x+h[start+1][start+1]-trace);
    v[2]=y*h[start+2][start+1];
    for(let k=start;k<end;k++){
      const len=Math.min(3,end-k+1);
      if(k>start)for(let i=0;i<len;i++) v[i]=h[k+i][k-1];
      reflect(k,len,Math.max(k-1,start),Math.min(k+len,end),end);
      if(k>start)for(let i=1;i<len;i++) h[k+i][k-1]=0;
    }
  }
  return roots;
}

function pairedSpectra(ne,alpha,mu,rowReference){
  const {noise,n}=spectrumGrid;
  const e=1/Math.sqrt(ne+(n-ne)*alpha), i=Math.sqrt(alpha)*e;
  const mi=-ne*mu/(n-ne);
  const raw=noise.map(row=>Float64Array.from(row,(z,j)=>z*(j<ne?e:i)));
  // The zero-row-sum spectrum is invariant to the balanced mean term.
  const balanced=rowReference || eigenUpper(raw.map(row=>{
    const offset=row.reduce((a,b)=>a+b,0)/n;
    return row.map(x=>x-offset);
  }));
  for(const row of raw)for(let j=0;j<n;j++) row[j]+=j<ne?mu:mi;
  return [eigenUpper(raw),balanced];
}
