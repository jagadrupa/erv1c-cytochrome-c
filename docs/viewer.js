'use strict';
const $=s=>document.querySelector(s), canvas=$('canvas'), ctx=canvas.getContext('2d');
const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0), mul=(a,s)=>a.map(v=>v*s);
const add=(a,b)=>a.map((v,i)=>v+b[i]), sub=(a,b)=>add(a,mul(b,-1));
const unit=a=>mul(a,1/Math.hypot(...a)), cross=([x,y,z],[i,j,k])=>[y*k-z*j,z*i-x*k,x*j-y*i];
const colors=['#097e79','#526f9f','#c75a36','#eba711','#a72761'];
let index=7,mode=0,zoom=1,rx=0,ry=0,spin=false,basis,center,extent,lines=[],width,height;
const normal=r=>unit(cross(r[1],r[2]));
const buttons=[...document.querySelectorAll('#modes button')];
const picks=poses.map((p,i)=>{
 const b=document.createElement('button');
 const tr=document.createElement('tr');
 b.className='pick';
 b.textContent=p.group+' '+p.form;
 tr.insertCell().appendChild(b);
 tr.insertCell().textContent=p.count;
 tr.insertCell().textContent=p.angles[0].toFixed(1)+'°';
 tr.onclick=()=>{index=i;select()};
 $('#list').appendChild(tr);
 return b;
});
function select(){
 const p=poses[index];
 const key=p.group+' '+p.form, row=docking[key];
 $('#detail').innerHTML=`
   <p>Structure &nbsp; ${p.file}</p>
   <h2>Final-round docking results</h2>
   <p>${key} &nbsp; · &nbsp; Cluster ${row.cluster}</p>
   <p>Reported gap &nbsp; ${row.distance_A} Å &nbsp; (${row.atoms.replace('_',' / ')})</p>
   <p>HADDOCK score &nbsp; ${row.haddock} ± ${row.reported_spread}</p>
   <p>Predicted ΔG &nbsp; ${row.predicted_dG_kcal_mol} kcal/mol</p>`.replace(/-([0-9])/g,'−$1');
 picks.forEach((b,i)=>{
   b.setAttribute('aria-pressed',i===index);
   b.closest('tr').toggleAttribute('data-current',i===index);
 });
 lines=p.traces.map(trace=>{
  const out=[];
  for(let i=0;i<trace.length-1;i++){
   const a=trace[Math.max(0,i-1)],b=trace[i],c=trace[i+1],d=trace[Math.min(trace.length-1,i+2)];
   for(let j=0;j<22;j++){
    const t=j/22;
    out.push(b.map((v,k)=>v+.5*t*((c[k]-a[k])+t*(2*a[k]-5*v+4*c[k]-d[k]+t*(3*(v-c[k])+d[k]-a[k])))));
   }
  }
  return out.concat([trace.at(-1)]);
 });
 reset();
}
function reset(){
 rx=ry=0;zoom=mode?1:1.26;toggle(false);
 const [f,other,h]=poses[index].rings, mid=mul(add(f[0],h[0]),.5);
 const mean=t=>mul(t.reduce(add),1/t.length);
 let x=unit(sub(mean(lines[2]),mean(lines[0].concat(lines[1])))), axis=unit(sub(mean(lines[1]),mean(lines[0])));
 let z=unit(cross(x,axis)),y=unit(cross(z,x));
 center=mean(lines.flat()); extent=Math.max(...lines.flat().map(v=>Math.hypot(...sub(v,center))))+2;
 if(mode){
   center=mid;extent=Math.hypot(...sub(f[0],h[0]))/2+6;
   z=mode===2?unit(cross(normal(f),normal(h))):unit(cross(sub(h[0],f[0]),normal(f)));
   y=mode===2?normal(f):unit(cross(z,sub(h[0],f[0])));
   x=unit(cross(y,z));if(dot(x,sub(h[0],f[0]))<0){x=mul(x,-1);y=mul(y,-1)}
 }
 basis=[x,y,z];buttons.forEach((b,i)=>b.setAttribute('aria-pressed',i===mode));draw();
}
// Rasterise depth-tested tubes so a chain can cross behind itself.
const rgb=colors.map(c=>[1,3,5].map(i=>parseInt(c.slice(i,i+2),16)));
let pixels,depth;
function drawChains(project,scale){
 const w=canvas.width,h=canvas.height,d=w/width;
 if(!pixels||pixels.width!==w||pixels.height!==h){
   pixels=ctx.createImageData(w,h);depth=new Float32Array(w*h);
 }
 const data=pixels.data;data.fill(0);depth.fill(-Infinity);
 const r=scale*d*1.04,rr=r*r;
 lines.forEach((line,i)=>{
   const color=rgb[i];
   for(const v of line){
     const [a,b,z]=project(v),x=a*d,y=b*d;
     if(x < -r||x>w+r||y< -r||y>h+r)continue;
     for(let j=Math.max(0,Math.ceil(y-r));j<=Math.min(h-1,y+r);j++){
       const dy=j-y,span=Math.sqrt(rr-dy*dy);
       for(let k=Math.max(0,Math.ceil(x-span));k<=Math.min(w-1,x+span);k++){
         const dx=k-x, dz=Math.sqrt(Math.max(0,rr-dy*dy-dx*dx)), n=j*w+k,
               top=z*scale*d+dz;
         if(top<=depth[n])continue;
         depth[n]=top;
         const light=Math.max(0,(-.38*dx-.55*dy+.745*dz)/r),
               value=.53+.66*light,shine=72*light**10;
         for(let m=0;m<3;m++)data[4*n+m]=color[m]*value+shine;
         data[4*n+3]=mode?46:255;
       }
     }
   }
 });
 ctx.putImageData(pixels,0,0);
}
function draw(){
 if(!basis||!width)return;
 const scale=Math.min(width*.47,height*.45)/extent*zoom, C=Math.cos(rx),S=Math.sin(rx),c=Math.cos(ry),s=Math.sin(ry);
 function project(v){
   const b=sub(v,center),[x,y,z]=basis.map(a=>dot(a,b)),t=z*c-x*s;
   return [width/2+(x*c+z*s)*scale,height*.48-(y*C-t*S)*scale,y*S+t*C];
 }
 ctx.clearRect(0,0,width,height);
 const queue=[];
 if(mode!==2)drawChains(project,scale);
 const rings=poses[index].rings;
 for(const i of [0,2]){
   const [o,u,v]=rings[i],points=[];
   for(let j=0;j<60;j++){
     const a=j*Math.PI/30;
     points.push(project(add(o,add(mul(u,4*Math.cos(a)),mul(v,4*Math.sin(a))))));
   }
   queue.push({points,z:mode?100:project(o)[2],i:i?4:3});
 }
 queue.sort((a,b)=>a.z-b.z);

 for(const q of queue){
   if(q.points){
     ctx.globalAlpha=1;ctx.beginPath();q.points.forEach(([x,y])=>ctx.lineTo(x,y));ctx.closePath();
     ctx.fillStyle=colors[q.i]+'99';ctx.fill();ctx.strokeStyle=colors[q.i];ctx.lineWidth=mode?3:2;ctx.stroke();
   }
 }
 ctx.globalAlpha=1;
 if(mode){
   const a=project(rings[0][0]),b=project(rings[2][0]);
   ctx.strokeStyle='#456275';ctx.lineWidth=1;ctx.setLineDash([4,5]);ctx.beginPath();ctx.moveTo(...a.slice(0,2));ctx.lineTo(...b.slice(0,2));ctx.stroke();ctx.setLineDash([]);
   [a,b].forEach(([x,y],i)=>{
     ctx.fillStyle=i?'#912151':'#815100';ctx.font='bold 16px "Times New Roman",serif';ctx.textAlign='center';ctx.fillText(i?'Haem':'FAD',x,y+scale*4+22);
   });
 }
}
function resize(){
 const d=Math.min(2,window.devicePixelRatio||1);width=canvas.clientWidth;height=canvas.clientHeight;
 canvas.width=width*d;canvas.height=height*d;ctx.setTransform(d,0,0,d,0,0);draw();
}
function magnify(f){zoom=Math.min(4,Math.max(.5,zoom*f));draw()}
function toggle(value){if(value&&!spin)requestAnimationFrame(animate);spin=value;$('#spin').setAttribute('aria-pressed',spin);$('#spin').textContent=spin?'Pause':'Spin'}
let last=0;
function animate(t){if(spin){ry+=Math.min(50,t-last)*.0004;draw();last=t;requestAnimationFrame(animate)}}
let drag;
canvas.onpointerdown=e=>{canvas.setPointerCapture(e.pointerId);toggle(false);drag=[e.clientX,e.clientY]};
canvas.onpointermove=e=>{if(!drag)return;ry+=(e.clientX-drag[0])*.009;rx+=(e.clientY-drag[1])*.009;drag=[e.clientX,e.clientY];draw()};
canvas.onlostpointercapture=canvas.onpointercancel=()=>drag=null;
canvas.onwheel=e=>{e.preventDefault();magnify(Math.exp(-.001*e.deltaY))};
canvas.onkeydown=e=>{
 const k=e.key;if(k==='+'||k==='=')magnify(1.2);else if(k==='-')magnify(1/1.2);else if(k==='Home')reset();
 else if(k.startsWith('Arrow')){rx+=k==='ArrowDown'?.15:k==='ArrowUp'?-.15:0;ry+=k==='ArrowRight'?.15:k==='ArrowLeft'?-.15:0;draw()}else return;
 e.preventDefault();
};
buttons.forEach((b,i)=>b.onclick=()=>{mode=i;reset()});
$('#reset').onclick=reset;$('#plus').onclick=()=>magnify(1.25);$('#minus').onclick=()=>magnify(.8);
$('#spin').onclick=()=>toggle(!spin);
new ResizeObserver(resize).observe($('#view'));select();resize();
