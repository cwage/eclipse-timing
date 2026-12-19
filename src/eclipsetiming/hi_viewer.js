"use strict";
const archive = /*DATA*/null;
const el = id => document.getElementById(id);
const num = (x,digits=0) => x.toLocaleString("en-US",{minimumFractionDigits:digits,maximumFractionDigits:digits});
const gold="#ffb763", soft="#adc0cd", grid="#304757";
const dark="#091721", ink="#f0f5f6", aqua="#69d2b6", blue="#95b5ff";
const presets = [
    [0,0,"5 Jul 2017 · Kepler","Kepler caught the largest rise in this run. Each point averages almost half an hour, so a shorter, higher peak could be hidden inside it."],
    [3,0,"21 Nov 2023 · TESS","One exposure ten minutes after the marked point has a flag. The rise is visible on both sides. Using a local trend at the marked point gives +1.60%."],
    [0,1,"8 Jun 2017 · Kepler","The other positive Kepler screen result. The rise is much smaller and comes ahead of a deep eclipse."],
    [0,2,"4 Jun 2017 · Kepler","A brief rise followed by a larger downward change. This was selected by looking for sudden dimming."],
    [0,3,"30 Jul 2017 · Kepler","The steep decline follows a short rise. This selection came from the search for sudden dimming."],
    [0,4,"19 Aug 2017 · Kepler","Ambiguous. One brighter point interrupts a downward trend near the end of the campaign. One adjacent orbit is missing."],
    [1,0,"18 Nov 2021 · TESS","A short rise on a falling part of the light curve. The local estimate is +1.08%. The following orbit has a gap."],
    [2,0,"19 Dec 2021 · TESS","A short rise with a local estimate of +1.31%. The previous orbit has a gap."],
    [3,1,"29 Nov 2023 · TESS","A narrow rise on top of a slower one. The local estimate is +1.28%. It was selected by the subsequent decline."]
];
const data=archive.streams;
const L=el("curve"), W=el("all"), scene=el("scene");
let s, index=0, visit=-1, center=0, outlined=true, decoded, mask;
let crop, wide, picked=-1, hovered=null;
const dayStamp = m => new Date(m).toISOString().slice(0,10);
function label(id,t){el(id).textContent=t;}
function nearest(values,v){
    let a=0,b=values.length-1;
    while (b-a>1) {
        const m=(a+b)>>1;
        if (values[m]<v) a=m; else b=m;
    }
    return Math.abs(values[a]-v)<=Math.abs(values[b]-v)?a:b;
}
function showVisit(j) {
    if (visit===j) return;
    visit=j;
    s=data[j];
    const raw=atob(s.pixels);
    const bytes=new Uint8Array(raw.length);
    for(let k=0;k<raw.length;k++) bytes[k]=raw.charCodeAt(k);
    decoded=new Float32Array(bytes.buffer);
    if(decoded.length!==s.t.length*169) throw Error("Missing exposure data");
    mask=new Set(s.mask);
    el("visit").value=String(j);
    el("frame").max=String(s.t.length-1);
    label("visitName",s.id?s.summary:"Kepler · K2 C14");
    el("span").options[0].textContent=(s.id===72?3:s.id?5:10)+" hours";
    label("start",dayStamp(s.utc[0]));
    label("end",dayStamp(s.utc.at(-1)));
    label("total",num(s.t.length)+" exposures  ·  "+s.eclipses.length+" deep eclipses");
    el("flagKey").style.display=s.id?"flex":"none";
    label("duration", (s.id?s.spacing+" seconds":"29.4 minutes")+" per exposure  ·  "+ (s.id?"21″":"4″")+" per pixel");
    hovered=null;
}
function plotBase(node) {
    const width=node.clientWidth,height=node.clientHeight;
    const scale=Math.min(3,window.devicePixelRatio || 1);
    node.width=Math.round(width*scale);
    node.height=Math.round(height*scale);
    const ctx=node.getContext("2d");
    ctx.setTransform(scale,0,0,scale,0,0);
    ctx.font="11px system-ui";
    return {ctx,width,height};
}
function mark(ctx,x,y,r,col) {
    ctx.fillStyle=col;
    ctx.beginPath();ctx.arc(x,y,r,0,2*Math.PI);ctx.fill();
}
function tickStep(range,count){
    const trial=range/count;
    const base=10**Math.floor(Math.log10(trial));
    return [1,2,2.5,5,10].map(c=>base*c).find(v=>v>=trial) || base*10;
}
function ticks(a,b,n,fn) {
    const step=tickStep(b-a,n);
    for(let k=Math.ceil(a/step);k<=Math.floor(b/step+1e-9);k++) fn(k*step,step);
}
function curve() {
    const {ctx,width:w,height:h}=plotBase(L);
    const span=el("span").value;
    const hours=span==="short"?(s.id===72?3:s.id?5:10):Number(span);
    const range=hours/24;
    const first=s.t[0], last=s.t.at(-1);
    const start=Math.max(first,Math.min(last-range,center-range*.42)), end=start+range;
    const from=nearest(s.t,start), to=nearest(s.t,end);
    let low=Infinity, high=-Infinity;
    for(const vals of [s.before,s.after,s.flux]) for(let i=from;i<=to;i++) {
        if(vals[i]===null) continue;
        low=Math.min(low,vals[i]);high=Math.max(high,vals[i]);
    }
    let margin=Math.max(.0025*s.flux[index],(high-low)*.12);
    low-=margin;high+=margin;
    const left=w>400?53:44,right=w-8,top=9,bottom=h-46;
    const X=t=>left+(right-left)*(t-start)/range;
    const Y=y=>top+(bottom-top)*(high-y)/(high-low);
    crop={start,end,left,right,from,to};
    ctx.fillStyle=soft;
    ctx.textAlign="right";
    ctx.textBaseline="middle";
    ticks(low/1000,high/1000,5,(x,step)=>{
        const yy=Y(x*1000);
        ctx.strokeStyle=grid;ctx.lineWidth=.65;
        ctx.beginPath();ctx.moveTo(left,yy);ctx.lineTo(right,yy);ctx.stroke();
        ctx.fillText(String(+x.toFixed(Math.min(4,Math.max(0,-Math.floor(Math.log10(step))+1)))),left-7,yy);
    });
    const factor=hours<=5?1440:24;
    const anchor=(start-center)*factor;
    ctx.textAlign="center";
    ticks(anchor,anchor+range*factor,w<430?5:9,x=>{
        const xx=X(center+x/factor);
        if(xx<w-11) ctx.fillText(String(+x.toFixed(1)),xx,bottom+15);
    });
    let zero=new Date(Math.round(s.utc[nearest(s.t,center)]/1000)*1000).toISOString().slice(w<450?5:0,19).replace("T"," ");
    ctx.fillText((factor===24?"Hours":"Minutes")+" from "+zero+" UTC",(left+right)/2,h-8);
    ctx.save();
    ctx.beginPath();ctx.rect(left-4,top-5,right-left+8,bottom-top+10);ctx.clip();
    function connect(series,color,pattern){
        ctx.beginPath();ctx.strokeStyle=color;ctx.setLineDash(pattern);
        ctx.lineWidth=1.35;
        let on=false;
        for(let i=from;i<=to;i++){
            if(series[i]===null){on=false;continue;}
            if(i>0 && s.utc[i]-s.utc[i-1]>s.spacing*1500) on=false;
            const x=X(s.t[i]),y=Y(series[i]);
            if(on) ctx.lineTo(x,y);else ctx.moveTo(x,y);
            on=true;
        }
        ctx.stroke();ctx.setLineDash([]);
    }
    connect(s.before,aqua,[]);
    connect(s.after,blue,[5,3]);
    const selected=X(s.t[index]);
    ctx.fillStyle="#ffb76388";ctx.fillRect(selected-.6,top,1.2,bottom-top);
    const size=to-from>350?1.5:to-from>70?2:3;
    for(let i=from;i<=to;i++){
        const x=X(s.t[i]),y=Y(s.flux[i]);
        if (s.quality[i]){
            ctx.fillStyle=dark;ctx.fillRect(x-4,y-4,8,8);ctx.strokeStyle=soft;ctx.strokeRect(x-4,y-4,8,8);
        }else mark(ctx,x,y,size,ink);
    }
    mark(ctx,selected,Y(s.flux[index]),6.8,dark);
    mark(ctx,selected,Y(s.flux[index]),5.1,gold);
    ctx.restore();
}
function overview() {
    const {ctx,width:w,height:h}=plotBase(W);
    const start=s.t[0],end=s.t.at(-1);
    const low=Math.min(...s.flux),high=Math.max(...s.flux);
    const X=t=>3+(w-6)*(t-start)/(end-start);
    const Y=f=>7+(h-14)*(high-f)/(high-low);
    wide={start,end,left:3,right:w-3};
    ctx.fillStyle="#ffb76323";ctx.fillRect(X(crop.start),2,X(crop.end)-X(crop.start),h-4);
    for(let i=0;i<s.t.length;i++) mark(ctx,X(s.t[i]),Y(s.flux[i]),.93,"#bed2de9e");
    ctx.fillStyle=gold;ctx.fillRect(X(s.t[index])-.65,3,1.3,h-6);
    mark(ctx,X(s.t[index]),Y(s.flux[index]),3.4,gold);
}
function tone(value) {
    const ramp=[[8,21,33],[22,52,73],[29,92,113],[54,149,158],[144,210,186],[255,241,201]];
    const scale=.003*s.peak;
    const z=Math.max(0,Math.min(1,Math.asinh(value/scale)/Math.asinh(s.peak/scale)))*5;
    const a=Math.min(4,Math.floor(z));
    return "rgb("+ramp[a].map((c,k)=>Math.round(c+(ramp[a+1][k]-c)*(z-a))).join(",")+")";
}
function pixelText() {
    if(hovered===null) {label("pixel","Point at a pixel to inspect its light.");return;}
    const x=hovered%13,y=Math.floor(hovered/13);
    const v=decoded[index*169+hovered];
    label("pixel","("+x+", "+y+")   "+(Number.isFinite(v)?num(v,1)+" e⁻/s"+(mask.has(hovered)?" · counted":" · outside"):"no data"));
}
function picture() {
    const ctx=scene.getContext("2d"), step=scene.width/13;
    for(let i=0;i<169;i++){
        const x=step*(i%13),y=step*(12-Math.floor(i/13));
        const v=decoded[index*169+i];
        ctx.fillStyle=Number.isFinite(v)?tone(v):"#07111d";
        ctx.fillRect(x,y,step,step);
        if(!Number.isFinite(v)){
            ctx.lineWidth=1.6;ctx.strokeStyle=grid;ctx.beginPath();
            ctx.moveTo(x,y+step);ctx.lineTo(x+step,y);ctx.stroke();
        }
    }
    if(outlined){
        ctx.beginPath();
        for(const i of mask) {
            const x=step*(i%13),y=step*(12-Math.floor(i/13));
            if(i%13===0||!mask.has(i-1)){ctx.moveTo(x,y);ctx.lineTo(x,y+step);}
            if(i%13===12||!mask.has(i+1)){ctx.moveTo(x+step,y);ctx.lineTo(x+step,y+step);}
            if(!mask.has(i+13)){ctx.moveTo(x,y);ctx.lineTo(x+step,y);}
            if(!mask.has(i-13)){ctx.moveTo(x,y+step);ctx.lineTo(x+step,y+step);}
        }
        ctx.lineWidth=5;ctx.strokeStyle="#0d1822";ctx.stroke();
        ctx.lineWidth=2.8;ctx.strokeStyle=aqua;ctx.stroke();
    }
    if(hovered!==null){
        ctx.strokeStyle=gold;ctx.lineWidth=3;ctx.strokeRect((hovered%13)*step+1.5,(12-Math.floor(hovered/13))*step+1.5,step-3,step-3);
    }
    pixelText();
}
function details(){
    const a=s.before[index],b=s.after[index],value=s.flux[index];
    const mean=a===null||b===null?null:(a+b)/2;
    label("light",num(value));
    label("usual",mean?num(mean):"—");
    const d=mean?100*(value/mean-1):null;
    label("change",d===null?"—":(d>0?"+":d<0?"−":"")+num(Math.abs(d),2)+"%");
    let gap=mean?"Earlier "+num(a)+"  ·  Later "+num(b)+" e⁻/s":"Missing data in "+(a===null&&b===null?"both orbits.":a===null?"the earlier orbit.":"the later orbit.");
    if(index>0 && s.utc[index]-s.utc[index-1]>s.spacing*1500) gap+="  Gap of "+num((s.utc[index]-s.utc[index-1])/60000,1)+" min since the previous point.";
    label("gap",gap);
    const utc=new Date(Math.round(s.utc[index]/1000)*1000).toISOString();
    label("when",utc.slice(0,19).replace("T"," ")+" UTC");
    label("btjd","BJD "+(2457000+s.t[index]).toFixed(7)+" TDB");
    label("measurement","Exposure "+num(index+1)+" of "+num(s.t.length)+"  ·  Cadence "+s.numbers[index]);
    label("warning",s.quality[index]?"SPOC flag "+s.quality[index]+(s.quality[index]===512?"  ·  Impulsive outlier":""):"");
    el("frame").value=String(index);
    el("frame").setAttribute("aria-valuetext",el("when").textContent);
    el("prev").disabled=index<=s.eclipses[0];el("next").disabled=index>=s.eclipses.at(-1);
    el("back").disabled=index===0;el("forward").disabled=index===s.t.length-1;
    const focus=presets.findIndex(([v,k])=>v===visit && index===s.indices[k]);
    el("july").setAttribute("aria-pressed",String(focus===0));
    el("november").setAttribute("aria-pressed",String(focus===1));
    el("events").value=String(focus);
    if(focus>=0)picked=focus;
    else if(picked>=0 && (presets[picked][0]!==visit || Math.abs(s.t[index]-s.t[s.indices[presets[picked][1]]])>.20))picked=-1;
    label("note",picked>=0?presets[picked][2]+". "+presets[picked][3]:
        "The deep dips repeat once per orbit. The slower changes outside eclipse vary from week to week. Missing measurements leave gaps.");
    L.setAttribute("aria-label","Light curve. "+el("when").textContent+". "+el("light").textContent+" electrons per second. Use the arrow keys to move one exposure.");
}
function redraw(){
    curve();overview();picture();details();
}
function move(i,reset=false) {
    index=Math.min(s.t.length-1,Math.max(0,i));
    if(reset || !crop || s.t[index]<crop.start || s.t[index]>crop.end) center=s.t[index];
    redraw();
}
function jump(n){
    const [v,k]=presets[n];showVisit(v);el("span").value="short";
    move(s.indices[k],true);
}
function navigate(node,scope,e){
    const px=e.clientX-node.getBoundingClientRect().left;
    const t=scope.start+Math.max(0,Math.min(1,(px-scope.left)/(scope.right-scope.left)))*(scope.end-scope.start);
    move(nearest(s.t,t),node===W);
}
function hover(e){
    const box=scene.getBoundingClientRect();
    const x=Math.min(12,Math.max(0,Math.floor((e.clientX-box.left)*13/box.width)));
    const y=12-Math.min(12,Math.max(0,Math.floor((e.clientY-box.top)*13/box.height)));
    hovered=y*13+x;picture();
}
data.forEach((z,i)=>el("visit").add(new Option(z.summary,String(i))));
el("events").add(new Option("Other candidates and featured dates","-1"));
el("events").options[0].disabled=true;
presets.forEach((p,i)=>el("events").add(new Option((i<2?"Featured":"Other")+"  ·  "+p[2],String(i))));
el("events").onchange=e=>jump(Number(e.target.value));
el("july").onclick=()=>jump(0);el("november").onclick=()=>jump(1);
el("visit").onchange=e=>{showVisit(Number(e.target.value));move(s.indices[0],true);};
el("span").onchange=()=>move(index,true);
el("back").onclick=()=>move(index-1);el("forward").onclick=()=>move(index+1);
el("frame").oninput=e=>move(Number(e.target.value));
el("prev").onclick=()=>move(s.eclipses.filter(i=>i<index).at(-1),true);
el("next").onclick=()=>move(s.eclipses.find(i=>i>index),true);
el("outline").onclick=()=>{outlined=!outlined;el("outline").setAttribute("aria-pressed",String(outlined));picture();};
L.onclick=e=>navigate(L,crop,e);W.onclick=e=>navigate(W,wide,e);
L.onkeydown=e=>{
    if(e.key==="ArrowLeft"||e.key==="ArrowRight"){e.preventDefault();move(index+(e.key==="ArrowLeft"?-1:1));}
};
scene.onpointermove=hover;scene.onclick=hover;scene.onpointerleave=()=>{hovered=null;picture();};
window.addEventListener("resize",redraw);
jump(0);
