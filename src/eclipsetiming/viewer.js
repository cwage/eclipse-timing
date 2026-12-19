// Everything is in this file. No server, cookies, file permissions or network are needed.
(() => {
  "use strict";
  /** @typedef {{cycle:number,t:number[],f:number[],counts:number[],zero:number,measured:number,shifts:Record<string,number>,frames:string,quiet:string,outside:number}} Eclipse */
  /** @typedef {{tic:number,sector:number,period:number,peak:number,mask:number[],eclipses:Eclipse[],errors:Record<string,number>}} Visit */
  const get = (id) => {
    const node = document.getElementById(id);
    if (!node) throw Error("Missing control " + id);
    return node;
  };
  const menu = (id) => /** @type {HTMLSelectElement} */ (get(id));
  const slider = /** @type {HTMLInputElement} */ (get("frame"));
  const mask = /** @type {HTMLInputElement} */ (get("mask"));
  const image = /** @type {HTMLCanvasElement} */ (get("picture"));
  const plot = /** @type {SVGSVGElement} */ (document.querySelector("#curve"));
  const frame = image.getContext("2d");
  if (!(plot instanceof SVGSVGElement) || !frame) throw Error("Graphics unavailable");
  /** @type {Visit[]} */
  const archive = JSON.parse(get("observations").textContent);
  get("observations").remove();
  const stars = [...new Set(archive.map(v => v.tic))];
  const models = {outer:"Two spectra", one:"One spectrum", free:"Early TESS fit", unflagged:"Without 3 outliers"};
  let visit = archive.find(v => v.sector === 73);
  let event = visit.eclipses[0];
  let times = [], pixels = new Float32Array(), quiet = new Float32Array();
  let index = 0, zoom = false, xAt = [], yAt = [], xMin = -100, xMax = 100;
  const set = (id, value) => {get(id).textContent = value;};
  const disable = (id, value) => {/** @type {HTMLButtonElement} */ (get(id)).disabled = value;};
  const model = () => menu("model").value;
  const rounded = n => Math.round(Math.abs(n));
  function duration(s) {
    const n = rounded(s);
    if (!n) return "0 s";
    return (n >= 60 ? Math.floor(n / 60) + "m " : "") + n % 60 + "s";
  }
  const signed = s => (rounded(s) ? (s < 0 ? "−" : "+") : "") + duration(s);
  const human = s => !rounded(s) ? "within a second" : duration(s) + (s < 0 ? " early" : " late");
  function date(t) {
    return new Date(Math.round((t + 2457000 - 2440587.5) * 86400000)).toISOString();
  }
  function decode(s) {
    const bytes = Uint8Array.from(atob(s), c => c.charCodeAt(0));
    const raw = new DataView(bytes.buffer);
    const f = new Float32Array(bytes.length / 4);
    for (let i = 0; i < f.length; ++i) f[i] = raw.getFloat32(i * 4, true);
    return f;
  }
  const options = (id, items) => {
    menu(id).replaceChildren(...items.map(([k,v]) => new Option(v,String(k))));
  };
  const rgb = v => "rgb(" + v.map(Math.round).join(",") + ")";
  const actual = [[4,10,22],[18,42,71],[40,84,126],[100,163,188],[185,218,222],[255,251,226]];
  const change = [[108,196,250],[35,88,138],[7,17,30],[184,96,34],[255,227,136]];
  function color(palette,x) {
    const u = Math.min(1,Math.max(0,x)) * (palette.length - 1);
    const k = Math.min(palette.length-2,Math.floor(u));
    return palette[k].map((v,j) => v + (palette[k+1][j]-v)*(u-k));
  }
  const diff = () => menu("mode").value === "loss";
  const counts = i => pixels[index*169+i];
  const amount = i => diff() ? quiet[i]-counts(i) : counts(i);
  function paint() {
    const a = diff(), peak = visit.peak, max = a ? 0.05*peak : peak;
    const palette = a ? change : actual;
    const buf = frame.createImageData(13,13);
    for (let i=0; i<169; i++) {
      const j = 4*((12-Math.floor(i/13))*13 + i%13);
      const v = amount(i);
      if (!Number.isFinite(v)) continue;
      const ratio = a ? 0.5*(1+v/max) : Math.asinh(v/8)/Math.asinh(max/8);
      buf.data.set([...color(palette,ratio),255],j);
    }
    frame.putImageData(buf,0,0);
    get("scale").style.background="linear-gradient(to right,"+palette.map(rgb).join(",")+")";
    set("low",a?"−"+Math.round(max)+" brighter":"0");
    set("high",a?"+"+Math.round(max)+" fainter":Math.round(max)+" electrons/s");
    set("number",(index+1)+" / "+event.t.length);
    set("pixel",a?"Change in electrons/s per pixel":"Move over a pixel for its brightness");
    image.setAttribute("aria-label", (a?"Loss relative to nearby exposures":"Sky-subtracted light")+
      ", exposure "+(index+1)+" of "+event.t.length+", TIC "+visit.tic);
    set("imageHelp",a ? "Gold means less light than in the median of "+event.outside+
      " nearby exposures away from eclipse. Blue means more. Pointing changes can also leave a pattern." :
      "One sky-subtracted exposure. The outline marks the pixels used for the graph. Brightness uses the same stretch throughout this visit.");
  }
  function outline() {
    const inside = (x,y) => x>=0 && x<13 && y>=0 && y<13 && visit.mask.includes(x+(12-y)*13);
    let path = "";
    for (let x=0;x<13;++x) for (let y=0;y<13;++y) if (inside(x,y)) {
      if (!inside(x-1,y)) path+="M"+x+" "+y+"v1";
      if (!inside(x+1,y)) path+="M"+(x+1)+" "+y+"v1";
      if (!inside(x,y-1)) path+="M"+x+" "+y+"h1";
      if (!inside(x,y+1)) path+="M"+x+" "+(y+1)+"h1";
    }
    get("boundary").innerHTML=mask.checked ?
      '<path d="'+path+'" fill="none" stroke="#0c1e2a" stroke-width=".13"/>'+
      '<path d="'+path+'" fill="none" stroke="#8ffff0" stroke-width=".065"/>' : "";
  }
  function text(x,y,value,align="middle") {
    return '<text x="'+x+'" y="'+y+'" text-anchor="'+align+'">'+value+'</text>';
  }
  function line(x1,y1,x2,y2,extra) {
    return '<line x1="'+x1+'" x2="'+x2+'" y1="'+y1+'" y2="'+y2+'" '+extra+'/>';
  }
  function draw() {
    const w=Math.max(220,Math.floor(plot.getBoundingClientRect().width));
    const h=Math.round(Math.min(352,Math.max(260,w*0.50)));
    plot.setAttribute("viewBox","0 0 "+w+" "+h);
    plot.style.height=h+"px";
    const l=w<390?38:46, r=w-10, top=29,b=h-52;
    const prediction = event.shifts[model()]/60;
    const measured = event.measured/60;
    const limit = Math.max(Math.abs(prediction),Math.abs(measured));
    const step = zoom ? (w<410?15:10) : (w<410?60:30);
    const span=zoom?Math.ceil((limit+18)/step)*step:
        Math.ceil(Math.max(...times.map(Math.abs),limit)/15)*15;
    xMin=-span; xMax=span;
    const ys=event.f.filter((n,i) => Math.abs(times[i])<=span);
    const hi=Math.max(101,Math.ceil(Math.max(...ys)+0.12));
    const lo=Math.min(97,Math.floor(Math.min(...ys)-0.12));
    const x = m => l + (r-l)*(m+span)/(2*span);
    const y = f => b - (b-top)*(f-lo)/(hi-lo);
    xAt=times.map(x); yAt=event.f.map(y);
    let html=text(l,15,"Light (% of visit median)","start");
    for (let f=lo;f<=hi;f+=Math.max(1,Math.ceil((hi-lo)/7))) {
      html+=text(l-8,y(f)+4,f,"end")+line(l,y(f),r,y(f),'class="tick"');
    }
    for (let m=-Math.floor(span/step)*step;m<=span;m+=step) {
      if (x(m)>r-6 && m>0) continue;
      html+=text(x(m),b+18,m>0?"+"+m:String(m))+line(x(m),b,x(m),b+4,'stroke="#778fa0"');
    }
    html+=text((l+r)/2,h-6,w<450?"Minutes from constant period":"Minutes from the constant-period prediction");
    html+=line(x(0),top,x(0),b,'stroke="#f6bd76" stroke-width="2" stroke-dasharray="6 5"');
    html+=line(x(prediction),top,x(prediction),b,'stroke="#64e1c6" stroke-width="2.5"');
    html+=line(x(measured),top,x(measured),b,'stroke="white" stroke-width="1.7" stroke-dasharray="2 4"');
    for (let i=0;i<times.length;i++) if (Math.abs(times[i])<=span) {
      html+='<circle cx="'+xAt[i]+'" cy="'+yAt[i]+'" r="'+(w<500&&!zoom?1.75:2.45)+'" fill="#d9e9f3"/>';
    }
    plot.innerHTML=html+'<circle id="picked" r="6" fill="#071521" stroke="#ffffff" stroke-width="2.6"/>';
    markPoint();
  }
  function markPoint() {
    const c=get("picked");
    c.setAttribute("cx",xAt[index]); c.setAttribute("cy",yAt[index]);
    c.style.display=times[index]<xMin||times[index]>xMax?"none":"";
    set("readout",date(event.t[index]).slice(0,19).replace("T"," ")+" TDB");
    set("btjd","BTJD "+event.t[index].toFixed(6));
    const dt = times[index]*60-event.measured;
    set("relative",rounded(dt)?duration(dt)+(dt<0?" before":" after")+" the fitted centre.":"Within a second of the fitted centre.");
    set("light",event.f[index].toFixed(3)+"%  ·  "+event.counts[index].toFixed(1)+" e⁻/s");
    disable("back",index===0); disable("forward",index===times.length-1);
    slider.setAttribute("aria-valuetext",get("readout").textContent+", "+get("light").textContent);
  }
  function resize(value) {
    zoom=value;
    get("zoom").setAttribute("aria-pressed",String(zoom));
    set("zoom",zoom?"Show whole dip":"Zoom in");
    draw();
  }
  function move(k) {
    index=Math.min(Math.max(0,k),event.t.length-1);
    slider.value=String(index);
    if (times[index]<xMin||times[index]>xMax) resize(false);
    markPoint();
    paint();
  }
  function update() {
    const value=event.shifts[model()];
    const error=event.measured-value;
    const n=visit.eclipses.length;
    set("prediction",signed(value));set("measured",signed(event.measured));set("modelName",models[model()]);
    set("status","This eclipse arrived "+human(event.measured)+" relative to a constant period. The selected model missed its centre by "+duration(error)+".");
    set("visitTitle","All "+n+" eclipses in sector "+visit.sector);
    set("visitText","Median observed time minus prediction was "+signed(visit.errors.constant)+
      " for a constant period and "+signed(visit.errors[model()])+" for the selected model. A positive time means the eclipse arrived late.");
    set("caveat",visit.tic===289095474 ?
      "Three unusually broad spectra matter. Omit them and the predicted shift changes direction. Try “Without 3 outliers”." :
      "A separate 2012 spectrum favours a single moving pattern of lines. Individual stars are still unresolved here.");
    draw();
    if (zoom && (times[index]<xMin || times[index]>xMax)) resize(false);
  }
  function nearest(minute) {
    return times.reduce((winner,t,i)=> Math.abs(t-minute)<Math.abs(times[winner]-minute)?i:winner,0);
  }
  function changeEvent(k) {
    menu("event").value=String(k);
    event=visit.eclipses[k];
    times=event.t.map(t=>(t-event.zero)*1440);
    pixels=decode(event.frames); quiet=decode(event.quiet);
    if (pixels.length!==169*times.length) throw Error("Missing data");
    slider.max=String(times.length-1);
    disable("prev",!k);disable("next",k===visit.eclipses.length-1);
    index=nearest(event.measured/60);
    update(); outline(); move(index);
  }
  function changeVisit(sec) {
    menu("visit").value=String(sec);
    visit=archive.find(v=>v.sector===sec);
    options("event",visit.eclipses.map((e,i)=>[i,(i+1)+" of "+visit.eclipses.length+" · "+date(e.zero+e.measured/86400).slice(0,10)]));
    changeEvent(Math.floor(visit.eclipses.length/2));
  }
  function changeStar(tic) {
    menu("star").value=String(tic);
    const choices=archive.filter(v=>v.tic===tic);
    options("visit",choices.map(v=>[v.sector,"S"+v.sector+" · "+date(v.eclipses[0].zero).slice(0,7)]));
    const old=model();
    options("model",Object.entries(models).filter(([k])=>k in choices[0].errors));
    menu("model").value=old in choices[0].errors?old:"outer";
    changeVisit(tic===289095474?73:100);
  }
  image.addEventListener("pointermove",e=>{
    const rect=image.getBoundingClientRect();
    const x=Math.floor((e.clientX-rect.left)*13/rect.width);
    const y=12-Math.floor((e.clientY-rect.top)*13/rect.height);
    const i=13*y+x;
    if(x>=0&&x<13&&y>=0&&y<13) set("pixel","("+x+", "+y+")   "+amount(i).toFixed(2)+" e⁻/s"+(visit.mask.includes(i)?"  · counted":""));
  });
  image.addEventListener("pointerleave",paint);
  function point(e) {
    const xx=e.clientX-plot.getBoundingClientRect().left;
    let best=Infinity,k=index;
    for(let j=0;j<xAt.length;j++) {
      if (times[j]<xMin||times[j]>xMax) continue;
      const dist=Math.abs(xAt[j]-xx);
      if(dist<best){best=dist;k=j;}
    }
    move(k);
  }
  plot.addEventListener("pointerdown",point);
  plot.addEventListener("pointermove",e=>{if(e.buttons===1) point(e);});
  menu("star").onchange=()=>changeStar(+menu("star").value);
  menu("visit").onchange=()=>changeVisit(+menu("visit").value);
  menu("event").onchange=()=>changeEvent(+menu("event").value);
  menu("model").onchange=update;
  menu("mode").onchange=paint;
  mask.onchange=outline;
  get("prev").onclick=()=>changeEvent(+menu("event").value-1);
  get("next").onclick=()=>changeEvent(+menu("event").value+1);
  get("back").onclick=()=>move(index-1);get("forward").onclick=()=>move(index+1);
  slider.oninput=()=>move(+slider.value);
  get("zoom").onclick=()=>{
    resize(!zoom);
    if (zoom && (times[index]<xMin||times[index]>xMax)) move(nearest(event.measured/60));
  };
  window.addEventListener("resize",draw);
  options("star",stars.map(tic=>[tic,"TIC "+tic]));
  changeStar(289095474);
})();
