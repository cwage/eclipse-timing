"use strict";
const el = id => document.getElementById(id);
const rows = JSON.parse(el("data").textContent);
const chart = el("chart"), slider = el("cursor");
const months = "Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec".split(" ");
const ns = "http://www.w3.org/2000/svg";
let sky = false, star, model, other, a, b, dates, measured, pos, x, y;

function element(name, attrs, text) {
  const node = document.createElementNS(ns, name);
  for (const [key, value] of Object.entries(attrs)) node.setAttribute(key, value);
  if (text !== undefined) node.textContent = text;
  chart.appendChild(node);
  return node;
}
function duration(seconds) {
  const s = Math.round(Math.abs(seconds));
  return (s >= 60 ? Math.floor(s / 60) + "m " : "") + (s % 60) + "s";
}
function shift(seconds) {
  return Math.round(seconds) === 0 ? "On time" : duration(seconds) + (seconds < 0 ? " early" : " late");
}
function date(i) {
  const [year, month, day] = dates[i].slice(0, 10).split("-");
  return Number(day) + " " + months[Number(month) - 1] + " " + year;
}
function select(i) {
  pos = Math.max(0, Math.min(i, dates.length - 1));
  slider.value = pos;
  slider.setAttribute("aria-valuetext", date(pos));
  el("date").textContent = date(pos);
  el("modelA").textContent = shift(a[pos]);
  el("modelB").textContent = shift(b[pos]);
  el("difference").textContent = duration(a[pos] - b[pos]);
  const point = star.points[pos];
  el("observed").textContent = point ? "TESS sector " + point[0] + " measured " + shift(point[1]) + "." :
    "No measured eclipse here. Both times are predictions.";
  const marker = el("marker");
  marker.setAttribute("transform", "translate(" + x(pos) + ",0)");
  el("markA").setAttribute("cy", y(a[pos]));
  el("markB").setAttribute("cy", y(b[pos]));
}
function draw() {
  const w = chart.clientWidth, h = chart.clientHeight;
  const left = 54, right = w - 10, bottom = h - 31, top = 20;
  const gap = Math.max(...a.map((v, i) => Math.abs(v - b[i])));
  const values = a.concat(b, measured.map(i => star.points[i][1]));
  const stride = Math.max(...values.map(Math.abs)) < 610 ? 4 : 6;
  const limit = stride * 60;
  const lo = Math.floor(Math.min(...values) / limit) * limit;
  const hi = Math.ceil(Math.max(...values) / limit) * limit;
  x = i => left + i / (dates.length - 1) * (right - left);
  y = v => top + (hi - v) / (hi - lo) * (bottom - top);
  chart.replaceChildren();
  const strips = {};
  for (const i of measured) (strips[star.points[i][0]] ??= []).push(i);
  for (const ids of Object.values(strips)) {
    element("rect", {x:x(ids[0]),y:top, width:Math.max(2,x(ids.at(-1)) - x(ids[0])),
      height:bottom-top,fill:"#dfe8e8"});
  }
  for (let v=lo; v<=hi; v+=limit) {
    element("line", {x1:left,x2:right,y1:y(v),y2:y(v),stroke:v ? "#d4dfe0" : "#8395a1"});
    const label = v ? Math.abs(v / 60) + (v < 0 ? " early" : " late") : "0";
    element("text", {x:left-6,y:y(v)+4,"text-anchor":"end"},label);
  }
  let lastLabel = -60;
  for (let i=0; i<dates.length; i++) {
    if (i && dates[i].slice(0,4) === dates[i-1].slice(0,4)) continue;
    if (x(i)-lastLabel < 48 || x(i) > w-17) continue;
    lastLabel = x(i);
    element("text",{x:x(i),y:h-8,"text-anchor":"middle"},dates[i].slice(0,4));
  }
  function curve(data, color, dashed) {
    const points = data.map((v,i) => x(i).toFixed(2)+","+y(v).toFixed(2)).join(" ");
    element("polyline", {points,stroke:color,"stroke-width":sky && !dashed ? 3.6 : 2.4,
      fill:"none", "stroke-dasharray":dashed ? "7 5" : "none"});
  }
  curve(a,"var(--green)",false);
  curve(b,"var(--alt)",true);
  for (const i of measured) {
    element("circle",{class:"eclipse",cx:x(i),cy:y(star.points[i][1]),r:w<550?1.85:2.5,
      fill:"var(--ink)",stroke:"var(--paper)","stroke-width":.45});
  }
  const marker = element("g",{id:"marker"});
  marker.appendChild(element("line",{x1:0,x2:0,y1:top-6,y2:bottom+4,stroke:"#182e40","stroke-width":1.25}));
  for (const [id,color] of [["markA","var(--green)"],["markB","var(--alt)"]]) {
    marker.appendChild(element("circle",{id,cx:0,r:4.8,fill:color,stroke:"white","stroke-width":1.5}));
  }
  select(pos ?? a.findIndex((v,i) => Math.abs(v-b[i]) === gap));
}
function change(reset) {
  star = rows[Number(el("star").value)];
  dates = star.dates;
  measured = Object.keys(star.points).map(Number).sort((u,v)=>u-v);
  model = star[el("shape").value];
  other = sky ? star.gaia : model.rival;
  a = model.main;
  b = sky ? model.sky : model.other;
  if (reset) pos = null;
  slider.max = dates.length - 1;
  el("rival").setAttribute("aria-pressed", String(!sky));
  el("gaia").setAttribute("aria-pressed", String(sky));
  document.documentElement.style.setProperty("--alt", sky ? "#bd4b15" : "#774187");
  el("intro").textContent = "The deep eclipse repeats every " + (24*star.days).toFixed(1) +
    " hours. Drag the slider to compare its predicted arrival times, in minutes.";
  el("sample").textContent = measured.length + " measured eclipses";
  el("primary").textContent = "TESS fit · " + Math.round(model.period) + " days";
  el("other").textContent = (sky ? "Gaia · " : "Alternative · ") + Math.round(other) + " days";
  el("labelA").textContent = "TESS fit";
  el("labelB").textContent = sky ? "Gaia projection" : "Alternative fit";
  const note = star === rows[1] && el("shape").value === "ellipse" ?
    " The second system’s elliptical fit reached the allowed eccentricity limit. The height of the peaks in the gaps is especially uncertain." : "";
  el("explain").textContent = (sky ?
    "Gaia measured motion on the sky. We compared the shape of that orbit with the eclipse times by adjusting its vertical scale and zero point. The TESS fit used no Gaia orbit." :
    "The shorter cycle fits extra turns into the gaps. At the measured eclipses, the typical error was " +
    Math.round(model.error) + " seconds for the longer cycle and " + Math.round(model.otherError) +
    " seconds for the shorter one. Switch to Gaia to see how the longer cycle compares with the motion on the sky.") + note;
  draw();
}
rows.forEach((r,i) => el("star").add(new Option("TIC " + r.tic, i)));
el("star").onchange = () => change(true);
el("shape").onchange = () => change(false);
el("rival").onclick = () => { sky=false; change(false); };
el("gaia").onclick = () => { sky=true; change(false); };
el("widest").onclick = () => change(true);
el("next").onclick = () => select(measured.find(i=>i>pos) ?? measured[0]);
slider.oninput = () => select(Number(slider.value));
function at(event) {
  const px = event.clientX - chart.getBoundingClientRect().left;
  select(Math.round((px-x(0)) / (x(dates.length-1)-x(0)) * (dates.length-1)));
}
chart.onpointerdown = event => { chart.setPointerCapture(event.pointerId); at(event); };
chart.onpointermove = event => { if (chart.hasPointerCapture(event.pointerId)) at(event); };
window.addEventListener("resize",draw);
change(true);
