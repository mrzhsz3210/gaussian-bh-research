"use strict";
// The formulas are mathematical text only. External resources are disabled.
for (const elem of document.querySelectorAll("[data-tex]")) {
  const original=elem.textContent;
  try {
    katex.render(original,elem,{displayMode:elem.dataset.tex==="display",
      throwOnError:true,strict:false,trust:false,output:"htmlAndMathml"});
  } catch(error) {
    elem.classList.add("formula-fallback");
    elem.textContent=original;
    console.error(error.message);
  }
}
for (const table of document.querySelectorAll(".scroll-table")) {
  table.setAttribute("tabindex","0");
  table.setAttribute("role","region");
  table.setAttribute("aria-label","Table · 表格");
}
const article=document.querySelector("section[data-source]");
if(article){
 const formulas=[...article.querySelectorAll('[data-tex="inline"]')].filter(a=>!a.closest("table"));
 const adjust=()=>{
  const states=formulas.map(e=>{
   const limit=e.closest("p,li,h1,h2,h3,blockquote")||article;
   const rect=limit.getBoundingClientRect();
   return [...e.querySelectorAll(".katex-html>.base")].some(b=>b.getBoundingClientRect().width>rect.width-3);
  });
  formulas.forEach((e,i)=>e.classList.toggle("long-inline",states[i]));
 };
 new ResizeObserver(adjust).observe(article);
 document.fonts.ready.then(adjust);
}
const field=document.querySelector("#query");
if(field){
  const groups=[...document.querySelectorAll(".topic")],amount=document.querySelector("#found");
  function filter(){
    const terms=field.value.toLowerCase().trim().split(/\s+/);
    let n=0;
    for(const g of groups){
      let k=0;
      for(const item of g.querySelectorAll("li")){
        const text=(item.textContent+" "+g.dataset.tags).toLowerCase();
        item.hidden=!terms.every(term=>text.includes(term));
        if(!item.hidden){k++;n++}
      }
      g.hidden=!k;
    }
    amount.textContent=n+" / "+document.querySelectorAll(".topic li").length;
    document.getElementById("empty").hidden=!!n;
  }
  field.addEventListener("input",filter);
  document.getElementById("reset").addEventListener("click",()=>{field.value="";filter();field.focus()});
  field.addEventListener("keydown",(e)=>{if(e.key==="Escape"){field.value="";filter()}});
  for(const a of document.querySelectorAll("nav a[href^='#']"))a.addEventListener("click",()=>{field.value="";filter()});
  filter();
}
