// Keep the theme in this browser. Storage may be disabled for local files.
(() => {
  'use strict';
  const page=document.documentElement, ru=page.lang==='ru';
  const key='branch-tau:theme', meta=document.querySelector('meta[name=theme-color]');
  page.classList.toggle('model-page',document.currentScript.hasAttribute('data-model'));
  let button;
  function apply(value) {
    const light=value==='light';
    const switching=page.dataset.theme && page.dataset.theme!==value;
    if(switching)page.classList.add('switching-theme');
    page.dataset.theme=light?'light':'dark';
    if(meta) meta.content=light?'#e9ebe5':'#080909';
    if(button) {
      const label=light?(ru?'Включить тёмную тему':'Switch to dark theme'):(ru?'Включить светлую тему':'Switch to light theme');
      button.title=label;
      button.setAttribute('aria-label',label);
    }
    window.dispatchEvent(new Event('branch-theme'));
    if(switching)requestAnimationFrame(()=>requestAnimationFrame(()=>page.classList.remove('switching-theme')));
  }
  function restore(){
    try{apply(localStorage.getItem(key))}catch{apply(page.dataset.theme)}
  }
  restore();
  window.addEventListener('storage',e=>{if(e.key===key||e.key===null)restore()});
  window.addEventListener('pageshow',e=>{if(e.persisted)restore()});
  document.addEventListener('DOMContentLoaded',()=>{
    const langs=document.querySelector('.langs, .header-tools .languages');
    if(!langs)return;
    button=document.createElement('button');
    button.type='button';button.className='theme-toggle';
    button.innerHTML='<svg viewBox="0 0 24 24" width="19" height="19" stroke="currentColor" stroke-width="1.65" stroke-linecap="round" stroke-linejoin="round" fill="none" aria-hidden="true"><g class="day"><circle cx="12" cy="12" r="4"/><path d="M12 2v2m0 16v2M2 12h2m16 0h2M5 5l1.4 1.4M17.6 17.6 19 19M5 19l1.4-1.4M17.6 6.4 19 5"/></g><path class="night" d="M20.5 14a9 9 0 0 1-10.6-10.6A9 9 0 1 0 20.5 14Z"/></svg>';
    if(langs.classList.contains('langs')) langs.append(button);
    else langs.after(button);
    apply(page.dataset.theme);
    button.onclick=()=>{
      apply(page.dataset.theme==='light'?'dark':'light');
      try{localStorage.setItem(key,page.dataset.theme)}catch{}
    };
  });
})();
