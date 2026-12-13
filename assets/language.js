(() => {
  'use strict';
  const link=document.querySelector('.languages a');
  if(!link)return;
  const sections=[...document.querySelectorAll('main section[id]')];
  const update=()=>{
    let hash=location.hash;
    if(!hash || !document.getElementById(hash.slice(1))){
      const current=sections.filter(s=>s.getBoundingClientRect().top<=innerHeight*.35).pop();
      hash=current && scrollY>80 ? '#'+current.id : '';
    }
    link.hash=hash;
  };
  update();
  addEventListener('hashchange',update);
  link.addEventListener('focus',update);
  link.addEventListener('pointerdown',update);
})();
