/* Orthographic projection of (A cos θ, arsinh x, A sin θ).
   The luminous dust and grid illustrate the surface, not a simulated photon field. */
(function () {
  'use strict';
  const tau = 2 * Math.PI;
  const {cos, sin, asinh, sinh, abs, min, max} = Math;
  const clamp = (x, lo, hi) => max(lo, min(x, hi));
  function random(seed) {
    return () => {
      seed = (Math.imul(seed, 1664525) + 1013904223) >>> 0;
      return seed / 4294967296;
    };
  }
  const white = '222,226,239', purple = '166,115,255';
  const violet = '121,60,255', silver = '253,253,255';
  const color = (rgb, alpha) => 'rgba(' + rgb + ',' + clamp(alpha,0,1) + ')';
  const end = asinh(10);
  const palette = rgb => Array.from({length:64},(_,i)=>color(rgb,i/63));
  const particleInk = {[white]: palette(white), [purple]: palette(purple), [silver]: palette(silver)};
  const halo = (c,x,y,rx,ry,rgb,alpha) => {
    c.save();
    c.translate(x,y);
    c.scale(rx,ry);
    const g = c.createRadialGradient(0,0,0,0,0,1);
    g.addColorStop(0,color(rgb,alpha));
    g.addColorStop(.32,color(rgb,alpha * .46));
    g.addColorStop(.69,color(rgb,alpha * .105));
    g.addColorStop(1,color(rgb,0));
    c.fillStyle=g;
    c.fillRect(-1,-1,2,2);
    c.restore();
  };

  window.makeScene = function (canvas, state) {
    const ctx = canvas.getContext('2d');
    const base = document.createElement('canvas');
    const background = base.getContext('2d');
    let roll=-.155, pitch=.264, spin=.12, drag=null;
    let width=0, height=0, dpr=1, originX, originY, unit, compact;
    let key='', pending=0;
    const redraw = () => { if (!pending) pending=requestAnimationFrame(render); };

    function measure() {
      width=canvas.clientWidth;
      height=canvas.clientHeight;
      compact=window.innerWidth<=740;
      dpr=min(window.devicePixelRatio || 1,2);
      for (const cn of [canvas,base]) {
        cn.width=Math.round(width*dpr);
        cn.height=Math.round(height*dpr);
      }
      originX=width*(document.body.classList.contains('zoom') || compact ? .5 : .51);
      originY=height*.511;
      unit=min(width/(compact ? 740 : 832),height/620);
      key='';
      redraw();
    }

    function stars(c) {
      const rng=random(105);
      c.clearRect(0,0,base.width,base.height);
      c.save();
      c.scale(dpr,dpr);
      for(let i=0;i<width*height*.0035;i++){
        const x=rng()*width,y=rng()*height,z=rng()**6;
        const opacity=clamp(x/width*5,0,1) * (.08 + .7*rng()**3);
        const size=(.48 + z * 1.18)*min(1,unit+.3);
        c.fillStyle=color(white,opacity);
        c.fillRect(x,y,size,size);
        if(z>.88 && rng()>.6){
          halo(c,x+.5,y+.5,5,5,white,.18*opacity);
          c.fillStyle=color(silver,.35*opacity);
          c.fillRect(x-2,y+.25,6,.5);
          c.fillRect(x+.25,y-2,.5,6);
        }
      }
      c.restore();
    }
    function align(c) {
      c.setTransform(dpr,0,0,dpr,originX*dpr,originY*dpr);
      c.rotate(roll);
      c.scale(unit,unit);
      c.globalCompositeOperation='lighter';
    }
    function radius(u) {
      const v=Tau.slice(sinh(u),state.w,state.corrected);
      return v ? 62 * v.a : 0;
    }
    const axis = u => u * 66 * cos(pitch);
    function ring(c,r,y,stroke,size=1,from=0,to=tau){
      c.beginPath();
      c.ellipse(0,y,r,r*sin(pitch),0,from,to);
      c.lineWidth=size;
      c.strokeStyle=stroke;
      c.stroke();
    }

    function mesh(c,sign,limit) {
      const rgb=sign<0 ? white : purple;
      const start=sign<0 ? -limit : 0;
      const finish=sign<0 ? end : limit;
      if(start>finish+1e-6) return;
      const sine=sin(pitch), rng=random(sign>0 ? 787 : 932);
      const radialLines=96, along=120;
      const row = j => sign * (start + (finish-start)*j/along);
      const radii=Array.from({length:along+1},(_,j)=>radius(row(j)));
      // The near and far halves have different luminance to convey depth.
      for(let j=0;j<radialLines;j++){
        const theta=j*tau/radialLines+spin;
        const near=sin(theta);
        c.beginPath();
        for(let i=0;i<=along;i++){
          const u=row(i);
          const angle=theta + .085*u*u;
          c.lineTo(radii[i]*cos(angle),axis(u)+radii[i]*sin(angle)*sine);
        }
        c.lineWidth=j%4===0 ? .75 : .45;
        c.strokeStyle=color(rgb,(j%4===0 ? .31 : .22)*(.75+.25*near));
        c.stroke();
      }
      const step=end/64;
      for(let i=Math.ceil(start/step);i*step<finish;i++) {
        const u=sign*i*step,r=radius(u),y=axis(u);
        const a=i%4===0 ? .38:.205;
        ring(c,r,y,color(rgb,a),.64,0,Math.PI);
        ring(c,r,y,color(rgb,a*.48),.54,Math.PI,tau);
      }
      // A fixed sample distribution on the whole solution keeps scrubbing reversible.
      for(let i=0;i<12000;i++){
        const a=rng()*end;
        const angle=tau*rng()+spin;
        const blur=(rng()+rng()+rng()-1.5);
        const jitter=rng(), bright=rng()**3, size=.44+1.18*rng()**4;
        if(a<start || a>finish) continue;
        const u=a*sign, r=radius(u);
        const dispersion=2+12*jitter**3;
        const X=(r + blur*dispersion)*cos(angle);
        const Y=axis(u) + (r+blur*dispersion)*sin(angle)*sine + (jitter-.5)*dispersion;
        const strength=(.1+.81*bright)*(.6+.4*abs(cos(angle)));
        c.fillStyle=particleInk[i%7===0 ? silver : rgb][Math.round(strength*63)];
        c.fillRect(X,Y,size,size);
      }
    }
    // Concentric filaments and point samples mark the initial and current sections.
    function rim(c,u,active) {
      const r=radius(u),y=axis(u),sine=sin(pitch);
      const rgb=u<0 ? white : purple;
      const rng=random(u<0 ? 418 : 1024);
      const spread=r*(active ? .135 : .23);
      const fade=min(1,r/85);
      const count=active?95:165;
      for(let i=0;i<count;i++){
        const off=(rng()+rng()+rng()-1.5);
        const offset=off*spread*1.7;
        const theta=tau*rng();
        const op=(1-abs(off)/1.6)**3;
        ring(c,r+offset,y+off*3,color(rgb,op*(.045+.29*rng()**3)*fade),
             .35+.54*rng(),theta,theta+.32+2.2*rng());
      }
      const colors=Array.from({length:16},(_,i)=>color(rgb,(.05+i*.049)*fade));
      for(let i=0;i<(active ? 7000 : 13500);i++){
        const theta=tau*rng()+spin;
        const off=(rng()+rng()+rng()-1.5);
        const drift=off*spread*(.26+2*rng()**2);
        const rr=r+drift;
        const X=rr*cos(theta),Y=y+sine*rr*sin(theta)+off*6*rng();
        const size=.45+1.23*rng()**5;
        c.fillStyle=colors[Math.floor(15.99*rng()**2)];
        c.fillRect(X,Y,size,size);
      }
      ring(c,r,y,color(rgb,.6),2.7);
      ring(c,r,y,color(silver,.7),.9);
      ring(c,r*1.025,y,color(rgb,.6),.6);
      ring(c,r*.96,y,color(rgb,.42),.7);
      if(active) {
        const theta=spin+u*2.65;
        const px=r*cos(theta),py=y+r*sine*sin(theta);
        halo(c,px,py,15,15,rgb,.9);
        halo(c,px,py,5,5,silver,1);
      }
    }

    function throat(c) {
      const sine=sin(pitch);
      const r=radius(0);
      halo(c,0,11,190,126,violet,.16);
      halo(c,0,-12,135,92,white,.14);
      for(let side of [-1,1]){
        const x=side*r;
        halo(c,x,0,32,85,side>0?purple:white,.21);
        halo(c,x,0,12,45,white,.23);
      }
      c.save();
      c.globalCompositeOperation='source-over';
      c.fillStyle='#030306';
      c.beginPath();
      c.ellipse(0,0,r*.93,r*sine*.92,0,0,tau);
      c.fill();
      c.restore();
      for(let i=17;i>=1;i--){
        ring(c,r,0,color(i>6 ? purple : white,.043),i*1.4);
      }
      ring(c,r,0,color(silver,1),1.75);
      ring(c,r*.91,0,color(white,.57),.72);
      halo(c,-r*.76,-r*sine*.63,54,6,white,.58);
      halo(c,-r*.76,-r*sine*.63,10,10,silver,.92);
    }

    function annotation(c,u,side,label,ink,anchor,offset) {
      const r=radius(u);
      const localX=side*r*.94,localY=axis(u)+r*sin(pitch)*.34;
      const x=originX+unit*(localX*cos(roll)-localY*sin(roll));
      const y=originY+unit*(localX*sin(roll)+localY*cos(roll));
      const font=compact ? 11 : clamp(12.4*unit,12,15);
      c.font='450 '+font+'px "Helvetica Neue",Arial,sans-serif';
      const w=c.measureText(label).width;
      const pad=compact ? width*.054 : width*.076;
      const textX=side>0 ? width-pad-w : max(compact ? pad : width*.13,originX-anchor*unit-w);
      let textY=clamp(y+offset*unit,23,height-24);
      if (side>0 && textY>height-(compact ? 102 : 68)) textY=height-(compact ? 102 : 68);
      const tip=side>0 ? textX-10 : textX+w+10;
      if (abs(roll)>.36 || pitch>.52 || side<0 && x<tip+6 || side>0 && x>tip-6) return;
      c.strokeStyle=color(ink,.66);
      c.lineWidth=.8;
      c.beginPath();
      c.moveTo(x,y);
      c.lineTo(x+(tip-x)*.47,textY);
      c.lineTo(tip,textY);
      c.stroke();
      c.fillStyle=color(ink,1);
      c.beginPath();
      c.arc(x,y,2.5,0,tau);
      c.fill();
      c.shadowColor='#000'; c.shadowBlur=5;
      c.textBaseline='middle';
      c.fillText(label,textX,textY);
      c.shadowBlur=0;
    }

    function render(){
      pending=0;
      if(!width || !height || !unit) return;
      const x=state.x;
      const u=asinh(x);
      const k=[state.w,state.corrected,roll,pitch,spin,x<0,dpr,width,height].join(':');
      if(key!==k){
        key=k;
        stars(background);
        background.save();
        align(background);
        const startR=radius(-end);
        halo(background,0,axis(-end),startR*1.44,112,white,.072);
        rim(background,-end,false);
        if(x>=0) mesh(background,-1,0);
        background.restore();
      }
      ctx.setTransform(1,0,0,1,0,0);
      ctx.clearRect(0,0,canvas.width,canvas.height);
      ctx.drawImage(base,0,0);
      ctx.save();
      align(ctx);
      if(x<0) mesh(ctx,-1,u);
      if(x>0){
        const r=radius(u), y=axis(u);
        halo(ctx,0,y*.76,r*1.63,130,violet,.16);
        halo(ctx,0,y,r*1.33,r*.54,violet,.125);
        mesh(ctx,1,u);
        rim(ctx,u,true);
      } else if(x<0 && x>-10) rim(ctx,u,true);
      if(x>=0 && state.corrected) throat(ctx);
      ctx.restore();
      if(state.labels) {
        ctx.save(); ctx.scale(dpr,dpr);
        annotation(ctx,min(-1.95,u),1,'Collapse',white,180,27);
        if(state.corrected && x>=0) annotation(ctx,0,-1,'Bounce',silver,155,14);
        if(x>0.28) annotation(ctx,min(1.88,u),1,'New branch','203,171,255',160,-30);
        if(x<0 && x>-8) annotation(ctx,u,-1,state.corrected?'Cross section':'No bounce',silver,160,30);
        ctx.restore();
      }
    }

    function reset() { roll=-.155; pitch=.264; spin=.12; redraw(); }
    function rotate(x,y) {
      roll=clamp(roll+x,-1.1,1.1);
      pitch=clamp(pitch+y,.065,1.38);
      spin+=x*1.32;
      redraw();
    }
    canvas.addEventListener('pointerdown',e=>{
      if(!e.isPrimary) return;
      drag={x:e.clientX,y:e.clientY};
      canvas.setPointerCapture(e.pointerId);
    });
    canvas.addEventListener('pointermove',e=>{
      if(!drag || !e.isPrimary) return;
      rotate((e.clientX-drag.x)*.005,(e.clientY-drag.y)*.006);
      drag={x:e.clientX,y:e.clientY};
    });
    canvas.addEventListener('lostpointercapture',()=>{ drag=null; });
    canvas.addEventListener('keydown',e=>{
      const directions={ArrowLeft:[-.07,0],ArrowRight:[.07,0],ArrowUp:[0,.07],ArrowDown:[0,-.07]};
      if(e.key==='Home') reset();
      else if(directions[e.key]) rotate(...directions[e.key]);
      else return;
      e.preventDefault();
    });
    new ResizeObserver(measure).observe(canvas);
    measure();
    return {redraw,reset};
  };
})();
