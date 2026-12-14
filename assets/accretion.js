/* Spherical comoving cutaway. Radii use areal coordinates. Incoming tracers are schematic. */
(() => {
  'use strict';
  const pi=Math.PI,T=2*pi,sin=Math.sin,cos=Math.cos;
  let seed=58344;
  const rand=()=>{seed=(1664525*seed+1013904223)>>>0;return seed/4294967296;};
  const white='233,242,255',mint='135,246,208',violet='187,149,255',blue='112,167,255';
  const color=(v,a)=>'rgba('+v+','+Math.min(1,Math.max(a,0))+')';
  const uniform=()=>{
    const y=2*rand()-1,r=Math.sqrt(1-y*y),a=rand()*T;
    return [cos(a)*r,y,sin(a)*r];
  };
  const nodes=Array.from({length:440},()=>{
    const r=Math.cbrt(rand());return uniform().map(x=>x*r);
  });
  const edges=[];
  for(let i=0;i<nodes.length;i++)for(let j=0;j<i;j++){
    const a=nodes[i],b=nodes[j],dist=Math.hypot(a[0]-b[0],a[1]-b[1],a[2]-b[2]);
    if(dist<.31)edges.push([i,j,dist]);
  }
  const dust=Array.from({length:5500},(_,i)=>{
    const r=i%4===0?1:Math.cbrt(rand());
    return [...uniform().map(v=>r*v),.35+rand()**4*1.5,rand()];
  });
  const streams=Array.from({length:94},(_,i)=>[uniform(),rand(),rand()*T,i%4?white:mint]);
  function glow(ctx,x,y,r,rgb,opacity){
    if(r<=0||opacity<=0)return;
    const g=ctx.createRadialGradient(x,y,0,x,y,r);
    for(const [t,f] of [[0,1],[.09,.57],[.3,.2],[.7,.038],[1,0]])g.addColorStop(t,color(rgb,f*opacity));
    ctx.fillStyle=g;ctx.fillRect(x-r,y-r,2*r,2*r);
  }
  window.drawAssembly=function(ctx,w,h,m,frame,yaw,pitch,zoom=1,voidPhase=0){
    const point=window.assembly.stage(m,frame),cx=w/2,cy=h/2;
    const grow=frame<=40,open=grow?frame/40:1;
    const turn=frame*.009+yaw,ca=cos(turn),sa=sin(turn),cb=cos(pitch),sb=sin(pitch);
    const transform=(x,y,z)=>{
      const u=sa*x+ca*z;
      return [ca*x-sa*z,cb*y-sb*u,sb*y+cb*u];
    };
    const unit=zoom*Math.min(w,h)*.302;
    const radius=grow?m.R_AU:point.radius,hor=grow?0:point.horizon;
    const scale=unit/(.57*Math.max(radius,hor)+.43*m.R_AU**.35*Math.max(radius,hor)**.65);
    const R=scale*radius,H=scale*hor;
    ctx.save();ctx.translate(cx,cy);ctx.lineCap='round';
    const circle=(r,c,width)=>{if(r<=0)return;ctx.beginPath();ctx.arc(0,0,r,0,T);ctx.strokeStyle=c;ctx.lineWidth=width;ctx.stroke();};
    const project=(a,r=R)=>[a[0]*r,a[1]*r,a[2]];
    const stroke=(x,y,u,v,ink,sw=1)=>{
      ctx.beginPath();ctx.moveTo(x,y);ctx.lineTo(u,v);ctx.strokeStyle=ink;ctx.lineWidth=sw;ctx.stroke();
    };
    if(voidPhase>0){
      // A separate hypothesis, with no physical units or inferred spacetime metric.
      const spread=voidPhase;
      ctx.fillStyle='#030305';ctx.fillRect(-cx,-cy,w,h);
      ctx.translate(-unit*.96,0);
      for(let j=0;j<80;j++){
        ctx.beginPath();
        const a=T*j/80;
        for(let i=0;i<=80;i++){
          const v=i/80,r=unit*(.06+v*v*.79);
          ctx.lineTo(unit*v*1.9+.26*r*cos(a),r*sin(a));
        }
        ctx.strokeStyle=color(violet,.065+.02*sin(j));ctx.lineWidth=.7;ctx.stroke();
      }
      for(let i=0;i<28;i++){
        const v=i/27,r=unit*(.06+v*v*.79);
        ctx.beginPath();ctx.ellipse(1.9*unit*v,0,r*.26,r,0,0,T);ctx.strokeStyle=color(violet,.27);ctx.lineWidth=.8;ctx.stroke();
      }
      glow(ctx,0,0,unit*.4,violet,.95);
      for(let i=0;i<1400;i++){
        const d=dust[i],a=transform(...d),v=spread*(.5+.5*d[4]);
        const r=unit*(.06+.79*v*v);
        ctx.fillStyle=color(i%2?mint:white,.85*d[4]);
        ctx.fillRect(v*unit*1.9+a[2]*r*.26,a[1]*r,1.5,1.5);
      }
      ctx.restore();return;
    }
    if(grow){
      for(const [n,off,tilt,ink] of streams){
        const pos=(v,offset)=>{
          const [x,y,z]=n;
          const a=(.028*offset+.19*sin(tilt))*v+.14*v*v;
          return project(transform(x*cos(a)+z*sin(a),y,z*cos(a)-x*sin(a)),R*(1+v*1.3));
        };
        for(let j=-1;j<=1;j++){
          ctx.beginPath();
          for(let t=0;t<=16;t++){
            const [x,y]=pos(t/16,j);ctx.lineTo(x,y);
          }
          ctx.strokeStyle=color(ink,j?.038:.14);ctx.lineWidth=j?.56:.8;ctx.stroke();
        }
        for(let j=0;j<5;j++){
          const t=(off+(.2*j)+8-open*6)%1;
          const [x,y,z]=pos(t,j-2),v=pos(t+.026,j-2),opacity=(.64+.33*z)*(1-.8*t);
          stroke(x,y,v[0],v[1],color(ink,opacity),.8);
          if(j===0)glow(ctx,x,y,R*.048,ink,opacity);
        }
      }
    }
    if(R>.05){
      ctx.globalCompositeOperation='lighter';
      const cloud=ctx.createRadialGradient(0,0,0,0,0,R);
      cloud.addColorStop(0,color(mint,.035+.09*open));cloud.addColorStop(.62,color(mint,.022));
      cloud.addColorStop(.925,color(blue,.04));cloud.addColorStop(.998,color(mint,.18));
      ctx.fillStyle=cloud;ctx.beginPath();ctx.arc(0,0,R,0,T);ctx.fill();
      for(let l=0;l<2;l++)for(let j=-6;j<=6;j++){
        ctx.beginPath();
        for(let i=0;i<=92;i++){
          const a=T*i/92,v=pi*j/14;
          const p=l?transform(cos(a)*cos(v),sin(a),cos(a)*sin(v)):transform(cos(a)*cos(v),sin(v),sin(a)*cos(v));
          ctx.lineTo(R*p[0],R*p[1]);
        }
        ctx.strokeStyle=color(mint,.12);ctx.lineWidth=.65;ctx.stroke();
      }
      const num=Math.round(55+open*385);
      const pts=nodes.slice(0,num).map(a=>project(transform(...a)));
      for(const [i,j,length] of edges){
        if(i>=num)break;
        const a=pts[i],b=pts[j];
        stroke(a[0],a[1],b[0],b[1],color(i%4?mint:violet,(.30+a[2]*.16)*(1-length*1.4)),.85);
      }
      for(let i=0;i<dust.length;i++){
        const a=dust[i],p=transform(...a);
        const size=a[3]*Math.min(1,R/75);
        ctx.fillStyle=color(i%3?white:mint,(.54+p[2]*.4)*a[4]*(.32+.68*open));
        ctx.fillRect(p[0]*R,p[1]*R,size,size);
      }
      for(let i=0;i<pts.length;i++){
        const [x,y,z]=pts[i],r=(.55+.22*z)*(i%7?1:1.7);
        if(i%4===0)glow(ctx,x,y,R*.09,i%3?mint:violet,.40+.3*z);
        ctx.fillStyle=color(white,.61+z*.45);ctx.beginPath();ctx.arc(x,y,r,0,T);ctx.fill();
      }
      circle(R,color(mint,.82),1.2);ctx.globalCompositeOperation='source-over';
    }
    if(H>.1){
      const rim=ctx.createRadialGradient(0,0,H*.8,0,0,H*1.42);
      for(const [v,a] of [[0,0],[.23,.16],[.315,.88],[.335,.87],[.36,.37],[.69,.06],[1,0]])rim.addColorStop(v,color(violet,a));
      ctx.fillStyle=rim;ctx.fillRect(-H*1.42,-H*1.42,H*2.84,H*2.84);
      ctx.beginPath();ctx.arc(0,0,H,0,T);ctx.fillStyle='#020204ec';ctx.fill();
      if(R>.1 && H>R)circle(R,color(mint,.9),1.4);
      circle(H,color(white,.97),1.7);
      if(frame>=100)glow(ctx,0,0,Math.max(5,H*.11),white,.78);
    }
    ctx.restore();
    return {radius,hor,scale};
  };
})();
