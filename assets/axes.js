'use strict';
window.tauAxes=function axes(id,[x0,x1],[y0,y1],xt,yt,title,left=37){
  const node=document.getElementById(id),w=node.clientWidth,h=node.clientHeight,scale=window.devicePixelRatio||1;
  node.width=Math.round(w*scale);node.height=Math.round(h*scale);
  const c=node.getContext('2d');
  c.setTransform(scale,0,0,scale,0,0);
  c.lineJoin='round';c.font='12px Menlo,monospace';
  const right=w-44,bottom=h-27,top=12;
  const X=x=>left+(x-x0)*(right-left)/(x1-x0),Y=y=>bottom-(y-y0)*(bottom-top)/(y1-y0);
  function paint(points,color,width=1,dashes=[]){
    c.beginPath();c.setLineDash(dashes);
    points.forEach(([x,y])=>c.lineTo(X(x),Y(y)));
    if(width){c.lineWidth=width;c.strokeStyle=color;c.stroke();}
    else {c.fillStyle=color;c.fill();}
  }
  function dot(x,y,color,r=4){
    c.beginPath();c.arc(X(x),Y(y),r,0,2*Math.PI);c.fillStyle=color;c.fill();
  }
  function label(x,y,s,align){
    c.fillStyle='#bdbdc6';c.textAlign=align;c.fillText(s,x,y);
  }
  for(const [x,v] of xt){
    paint([[x,y0],[x,y1]],'#232328');label(X(x),h-6,v,'center');
  }
  for(const [y,v] of yt){
    paint([[x0,y],[x1,y]],'#303035');label(left-8,Y(y)+4,v,'right');
  }
  label(w-1,h-6,title,'right');
  function marker(x){paint([[x,y0],[x,y1]],'#eeeeef',1,[2,4]);}
  return {paint,dot,marker};
};
