// The painter: a miniature-style map drawn by one shader. Same brush for the big picture and the long ocean strip.
const VERT = `#version 300 es
in vec2 p; out vec2 uv; void main(){ uv=p*.5+.5; gl_Position=vec4(p,0,1); }`;
const FRAG = `#version 300 es
precision highp float;
in vec2 uv; out vec4 o;
uniform vec4 win;            // lon left, lat bottom, lon span, lat span
uniform vec2 size; uniform float ratio, time, mixf, near, storm, wet0;
uniform sampler2D mask, wetness, relief, sst, now, next;
float h1(vec2 p){ p=fract(p*vec2(.1031,.1030)); p+=dot(p,p.yx+33.33); return fract((p.x+p.y)*p.x); }
float ns(vec2 p){ vec2 i=floor(p),f=fract(p); f=f*f*(3.-2.*f);
  return mix(mix(h1(i),h1(i+vec2(1,0)),f.x),mix(h1(i+vec2(0,1)),h1(i+vec2(1,1)),f.x),f.y); }
float fbm(vec2 p){ float a=.5,s=0.; for(int i=0;i<4;i++){ s+=a*ns(p); p=mat2(1.6,1.2,-1.2,1.6)*p+7.1; a*=.5; } return s; }
vec4 cubic(sampler2D t, vec2 g){           // smooth sampling of the 96 x 48 grid
  vec2 n=vec2(96,48), x=g-.5, f=fract(x); x-=f;
  vec2 w0=(1.-f)*(1.-f)*(1.-f)/6., w1=(4.-6.*f*f+3.*f*f*f)/6., w3=f*f*f/6., w2=1.-w0-w1-w3;
  vec2 a=w0+w1, b=w2+w3, p=(x-.5+w1/a)/n, q=(x+1.5+w3/b)/n;
  return (texture(t,p)*a.x+texture(t,vec2(q.x,p.y))*b.x)*a.y+(texture(t,vec2(p.x,q.y))*a.x+texture(t,q)*b.x)*b.y; }
vec3 hex(int c){ return vec3(float((c>>16)&255),float((c>>8)&255),float(c&255))/255.; }
void main(){
  vec2 px=uv*size;                         // CSS pixels, y up
  vec2 geo=win.xy+uv*win.zw;
  vec2 grid=vec2(geo.x/3.75+.5,(geo.y+87.16)/3.709+.5);
  vec2 e=1.6/size;
  vec4 m=texture(mask,uv);
  float grain=fbm(px*.09), fine=h1(floor(px*1.5));
  // ---- sea
  float a=cubic(sst,grid).r;
  float sw=ns(geo*.35+time*.05);
  vec3 sea=mix(hex(0x17245a),hex(0x24407e),grain*.7+sw*.35);
  float hot=smoothstep(.15,3.2,a), cold=smoothstep(.15,3.2,-a);
  sea=mix(sea,mix(hex(0x9c1f4a),hex(0xf08a7c),smoothstep(.45,1.,hot)),smoothstep(0.,.45,hot)*.95);
  sea=mix(sea,mix(hex(0x4f9fb8),hex(0xdcefe6),smoothstep(.4,1.,cold)),smoothstep(0.,.5,cold)*.92);
  float gap=near>.5?8.5:6.5;
  float yy=px.y+2.6*sin(px.x*.085+time*.7+3.*ns(px*.012))+7.*ns(px*.02+vec2(time*.06,0.));
  float ln=abs(fract(yy/gap)-.5)*gap;
  float row=floor(yy/gap);
  float br=smoothstep(.36,.52,ns(vec2(px.x*.028+row*7.3-time*.12,row*1.7)));
  sea+= (1.-smoothstep(.25,1.05,ln))*br*(near>.5?.30:.2)*vec3(.9,.95,1.);
  // pale line that hugs the coast
  float sh=0.; for(int i=0;i<8;i++){ float t=float(i)*.7854; sh+=texture(mask,uv+vec2(cos(t),sin(t))*(near>.5?5.:3.)/size).r; }
  sh/=8.; sea=mix(sea,hex(0xf3ead3),smoothstep(.02,.4,sh)*.55);
  // ---- land
  float hgt=geo.x>150.?0.:texture(relief,vec2(geo.x/150.,(geo.y+30.)/85.)).r*6000.;
  vec3 land=mix(hex(0xc7ac86),hex(0xb08f78),grain);
  float w=wet0;
  if(near>.5){
    w=0.; for(int i=0;i<6;i++){ float t=float(i)*1.0472; w+=texture(wetness,uv+vec2(cos(t),sin(t))*7./size).r; } w=w/6.;
  }
  float ww=clamp(w+(grain-.5)*.22,0.,1.);
  vec3 dry=mix(hex(0xe2ae6c),hex(0xc6803f),grain*1.1);
  vec3 lush=mix(hex(0x5f9a45),hex(0x1f6238),smoothstep(.45,1.,ww)+.25*(grain-.5));
  vec3 ind=mix(dry,hex(0xb9b253),smoothstep(.12,.42,ww));
  ind=mix(ind,lush,smoothstep(.36,.68,ww));
  if(near>.5){                              // tufts and trees thicken as the ground gets wetter; bare ground cracks
    vec2 c=px/9.5; vec2 id=floor(c); vec2 j=vec2(h1(id),h1(id+17.))*.5+.25; vec2 d=fract(c)-j;
    float r=.17+.2*h1(id+5.); float on=step(h1(id+31.)*1.05+.18,ww);
    float tr=(1.-smoothstep(r-.07,r,length(d)))*on;
    vec3 tc=mix(hex(0x174a2c),hex(0x8fbf55),smoothstep(-.05,.35,dot(d,vec2(-.7,.8))/r*.5));
    ind=mix(ind,tc,tr*.9);
    vec2 q=px/13.+.8*vec2(ns(px*.06),ns(px*.06+9.)); vec2 qi=floor(q); float d1=9.,d2=9.;
    for(int y=-1;y<2;y++)for(int x=-1;x<2;x++){ vec2 g=vec2(x,y); vec2 s=g+vec2(h1(qi+g),h1(qi+g+3.))-fract(q); float dd=dot(s,s); if(dd<d1){d2=d1;d1=dd;} else if(dd<d2)d2=dd; }
    float crack=(1.-smoothstep(.02,.09,sqrt(d2)-sqrt(d1)))*smoothstep(.3,.08,ww);
    ind=mix(ind,hex(0x7d4526),crack*.55);
  }
  land=mix(land,ind,m.g);
  float rock=smoothstep(1100.,2300.,hgt+500.*(grain-.5));   // the painted rocks of the Himalaya
  if(near>.5&&rock>0.){
    float b=hgt/620.+2.2*fbm(px*.035), k=fract(b);
    vec3 rc=mix(hex(0x8d7fae),hex(0xe6bfc0),k); rc=mix(rc,hex(0x6f86a8),step(.5,h1(vec2(floor(b),2.)))*.45);
    rc=mix(rc,hex(0xf5efe2),smoothstep(4300.,5300.,hgt+1200.*(grain-.5)));
    rc*=1.-.35*(1.-smoothstep(0.,.12,k)); land=mix(land,rc,rock);
  }
  float edge=0.; for(int i=0;i<4;i++){ float t=float(i)*1.5708; edge+=texture(mask,uv+vec2(cos(t),sin(t))*1.4/size).r; }
  land=mix(land,hex(0x4a2a24),smoothstep(3.9,2.4,edge)*.75);
  float ig=0.; for(int i=0;i<4;i++){ float t=float(i)*1.5708; ig+=texture(mask,uv+vec2(cos(t),sin(t))*1.3/size).g; }
  land=mix(land,hex(0x5a2b1c),smoothstep(0.,1.4,ig)*smoothstep(4.,2.6,ig)*.55);
  vec3 col=mix(sea,land,smoothstep(.35,.65,m.r));
  // ---- the living sky, straight from the simulation
  if(near>.5&&storm>.001){
    vec4 f=mix(cubic(now,grid),cubic(next,grid),mixf);
    float rain=max(f.r,0.);
    float wetair=clamp(rain/15.,0.,1.)*.95+clamp(f.a-.45,0.,1.)*.25;
    vec2 cp=px*.0085-vec2(time*.05,time*.012);
    vec2 wp=vec2(fbm(cp*1.3+time*.03),fbm(cp*1.3+5.2-time*.02));
    float n=fbm(cp+2.6*wp);
    float th=.86-.62*wetair, d=n-th;
    float body=smoothstep(0.,.03,d);
    vec3 cc=mix(hex(0x8c93b4),hex(0x2c335e),clamp(wetair*1.1+.8*d,0.,1.));
    float ring=abs(fract((n+.25*wp.x)*13.)-.5);
    cc=mix(cc,hex(0xf4ecdc),(1.-smoothstep(.03,.11,ring))*.5);
    cc=mix(cc,hex(0xfdf7e8),1.-smoothstep(.0,.028,abs(d-.014)));
    col=mix(col,cc,body*storm*(.62+.2*wetair));
    vec2 rp=vec2(px.x+px.y*.16,px.y); float gx=6.; float ci=floor(rp.x/gx);
    float hh=h1(vec2(ci,3.)); float dash=step(.42,fract((rp.y+time*230.*(.8+.4*hh)+hh*190.)/15.));
    float line=1.-smoothstep(.35,.95,abs(fract(rp.x/gx)-.5)*gx);
    float show=step(h1(vec2(ci,floor(px.y/70.)))*.9+.1,rain/13.);
    col=mix(col,hex(0xfbf6ea),line*dash*show*storm*.85);
  }
  col*=.93+.1*grain+.035*fine;
  o=vec4(col,1);
}`;

export const GLAT0 = -87.16, DLAT = 3.709;

export class Painter {
  constructor(canvas, near, coast, regions) {
    const gl = this.gl = canvas.getContext('webgl2', { antialias: false, alpha: false, preserveDrawingBuffer: false });
    if (!gl) throw new Error('webgl2');
    Object.assign(this, { canvas, near, coast, regions });
    const sh = (t, s) => { const x = gl.createShader(t); gl.shaderSource(x, s); gl.compileShader(x); if (!gl.getShaderParameter(x, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(x)); return x; };
    const p = this.prog = gl.createProgram();
    gl.attachShader(p, sh(gl.VERTEX_SHADER, VERT)); gl.attachShader(p, sh(gl.FRAGMENT_SHADER, FRAG)); gl.linkProgram(p); gl.useProgram(p);
    gl.bindBuffer(gl.ARRAY_BUFFER, gl.createBuffer());
    gl.bufferData(gl.ARRAY_BUFFER, new Float32Array([-1, -1, 3, -1, -1, 3]), gl.STATIC_DRAW);
    const l = gl.getAttribLocation(p, 'p'); gl.enableVertexAttribArray(l); gl.vertexAttribPointer(l, 2, gl.FLOAT, false, 0, 0);
    this.u = {}; ['win', 'size', 'ratio', 'time', 'mixf', 'near', 'storm', 'wet0', 'mask', 'wetness', 'relief', 'sst', 'now', 'next'].forEach(n => this.u[n] = gl.getUniformLocation(p, n));
    this.tex = {}; ['mask', 'wetness', 'relief', 'sst', 'now', 'next'].forEach((n, i) => {
      const t = this.tex[n] = { id: gl.createTexture(), i };
      gl.activeTexture(gl.TEXTURE0 + i); gl.bindTexture(gl.TEXTURE_2D, t.id);
      const wrap = i >= 3 ? gl.REPEAT : gl.CLAMP_TO_EDGE;
      gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_S, wrap); gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE);
      gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.LINEAR); gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, gl.LINEAR);
      gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA, 1, 1, 0, gl.RGBA, gl.UNSIGNED_BYTE, new Uint8Array(4));
      gl.uniform1i(this.u[n], i);
    });
    this.maskC = document.createElement('canvas'); this.wetC = document.createElement('canvas');
    this.storm = 0; this.mix = 0; this.wet0 = .7;
  }
  // choose the window: always "span" degrees tall, centred so India never leaves the frame
  frame(w, h, dpr, view) {
    this.canvas.width = Math.round(w * dpr); this.canvas.height = Math.round(h * dpr);
    this.w = w; this.h = h;
    const kx = w / (view.lonSpan ?? (w / h) * view.latSpan / view.squash);
    this.win = [view.lon - (w / kx) * view.anchor, view.lat, w / kx, view.latSpan];
    const s = Math.min(2, 1600 / w), c = this.maskC, g = c.getContext('2d');
    c.width = Math.round(w * s); c.height = Math.round(h * s);
    g.fillStyle = '#000'; g.fillRect(0, 0, c.width, c.height);
    g.setTransform(c.width / this.win[2], 0, 0, -c.height / this.win[3], -this.win[0] * c.width / this.win[2], c.height + this.win[1] * c.height / this.win[3]);
    g.globalCompositeOperation = 'lighter';
    const P = new Path2D();
    for (const r of this.near ? this.coast.near : this.coast.wide) { for (let i = 0; i < r.length; i += 2) i ? P.lineTo(r[i], r[i + 1]) : P.moveTo(r[0], r[1]); P.closePath(); }
    g.fillStyle = '#f00'; g.fill(P, 'evenodd');
    g.globalCompositeOperation = 'lighten';
    const I = new Path2D(); this.paths = this.regions.map(r => { const q = new Path2D(); for (const ring of r.rings) { ring.forEach(([x, y], i) => i ? q.lineTo(x, y) : q.moveTo(x, y)); q.closePath(); } I.addPath(q); return q; });
    g.fillStyle = '#ff0'; g.strokeStyle = '#ff0'; g.lineWidth = .06; g.fill(I); g.stroke(I);
    g.setTransform(1, 0, 0, 1, 0, 0);
    this.upload('mask', c);
    this.wetC.width = 320; this.wetC.height = Math.round(320 * h / w);
  }
  upload(name, src) { const gl = this.gl, t = this.tex[name]; gl.activeTexture(gl.TEXTURE0 + t.i); gl.pixelStorei(gl.UNPACK_FLIP_Y_WEBGL, true); gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA, gl.RGBA, gl.UNSIGNED_BYTE, src); gl.pixelStorei(gl.UNPACK_FLIP_Y_WEBGL, false); }
  grid(name, f) { const gl = this.gl, t = this.tex[name]; gl.activeTexture(gl.TEXTURE0 + t.i); gl.texImage2D(gl.TEXTURE_2D, 0, gl.R16F, 96, 48, 0, gl.RED, gl.FLOAT, f); }
  sky(name, f) {                             // rain, u, v, cloud interleaved
    const gl = this.gl, t = this.tex[name], n = 4608, b = this.buf ??= new Float32Array(n * 4);
    for (let i = 0; i < n; i++) { b[4 * i] = f[i]; b[4 * i + 1] = f[n + i]; b[4 * i + 2] = f[2 * n + i]; b[4 * i + 3] = f[3 * n + i]; }
    gl.activeTexture(gl.TEXTURE0 + t.i); gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA16F, 96, 48, 0, gl.RGBA, gl.FLOAT, b);
  }
  wet(v) {
    const c = this.wetC, g = c.getContext('2d', { willReadFrequently: false });
    g.setTransform(1, 0, 0, 1, 0, 0); g.fillStyle = '#000'; g.fillRect(0, 0, c.width, c.height);
    g.setTransform(c.width / this.win[2], 0, 0, -c.height / this.win[3], -this.win[0] * c.width / this.win[2], c.height + this.win[1] * c.height / this.win[3]);
    g.lineWidth = 1.4;
    v.forEach((x, k) => { const q = Math.round(255 * Math.max(0, Math.min(1, x))); g.strokeStyle = `rgb(${q},${q},${q})`; g.stroke(this.paths[k]); });
    v.forEach((x, k) => { const q = Math.round(255 * Math.max(0, Math.min(1, x))); g.fillStyle = `rgb(${q},${q},${q})`; g.fill(this.paths[k]); });
    this.upload('wetness', c);
  }
  draw(time) {
    const gl = this.gl, u = this.u;
    gl.viewport(0, 0, this.canvas.width, this.canvas.height);
    gl.uniform4f(u.win, ...this.win); gl.uniform2f(u.size, this.w, this.h);
    gl.uniform1f(u.time, time); gl.uniform1f(u.mixf, this.mix); gl.uniform1f(u.near, this.near ? 1 : 0); gl.uniform1f(u.storm, this.storm); gl.uniform1f(u.wet0, this.wet0);
    gl.drawArrays(gl.TRIANGLES, 0, 3);
  }
  geo(x, y) { return [this.win[0] + x / this.w * this.win[2], this.win[1] + (1 - y / this.h) * this.win[3]]; }
  at(lon, lat) { return [(lon - this.win[0]) / this.win[2] * this.w, (1 - (lat - this.win[1]) / this.win[3]) * this.h]; }
}
