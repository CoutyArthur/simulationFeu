"use strict";
/* =====================================================================
   main.js — Rendu (volume + particules d'eau), caméra, interface et boucle
   Dépend de : THREE (r128), GrilleEuler (grilleEuler.js), ParticulesEau (particle.js)
   Ordre d'un pas : SPH eau → particules→grille → grille (gaz, combustion, évaporation) → grille→particules
   ===================================================================== */
const grille = new GrilleEuler();
const eau = new ParticulesEau(grille);
const { NX, NY, NZ, N, DX, TAMB } = grille;
const R = { soot: 1.5, mode: 0 };                       // paramètres propres au rendu

/* ---------- Textures 3D alimentées par la grille ---------- */
function creerTexture3D(data) {
  const t = new THREE.DataTexture3D(data, NX, NY, NZ);
  t.format = THREE.RGBAFormat;
  t.type = THREE.UnsignedByteType;
  t.minFilter = THREE.LinearFilter;
  t.magFilter = THREE.LinearFilter;
  t.wrapS = THREE.ClampToEdgeWrapping;
  t.wrapT = THREE.ClampToEdgeWrapping;
  t.wrapR = THREE.ClampToEdgeWrapping;
  t.unpackAlignment = 1;
  return t;
}

const vox = new Uint8Array(N * 4);
const vox2 = new Uint8Array(N * 4);
const tex = creerTexture3D(vox);      // R=T, G=réaction, B=produits/suie, A=carburant
const tex2 = creerTexture3D(vox2);    // R=vapeur, G=eau liquide

function upload() {
  grille.remplirVoxels(vox);
  tex.needsUpdate = true;
  grille.remplirVapeur(vox2);
  tex2.needsUpdate = true;
}

/* ---------- Matériau de ray marching ---------- */
const SZ = new THREE.Vector3(NX * DX, NY * DX, NZ * DX);
const mat = new THREE.ShaderMaterial({
  uniforms: 
  { 
    uVol: { value: tex }, 
    uVol2: { value: tex2 }, 
    uSize: { value: SZ }, 
    uSoot: { value: R.soot }, 
    uMode: { value: 0 } },
    vertexShader:
     `varying vec3 vO; 
      varying vec3 vD;
      void main()
      { 
        vec3 o=(inverse(modelMatrix)*vec4(cameraPosition,1.)).xyz;
        vO=o;
        vD=position-o;
        gl_Position=projectionMatrix*modelViewMatrix*vec4(position,1.);
      }`,
    fragmentShader: 
      `precision highp float;
      precision highp sampler3D;
      uniform sampler3D uVol;
      uniform sampler3D uVol2;
      uniform vec3 uSize;
      uniform float uSoot;
      uniform int uMode;
      varying vec3 vO;
      varying vec3 vD;
      vec3 bb(float t)
      { 
        return vec3(smoothstep(.08,.4,t), smoothstep(.25,.8,t)*.8, smoothstep(.6,1.,t)*.6)*(.4+2.2*t*t);   // corps noir approché
      } 
      void main()
      {
        vec3 d=normalize(vD);
        vec3 inv=1./d;
        vec3 a=(-.5-vO)*inv;
        vec3 b=(.5-vO)*inv;
        vec3 tn=min(a,b);
        vec3 tf=max(a,b);
        float t0=max(max(max(tn.x,tn.y),tn.z),0.);
        float t1=min(min(tf.x,tf.y),tf.z);
        if(t0>=t1) 
          discard;
        const int NS=48;
        float dt=(t1-t0)/float(NS);
        float wl=dt*length(d*uSize);
        float jit=fract(sin(dot(gl_FragCoord.xy,vec2(12.9898,78.233)))*43758.5453);
        vec3 p=vO+d*(t0+dt*jit);
        vec3 col=vec3(0.);
        float tr=1.;
        for(int i=0;i<NS;i++)
        {
          vec4 s=texture(uVol,p+.5);
          vec4 s2=texture(uVol2,p+.5);
          float t=s.r;
          float re=s.g;
          float pr=s.b;
          float st=s2.r;
          vec3 e;
          float sig;
          if(uMode==1)
          { 
            e=vec3(smoothstep(0.,.6,t),smoothstep(.45,1.,t),smoothstep(0.,.25,t)*(1.-smoothstep(.25,.6,t)))*14.;
            sig=t*10.;
          }
          else if(uMode==2)
          { 
            e=vec3(re*14.,s.a*10.,s2.g*10.);
            sig=(re+s.a+s2.g)*8.;
          }
          else 
          {
            float hot=smoothstep(.1,.7,t);
            float soot=pr*uSoot;
            e=re*vec3(.15,.45,1.)*55.;                        // chimiluminescence bleue (CH*)
            e+=bb(t)*soot*hot*28.;                            // suie incandescente
            e+=vec3(.2,.2,.22)*soot*(1.-hot)*2.5;             // fumée froide (diffusion simplifiée)
            e+=vec3(.78,.8,.84)*st*3.5;                       // vapeur d'eau : blanche, diffusante
            sig=soot*5.+st*4.5;
          }
          col+=tr*e*wl;
          tr*=exp(-sig*wl);
          if(tr<.05) 
            break;
          p+=d*dt;
        }
        col=1.-exp(-col*1.3);
        gl_FragColor=vec4(col,1.-tr);
      }`,
  side: THREE.BackSide,
  transparent: true,
  premultipliedAlpha: true,
  depthTest: false,
  depthWrite: false
});

/* ---------- Scène ---------- */
const renderer = new THREE.WebGLRenderer({ antialias: false, powerPreference: "high-performance" });
if (!renderer.capabilities.isWebGL2)
  document.getElementById("err").style.display = "block";
renderer.setPixelRatio(Math.min(devicePixelRatio, 1) * 0.75);   // rendu à 75 % de la résolution
renderer.setSize(innerWidth, innerHeight);
document.body.appendChild(renderer.domElement);
const scene = new THREE.Scene();
scene.background = new THREE.Color(0x0b0c0f);
const camera = new THREE.PerspectiveCamera(45, innerWidth / innerHeight, 0.05, 50);
const vol = new THREE.Mesh(new THREE.BoxGeometry(1, 1, 1), mat);
vol.scale.copy(SZ);
vol.position.y = SZ.y / 2;
vol.renderOrder = 2;
const ped = new THREE.Mesh(new THREE.BoxGeometry(7 * DX, 3 * DX, 7 * DX),
                           new THREE.MeshBasicMaterial({ color: 0x4a4c55 }));
ped.position.y = 1.5 * DX;
const floor = new THREE.Mesh(new THREE.PlaneGeometry(4, 4),
                             new THREE.MeshBasicMaterial({ color: 0x15161a }));
floor.rotation.x = -Math.PI / 2;

/* Particules d'eau : nuage de points mis à jour à chaque pas (repère grille → repère scène : x et z centrés) */
const posAttr = new THREE.BufferAttribute(new Float32Array(eau.cap * 3), 3);
posAttr.setUsage(THREE.DynamicDrawUsage);
const geoEau = new THREE.BufferGeometry();
geoEau.setAttribute("position", posAttr);
geoEau.setDrawRange(0, 0);
const points = new THREE.Points(geoEau, 
                                new THREE.PointsMaterial({ color: 0xa8d0ff,
                                                           size: 0.02,
                                                           sizeAttenuation: true,
                                                           transparent: true,
                                                           opacity: 0.85,
                                                           depthWrite: false 
                                                          }));
points.frustumCulled = false;
points.renderOrder = 1;

function majPoints() 
{
  const a = posAttr.array;
  const ox = SZ.x / 2;
  const oz = SZ.z / 2;
  for (let i = 0; i < eau.nbAliveParticles; i++) 
  { 
    a[3 * i] = eau.px[i] - ox;
    a[3 * i + 1] = eau.py[i];
    a[3 * i + 2] = eau.pz[i] - oz; 
  }
  posAttr.needsUpdate = true;
  geoEau.setDrawRange(0, eau.nbAliveParticles);
}

/* Buse : cylindre orienté selon la vitesse d'éjection */
const buseMesh = new THREE.Mesh(new THREE.CylinderGeometry(0.02, 0.028, 0.14, 12),
                                new THREE.MeshBasicMaterial({ color: 0x6c7080 }));

function majBuseMesh() {
  const p = eau.posBuse;
  const v = eau.velBuse;
  const d = new THREE.Vector3(v.x, v.y, v.z).normalize();
  buseMesh.quaternion.setFromUnitVectors(new THREE.Vector3(0, 1, 0), d);
  buseMesh.position.set(p.x - SZ.x / 2 - d.x * 0.07,
                        p.y - d.y * 0.07,
                        p.z - SZ.z / 2 - d.z * 0.07);
}

majBuseMesh();
scene.add(floor, ped, buseMesh, points, vol);

/* ---------- Caméra orbitale minimale (glisser = tourner, molette = zoom) ---------- */
let az = 0.6;
let el = 0.25
let dist = 2.9;
const tgt = new THREE.Vector3(0, 0.55, 0);

function majCamera() {
  camera.position.set(tgt.x + dist * Math.cos(el) * Math.sin(az),
                      tgt.y + dist * Math.sin(el),
                      tgt.z + dist * Math.cos(el) * Math.cos(az));
  camera.lookAt(tgt);
}

let drag = false;
let lx = 0;
let ly = 0;
const cv = renderer.domElement;
cv.addEventListener("pointerdown", e => { 
                                          drag = true;
                                          lx = e.clientX;
                                          ly = e.clientY;
                                          cv.setPointerCapture(e.pointerId);
                                        });
cv.addEventListener("pointerup", () => drag = false);
cv.addEventListener("pointermove", e => {
                                          if (!drag) return;
                                          az -= (e.clientX - lx) * 0.006;
                                          el = Math.max(-0.1, Math.min(1.4, el + (e.clientY - ly) * 0.006));
                                          lx = e.clientX;
                                          ly = e.clientY;
                                        });
cv.addEventListener("wheel", e => { 
                                    e.preventDefault();
                                    dist = Math.max(1.2, Math.min(7, dist * (1 + e.deltaY * 0.001)));
                                  }, { passive: false });
addEventListener("resize", () => { 
                                    renderer.setSize(innerWidth, innerHeight);
                                    camera.aspect = innerWidth / innerHeight;
                                    camera.updateProjectionMatrix();
                                  });

/* ---------- Interface ---------- */
const fmt = {
  fuel: v => (+v).toFixed(2),
  phi: v => (+v).toFixed(2),
  o2: v => (+v).toFixed(1) + " %",
  rad: v => (+v).toFixed(1),
  soot: v => (+v).toFixed(2),
  debit: v => v + " /pas",
  depl: v => (+v).toFixed(2)
};
for (const k of Object.keys(fmt)) 
{
  const input = document.getElementById(k);
  const out = document.getElementById("v_" + k);
  const maj = () => {
                      if (k == "o2") 
                        grille.P.o2 = input.value / 100;
                      else if (k == "soot") 
                        R.soot = +input.value;
                      else if (k == "debit") 
                        eau.buse.debit = +input.value;
                      else 
                        grille.P[k] = +input.value;                      // fuel, phi, rad, depl
                      out.textContent = fmt[k](input.value);
                      mat.uniforms.uSoot.value = R.soot;
                    };
  input.addEventListener("input", maj); maj();
}
const hist = [];
document.getElementById("mode").onchange = e => { 
                                                  R.mode = +e.target.value;
                                                  mat.uniforms.uMode.value = R.mode;
                                                };
document.getElementById("buse").onchange = e => { 
                                                  eau.buse.type = e.target.value;
                                                  eau.majBuse();
                                                  majBuseMesh();
                                                };
document.getElementById("cible").onchange = e => { 
                                                    eau.buse.cible = e.target.value;
                                                    eau.majBuse();
                                                    majBuseMesh();
                                                  };
document.getElementById("eau").onclick = e => { 
                                                eau.buse.actif = !eau.buse.actif;
                                                e.target.textContent = "Eau : " + (eau.buse.actif ? "ON" : "OFF");
                                              };
let paused = false;
document.getElementById("ign").onclick = () => grille.allumer();
document.getElementById("pause").onclick = e => { 
                                                  paused = !paused;
                                                  e.target.textContent = paused ? "Reprendre" : "Pause";
                                                };
document.getElementById("reset").onclick = () => { 
                                                    grille.reset();
                                                    eau.reset();
                                                    hist.length = 0;
                                                    majPoints();
                                                    upload();
                                                    afficherStats();
                                                  };

const hud = document.getElementById("hud");
const ch = document.getElementById("chart");
const cx = ch.getContext("2d");

function afficherStats() {
  const s = grille.stats();
  hist.push(s.tMoy);
  if (hist.length > 600) 
    hist.shift();
  hud.textContent = `t = ${grille.simTime.toFixed(1)} s\n
                     T max  ${s.tMax.toFixed(0)} K\n
                     T moy  ${s.tMoy.toFixed(1)} K\n
                     ΣY_fuel ${s.fuel.toFixed(4)}\n
                     ΣY_O2   ${s.o2.toFixed(4)}\n` +
                    `Eau : ${eau.nbAliveParticles} part. (${(eau.masseTotale() * 1000).toFixed(1)} g)\n
                    Évaporé ${(s.vap * 1000).toFixed(2)} g`;
  cx.clearRect(0, 0, ch.width, ch.height);
  cx.strokeStyle = "#e8591a";
  cx.lineWidth = 2;
  cx.beginPath();
  const lo = TAMB;
  const hi = Math.max(400, ...hist);
  hist.forEach((h, i) => {
                            const x = i / 600 * ch.width;
                            const y = ch.height - 4 - (h - lo) / (hi - lo) * (ch.height - 8);
                            i ? cx.lineTo(x, y) : cx.moveTo(x, y);
  });
  cx.stroke();
}

/* ---------- Boucle principale ---------- */
majCamera();
let last = performance.now();
let acc = 0;
let fr = 0;

function boucle(now) {
  requestAnimationFrame(boucle);
  acc += Math.min((now - last) / 1000, 0.05);
  last = now;
  let n = 0;
  if (!paused && acc >= grille.DT)
  {
    eau.step();            // 1) SPH : émission, gravité, traînée du gaz, viscosité, double densité
    eau.versGrille();      // 2) masse, température et vitesse du liquide échantillonnées sur la grille
    grille.step();         // 3) gaz : combustion, diffusion, évaporation, projection, advection
    eau.depuisGrille();    // 4) masse évaporée et température reportées sur les particules
    acc = Math.min(acc - grille.DT, grille.DT);
    n = 1;           // 1 pas max/frame
  }
  if (paused) 
    acc = 0;
  if (n) 
  { 
    upload();
    majPoints();
    if (++fr % 8 == 0)
      afficherStats(); 
  }
  majCamera();
  renderer.render(scene, camera);
}
requestAnimationFrame(boucle);