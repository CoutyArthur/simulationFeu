"use strict";
/* =====================================================================
   particle.js — Eau lagrangienne (étape 4 du plan)
   - SPH de Clavet, Beaudoin & Poulin (2005) : pseudo-densité, densité proche,
     relaxation à double densité, viscosité par impulsions (ressorts non repris)
   - Recherche de voisinage par grille uniforme de cellule hs (comptage + tri)
   - Transferts particules ↔ grille avec poids linéaires w = 1 − r/h normalisés
   Positions en mètres, repère de la grille : x∈[0,areaX], y∈[0,areaY] (haut), z∈[0,areaZ].
   ===================================================================== */
class ParticulesEau {
  constructor(grille, cap = 3000) {
    const g = grille;
    this.g = g;
    this.cap = cap;
    this.nbAliveParticles = 0;                               //Nombre de particules en vie
    const f = () => new Float32Array(cap);
    this.px = f();                            //Position
    this.py = f();
    this.pz = f();                 
    this.vx = f();                            //Vitesse
    this.vy = f();
    this.vz = f();                 
    this.ox = f();                            //Position precedente (Clavet : v = (x − x_prev)/Δt)
    this.oy = f();
    this.oz = f();                 
    this.T = f();                             //Temperature
    this.m = f();                             //Masse
    this.vie = f();                           //Duree de vie restante
    this.rho = f();                           //Pseudo-densite
    this.rhoNear = f();                          //Densité proche
    this.arrs = [this.px,
                this.py,
                this.pz,
                this.vx,
                this.vy,
                this.vz,
                this.ox,
                this.oy,
                this.oz,
                this.T,
                this.m,
                this.vie,
                this.rho,
                this.rhoNear];

    // Paramètres SPH (unités SI, Δt = 1/60 s)
    this.hs = 0.05;                           //Rayon de lissage hs
    this.k = 12;                              //Raideur
    this.kNear = 24;                          //Raideur proche
    this.rhoRepos = 2.5;                          //Pseudo-densité au repos
    this.sigma = 0;                           //Viscosité linéaire
    this.beta = 0.4;                          //Viscosité quadratique
    this.m0 = 2e-4;                           //Masse d'une particule (kg)
    this.vieMax = 6;                          //Duree de vie max

    this.areaX = g.NX * g.DX;                    //Taille du domaine (m)
    this.areaY = g.NY * g.DX;
    this.areaZ = g.NZ * g.DX;
    this.ped = {                              //Pose piedestal
                  x0: (g.CX - 3) * g.DX,
                  x1: (g.CX + 4) * g.DX,
                  z0: (g.CZ - 3) * g.DX,
                  z1: (g.CZ + 4) * g.DX,
                  y1: 3 * g.DX 
                };

    // Grille uniforme de voisinage (cellule = hs)
    this.hx = Math.ceil(this.areaX / this.hs);     //Nombre de cellules par axe
    this.hy = Math.ceil(this.areaY / this.hs);
    this.hz = Math.ceil(this.areaZ / this.hs);
    const nc = this.hx * this.hy * this.hz;     //Nombre total de cellules
    this.cellDebut = new Int32Array(nc + 1);    //Pour chaque cellule, l’indice où commencent ses particules dans ordre
    this.cellCurseur = new Int32Array(nc + 1);  //Curseur pour ordre
    this.ordre = new Int32Array(cap);           //Indices des particules triés par cellule
    this.nbIndex = new Int32Array(160);         //Indices des voisins de la particule courante
    this.nbDist = new Float32Array(160);        //Distance entre les voisins et la particule courante
    this.weightIndex = new Int32Array(64);      //Indices des cellules de la grille de gaz touchées par une particule
    this.weightNorm = new Float32Array(64);     //Le poids de particules par cellule
    this.vg = new Float32Array(3);              //Vitesse du gaz interpolee a la position de la particule

    // Buse
    this.buse = {                                   
                  actif: false, 
                  type: "spray",
                  cible: "base",
                  debit: 12                   //Debit : particules par pas
                };   
    this.cumul = 0;                           //Accumulateur du débit
    this.posBuse = { x: 0, y: 0, z: 0 };
    this.velBuse = { x: 0, y: 0, z: 0 };
    this.majBuse();
  }

  reset() 
  { 
    this.nbAliveParticles = 0;
    this.cumul = 0; 
  }

  // Recalcule la position et la vitesse d'éjection selon le type de buse et la cible visée.
  // Le spray disperse les gouttes, les traîne davantage et échange plus de chaleur avec le gaz (kdc). 
  majBuse() {
    const g = this.g;
    const b = this.buse;
    const spray = b.type == "spray";                  //Choix du type : spray ou jet laminare
    this.velocity = spray ? 3.4 : 7;                  //m/s
    this.dispersion = spray ? 0.2 : 0.03;             //Ecart relatif de vitesse (cône)
    this.radius = spray ? 0.03 : 0.015;               //Rayon de la section d'ejection (m)
    this.drag = spray ? 2.0 : 0.3;                    //Trainee du gaz sur l'eau (1/s)
    g.P.kdc = spray ? 20 : 3;                         //Echange thermique goutte<->gaz (1/s)
    const cx = (g.CX + 0.5) * g.DX;                   //Position x du centre du bruleur
    const cz = (g.CZ + 0.5) * g.DX;                   //Position z du centre du bruleur
    const yc = b.cible == "haut" ? 0.6 : 0.22;        //Hauteur visee par la buse
    const D = 0.42;                                   //Distance horizontal entre la buse et le bruleur
    const ny = yc + 0.10;                             //Position y de la buse
    const t = D / this.velocity;
    this.posBuse = { 
                      x: cx + D, 
                      y: ny, 
                      z: cz 
                    };
    this.velBuse = {                                          // tir balistique (compense la gravité)
                      x: -this.velocity,
                      y: (yc - ny) / t + 0.5 * 9.81 * t, 
                      z: 0 
                    };   
  }

  emettre() 
  {
    const b = this.buse
    const g = this.g;
    if (!b.actif) 
      return;
    this.cumul += b.debit;
    const r = this.radius
    const s = this.velocity * this.dispersion                       //Amplitude du bruit sur la vitesse d’éjection
    const rnd = () => Math.random() * 2 - 1;
    while (this.cumul >= 1 && this.nbAliveParticles < this.cap)
    {
      this.cumul -= 1;
      const i = this.nbAliveParticles++;
      this.px[i] = this.posBuse.x;                                  //Pose nouvelle particule
      this.py[i] = this.posBuse.y + r * rnd();
      this.pz[i] = this.posBuse.z + r * rnd();
      this.vx[i] = this.velBuse.x + s * rnd();                      //Vitesse nouvelle particule
      this.vy[i] = this.velBuse.y + s * rnd();
      this.vz[i] = this.velBuse.z + s * rnd();
      this.ox[i] = this.px[i];                                      //Initialisation pour ancienne position de la particule
      this.oy[i] = this.py[i];
      this.oz[i] = this.pz[i];
      this.T[i] = g.TAMB;                                           //Temperature particule
      this.m[i] = this.m0;                                          //Masse particule
      this.vie[i] = this.vieMax;
    }
    if (this.cumul >= 1) 
      this.cumul = 0;                                               // capacité atteinte
  }

  /* ------------------ Recherche de voisinage (grille uniforme triée) ------------------ */
  _trieParCellule() {
    const { nbAliveParticles, px, py, pz, hs, hx, hy, hz, cellDebut, cellCurseur, ordre } = this;
    const nbCell = hx * hy * hz;
    cellDebut.fill(0);
    for (let indexParticules = 0; indexParticules < nbAliveParticles; indexParticules++)
    {
      const indexCell = this._cell(px[indexParticules], py[indexParticules], pz[indexParticules]);
      cellDebut[indexCell + 1]++;                                                                   //si une particule est dans cette cellule, on incrémente le compteur de la suivante
    }
    for (let indexCell = 0; indexCell < nbCell; indexCell++)
    { 
      cellDebut[indexCell + 1] += cellDebut[indexCell];                                             //cellule de départ = compteur de la cellule 
    } 
    cellCurseur.set(cellDebut);
    for (let indexParticules = 0; indexParticules < nbAliveParticles; indexParticules++)
    {
      ordre[cellCurseur[this._cell(px[indexParticules], py[indexParticules], pz[indexParticules])]++] = indexParticules;    //trie des particules
    }
  }
  _cell(x, y, z) {
    const hs = this.hs;
    const i = Math.min(this.hx - 1, Math.max(0, Math.floor(x / hs)));
    const j = Math.min(this.hy - 1, Math.max(0, Math.floor(y / hs)));
    const k = Math.min(this.hz - 1, Math.max(0, Math.floor(z / hs)));
    return i + this.hx * (j + this.hy * k);
  }
  /* Remplit nbIndex / nbDist avec les voisins j ≠ i à distance < hs ; renvoie leur nombre */
  _voisins(i) {
    const { px, py, pz, hs, hx, hy, hz, cellDebut, ordre, nbIndex, nbDist } = this;
    const x = px[i];
    const y = py[i];
    const z = pz[i];
    const h2 = hs * hs;
    const cx = Math.min(hx - 1, Math.max(0, Math.floor(x / hs)));
    const cy = Math.min(hy - 1, Math.max(0, Math.floor(y / hs)));
    const cz = Math.min(hz - 1, Math.max(0, Math.floor(z / hs)));
    let cnt = 0;
    for (let dz = -1; dz <= 1; dz++)                                    //Voisins sur z
    { 
      const neighbourZ = cz + dz;
      if (neighbourZ < 0 || neighbourZ >= hz)
        continue;
      for (let dy = -1; dy <= 1; dy++)                                  //Voisins sur y
      { 
        const nbeighbourY = cy + dy;
        if (nbeighbourY < 0 || nbeighbourY >= hy)
          continue;
        for (let dx = -1; dx <= 1; dx++)                                //Voisins sur x
        { 
          const neighbourX = cx + dx;
          if (neighbourX < 0 || neighbourX >= hx)
            continue;
          const cell = neighbourX + hx * (nbeighbourY + hy * neighbourZ);
          for (let testParticule = cellDebut[cell]; testParticule < cellDebut[cell + 1]; testParticule++)         //Toutes les particules sur la cellule teste
          {
            const j = ordre[testParticule];
            if (j == i) 
              continue;
            const ex = px[j] - x;
            const ey = py[j] - y;
            const ez = pz[j] - z;
            const r2 = ex * ex + ey * ey + ez * ez;                     //Distance au carre entre la particule courante et la particule teste
            if (r2 < h2)                                                //Si assez proche :
            {
               nbIndex[cnt] = j;                                        //Ajout dans la liste d'index
               nbDist[cnt] = Math.sqrt(r2);                             //Ajout de la reel disatnce entre les deux pa rticules
               if (++cnt >= 160)                                        //Nombre de voisin max
                return cnt; 
            }
          }
        }
      }
    }
    return cnt;
  }

  /* ------------------ Un pas SPH (algorithme de Clavet) ------------------ */
  step() {
    const g = this.g;
    const dt = g.DT;
    const dt2 = dt * dt;
    this.emettre();
    const nbParticles = this.nbAliveParticles; 
    if (!nbParticles) 
      return;
    const { px, py, pz, vx, vy, vz, ox, oy, oz, hs, vg, nbIndex, nbDist, rho, rhoNear } = this;

    //Gravite et traînee du gaz (couplage gaz -> eau)
    for (let i = 0; i < nbParticles; i++)
    {
      g.echantillonnerVitesse(px[i], py[i], pz[i], vg);
      vx[i] += dt * this.drag * (vg[0] - vx[i]);
      vy[i] += dt * (this.drag * (vg[1] - vy[i]) - 9.81);
      vz[i] += dt * this.drag * (vg[2] - vz[i]);
    }

    //Viscosité par impulsions (une fois par paire, i < j)
    this._trieParCellule();
    for (let i = 0; i < nbParticles; i++) {
      const nbNeighbour = this._voisins(i);
      for (let t = 0; t < nbNeighbour; t++) {
        const j = nbIndex[t];
        if (j < i)
          continue;
        const r = nbDist[t];
        if (r < 1e-6)
          continue;
        const ex = (px[j] - px[i]) / r;
        const ey = (py[j] - py[i]) / r;
        const ez = (pz[j] - pz[i]) / r;
        const u = (vx[i] - vx[j]) * ex + (vy[i] - vy[j]) * ey + (vz[i] - vz[j]) * ez;   // vitesse relative des particules
        if (u > 0) {
          const I = dt * (1 - r / hs) * (this.sigma * u + this.beta * u * u) * 0.5;
          vx[i] -= I * ex;
          vy[i] -= I * ey;
          vz[i] -= I * ez;
          vx[j] += I * ex;
          vy[j] += I * ey;
          vz[j] += I * ez;
        }
      }
    }

    //Déplacement vers la position prédite x + dt.v
    for (let i = 0; i < nbParticles; i++)
    {
      ox[i] = px[i];                              //Sauvegarde de la position precedente
      oy[i] = py[i];
      oz[i] = pz[i];
      px[i] += dt * vx[i];                        //Nouvelle position predite
      py[i] += dt * vy[i];
      pz[i] += dt * vz[i];
    }

    //Relaxation à double densité
    this._trieParCellule();
    for (let i = 0; i < nbParticles; i++)
    {                                                  
      const nbNeighbour = this._voisins(i);
      let r1 = 0;
      let r2 = 0;
      for (let t = 0; t < nbNeighbour; t++) 
      { 
        const q = 1 - nbDist[t] / hs;
        r1 += q * q;                              //Pseudo-densite rho = somme(1−q) au carre
        r2 += q * q * q;                          //Densite proche rhoNear = somme(1−q) au cube
      }
      rho[i] = r1;
      rhoNear[i] = r2;
    }
    const Dmax = 0.2 * hs;                        //Plafond de deplacement par paire (stabilite)
    for (let i = 0; i < nbParticles; i++) 
    {
      let P = this.k * (rho[i] - this.rhoRepos);
      if (P < 0)
         P *= 0.1;                                // cohesion faible (tension de surface)
      const Pnear = this.kNear * rhoNear[i];
      const nbNeighbour = this._voisins(i);
      let shiftx = 0;
      let shifty = 0;
      let shiftz = 0;
      for (let t = 0; t < nbNeighbour; t++) 
      {
        const j = nbIndex[t];
        const neighbourDist = nbDist[t];
        const relativeDist = neighbourDist / hs;
        let D = dt2 * (P * (1 - relativeDist) +                   //Amplitude du deplacement de la paire
                Pnear * (1 - relativeDist) * (1 - relativeDist));
        D = Math.max(-Dmax, Math.min(Dmax, D));
        let ex;                                                   //Vecteur normalise de i vers j                  
        let ey;
        let ez;
        if (neighbourDist > 1e-6)                                 //Cas normal pour creer le vecteur unitaire
        { 
          ex = (px[j] - px[i]) / neighbourDist;
          ey = (py[j] - py[i]) / neighbourDist;
          ez = (pz[j] - pz[i]) / neighbourDist;
        }
        else                                                      //Cas pour eviter la division par zero
        {
          ex = Math.random() - .5;
          ey = Math.random() - .5;
          ez = Math.random() - .5;
          const l = Math.hypot(ex, ey, ez) || 1;
          ex /= l;
          ey /= l;
          ez /= l; 
        }                                                         
        px[j] += 0.5 * D * ex;                                    //Deplacement des particules voisines
        py[j] += 0.5 * D * ey;
        pz[j] += 0.5 * D * ez;
        shiftx -= 0.5 * D * ex;                                   //Accumulation de deplacement de la particule courante
        shifty -= 0.5 * D * ey;
        shiftz -= 0.5 * D * ez;
      }
      px[i] += shiftx;
      py[i] += shifty; 
      pz[i] += shiftz;
    }

    //Collisions : domaine (sortie = disparition), sol (durée de vie raccourcie), piédestal
    const { areaX, areaY, areaZ, ped } = this;
    for (let i = 0; i < nbParticles; i++) 
    {
      const x = px[i];
      const y = py[i];
      const z = pz[i];
      if (x < 0 || x > areaX || z < 0 || z > areaZ || y > areaY)        //Verification si toujours dans l'aire de simulation 
      { 
        this.vie[i] = 0; 
        continue; 
      }
      if (y < 0)                                                        //Contact avec le sol -> limitation en y et duree de vie reduite
      {
        py[i] = 0;                                                      
        this.vie[i] = Math.min(this.vie[i], 0.8);
      }
      if (x > ped.x0 && x < ped.x1 && z > ped.z0 && z < ped.z1 && y < ped.y1)       //Contact avec piedestal -> bloquer a sa surface
      {
        const d = [x - ped.x0, ped.x1 - x, z - ped.z0, ped.z1 - z, ped.y1 - y];
        let m = 0; 
        for (let q = 1; q < 5; q++) 
          if (d[q] < d[m]) m = q;
        if (m == 0)
          px[i] = ped.x0;
        else if (m == 1)
          px[i] = ped.x1;
        else if (m == 2)
          pz[i] = ped.z0;
        else if (m == 3)
          pz[i] = ped.z1;
        else 
          py[i] = ped.y1;
      }
    }

    //Vitesse recalculée v = (x − x_prev)/dt, durée de vie
    for (let i = 0; i < nbParticles; i++)
    {
      vx[i] = (px[i] - ox[i]) / dt;                                   //Vecteur vitesse calcule avec l'ancienne et la nouvelle position de la particule
      vy[i] = (py[i] - oy[i]) / dt;
      vz[i] = (pz[i] - oz[i]) / dt;
      const normalVelocityVector = Math.hypot(vx[i], vy[i], vz[i]);
      if (normalVelocityVector > 15)                                  //Vitese limitee a 15 m/s
      {
        const k = 15 / normalVelocityVector;
        vx[i] *= k;
        vy[i] *= k;
        vz[i] *= k;
      }
      this.vie[i] -= dt;
    }
    this._clearDeadParticles();
  }

  /* ------------------ Transferts particules <=> grille ------------------ */

  _cellules(i)
  {
    const g = this.g;
    const { NX, NY, NZ, DX, solid } = g;
    const { weightIndex, weightNorm } = this;
    const gx = this.px[i] / DX - 0.5;                           //Position de la particule dansla grille
    const gy = this.py[i] / DX - 0.5;
    const gz = this.pz[i] / DX - 0.5;
    const x0 = Math.floor(gx) - 1;
    const y0 = Math.floor(gy) - 1;
    const z0 = Math.floor(gz) - 1;
    let cellCount = 0;
    let weightSum = 0;
    for (let zCell = z0; zCell < z0 + 4; zCell++)                             //Parcours du carre 4*4 autour de la cellule ou est le centre de la particule
    { 
      if (zCell < 0 || zCell >= NZ)
        continue;
      for (let yCell = y0; yCell < y0 + 4; yCell++)
      { 
          if (yCell < 0 || yCell >= NY)
            continue;
        for (let xCell = x0; xCell < x0 + 4; xCell++)
        { 
          if (xCell < 0 || xCell >= NX)
            continue;
          const currentCell = xCell + NX * (yCell + NY * zCell);
          if (solid[currentCell])
            continue;
          const cellDist = Math.hypot(gx - xCell, gy - yCell, gz - zCell);
          const weight = 1 - cellDist / 1.5;                                  //Poids de la particule par cellule
          if (weight <= 0)
            continue;
          weightIndex[cellCount] = currentCell;
          weightNorm[cellCount] = weight;
          weightSum += weight;
          cellCount++;
        }
      }
    }
    if (weightSum > 0)
    {
      for (let t = 0; t < cellCount; t++){
        weightNorm[t] /= weightSum;
      }
    }
    else 
      cellCount = 0;
    return cellCount;
  }

  //Particules -> grille : masse, température (pondérée par la masse) et vitesse moyenne du liquide par cellule
  versGrille() {
    const g = this.g;
    const { N, liqM, liqT, liqV_x, liqV_y, liqV_z } = g;
    const { weightIndex, weightNorm } = this;
    liqM.fill(0);
    liqT.fill(0);
    liqV_x.fill(0);
    liqV_y.fill(0);
    liqV_z.fill(0);
    for (let i = 0; i < this.nbAliveParticles; i++)
    {
      const cellCount = this._cellules(i);
      const currentM = this.m[i];
      for (let t = 0; t < cellCount; t++)
      {
        const cell = weightIndex[t];
        const particleWeight = currentM * weightNorm[t];
        liqM[cell] += particleWeight;                           //Masse de liquide dans la cellule    
        liqT[cell] += particleWeight * this.T[i];               //Temperature du au particule par cellule
        liqV_x[cell] += particleWeight * this.vx[i];            //Transposition de la vitesse de la particule
        liqV_y[cell] += particleWeight * this.vy[i];
        liqV_z[cell] += particleWeight * this.vz[i];
      }
    }
    for (let cellIndex = 0; cellIndex < N; cellIndex++)         //Normalisation des poids
    {
      const M = liqM[cellIndex];
      if (M > 1e-12)
      {
        liqT[cellIndex] /= M;
        liqV_x[cellIndex] /= M;
        liqV_y[cellIndex] /= M;
        liqV_z[cellIndex] /= M;
      }
    }
  }

  //retour depuis la grille pour gerer l'evaporation
  depuisGrille() {
    const g = this.g;
    const { liqR, liqDT } = g;
    const { weightIndex, weightNorm } = this;
    for (let i = 0; i < this.nbAliveParticles; i++)
    {
      const cellCount = this._cellules(i);
      if (!cellCount)
        continue;
      let r = 0;
      let dT = 0;
      for (let t = 0; t < cellCount; t++)                     //Recuperation de la masse et de la temperature de la particule apres evaporation
      {
         r += weightNorm[t] * liqR[weightIndex[t]];
         dT += weightNorm[t] * liqDT[weightIndex[t]];
      }
      this.m[i] *= r;
      this.T[i] += dT;
      if (this.m[i] < 0.03 * this.m0)                         //Plus de masse : la particule disparaît
        this.vie[i] = 0;           
    }
    this._clearDeadParticles();
  }

  _clearDeadParticles() {
    let i = 0;
    while (i < this.nbAliveParticles)
    {
      if (this.vie[i] > 0)
      { 
        i++;
        continue;
      }
      const l = --this.nbAliveParticles;
      if (i !== l)
      {
        for (const a of this.arrs) 
        {
          a[i] = a[l];
        }
      }
    }
  }

  masseTotale() 
  { 
    let s = 0;
    for (let i = 0; i < this.nbAliveParticles; i++)
    {
      s += this.m[i];
    }
    return s; 
  }
}
