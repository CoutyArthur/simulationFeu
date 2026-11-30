"use strict";

class GrilleEuler {
  constructor(nx = 28, ny = 44, nz = 28, dx = 0.04) 
  {
    this.NX = nx;            //Nombre de cellule en x
    this.NY = ny;            //Nombre de cellule en y
    this.NZ = nz;            //Nombre de cellule en z
    this.N = nx * ny * nz;   //Nombre de cellule total
    this.DX = dx;            //Distance en metre d'une unite x
    this.DT = 1 / 60;        //Pas de temps en secondes

    // Constantes physiques
    this.TAMB = 300;          //Temperature ambiante
    this.TMAX = 2300;         //Temperature max
    this.TIGN = 650;          //Temperature du seuil d'allumage
    this.A_ARR = 8e4;         //Taux d'arrhenius
    this.TA = 9000;           //Temperature activation de combustion
    this.HEAT = 45000;        //chaleur libéré par fuel brule
    this.YO_AIR = 0.233;      //fraction massique de l'oxygene
    this.RADC = 80;           //Coefficient du rayonnement
    this.KD = 0.02;           //Coefficient de diffusion
    this.JAC = 16;            //iterations de Jacobi

    // Paramètres réglables depuis l'interface
    this.P = { fuel: 0.6, phi: 1, o2: this.YO_AIR, rad: 1.5, kdc : 20, depl: 0.15 };

    this.CX = nx/2;                                        //Centre du brûleur
    this.CZ = nz/2;                        
    const mk = () => new Float32Array(this.N);
    this.A = [0, 1, 2, 3, 4, 5, 6, 7].map(mk);                  //Champs courants vitesse_x, vitesse_y, vitesse_z, température, fraction massique méthane, fraction massique oxygène, fraction massique produits de combustion, vapeur
    this.B = [0, 1, 2, 3, 4, 5, 6, 7].map(mk);                  //Tampons d'advection
    this.react = mk();
    // Eau (échantillonnée depuis les particules par ParticulesEau.versGrille)
    this.TB = 373;                                              //Temperature ebullition eau
    this.CPL = 4186;                                            //Capacité thermique du liquide
    this.LV = 2.26e6;                                           //Energie a fournir pour vaporiser 1 kg d’eau
    this.CPG = 1100;                                            //Capacite thermique du gaz chaud
    this.PAMB = 101325;                                         //Pression ambiante
    this.MREF = 4e-4;                                           // Masse d'eau de reference par cellule (kg)
    this.liqM = mk();                                           // Masse (kg) du liquide par cellule
    this.liqT = mk();                                           // Température du liquide par cellule
    this.liqV_x = mk();                                         // Vitesse moyenne du liquide
    this.liqV_y = mk();
    this.liqV_z = mk();        
    this.liqR = mk();                                           //Ratio de masse restante après evaporation
    this.liqDT = mk();                                          //Variation de temperature du liquide
    this.vapTotal = 0;                                          //Masse totale évaporée (kg)
    this.div = mk();                                            //Divergence
    this.tmp = mk();
    this.pa = mk();                                             //Pression (Jacobi)
    this.pb = mk();                        
    this.solid = new Uint8Array(this.N);                        //Cellule solide (piedestal)
    this.igniteT = 0; 
    this.simTime = 0;

    // Piédestal du brûleur (obstacle voxel)
    for (let k = this.CZ - 3; k <= this.CZ + 3; k++)
    {
      for (let i = this.CX - 3; i <= this.CX + 3; i++)
      {
        for (let j = 0; j < 3; j++) 
        {
          this.solid[this.idx(i, j, k)] = 1;
        }
      }
    }

    this._construireVoisinage();
    this.reset();
  }

  idx(x, y, z) { return x + this.NX * (y + this.NY * z); }     //calcul la bonne cellule

  // Voisinage précalculé : -1 = frontière ouverte (p = 0), c = paroi (Neumann) 
  _construireVoisinage() {
    const { NX, NY, NZ, solid } = this;
    const idx = (x, y, z) => x + NX * (y + NY * z);
    const nb = [0, 1, 2, 3, 4, 5].map(() => new Int32Array(this.N));   //voisins de la cellule
    const fluid = []
    const border = [];
    for (let z = 0; z < NZ; z++) 
    {
      for (let y = 0; y < NY; y++) 
      {
        for (let x = 0; x < NX; x++) 
        {
          const currentCell = idx(x, y, z);
          if (solid[currentCell]) 
            continue;
          fluid.push(currentCell);
          const q = (ok, n, wall) => ok ? (solid[n] ? currentCell : n) : (wall ? currentCell : -1);
          nb[0][currentCell] = q(x > 0, currentCell - 1, false);
          nb[1][currentCell] = q(x < NX - 1, currentCell + 1, false);
          nb[2][currentCell] = q(y > 0, currentCell - NX, true);                //Pour y<0 => mur
          nb[3][currentCell] = q(y < NY - 1, currentCell + NX, false);   
          nb[4][currentCell] = q(z > 0, currentCell - NX * NY, false); 
          nb[5][currentCell] = q(z < NZ - 1, currentCell + NX * NY, false);
          if (x == 0 || x == NX - 1 || z == 0 || z == NZ - 1 || y == NY - 1) 
            border.push(currentCell);
        }
      }
    }
    this.nb = nb;
    [this.N0, this.N1, this.N2, this.N3, this.N4, this.N5] = nb;   // accès directs
    this.FL = Int32Array.from(fluid); 
    this.BD = Int32Array.from(border);
  }

  reset() {
    for (const champs of this.A) 
      champs.fill(0);
    this.A[3].fill(this.TAMB); 
    this.A[5].fill(this.P.o2);
    this.react.fill(0); 
    this.pa.fill(0); 
    this.pb.fill(0);
    this.liqM.fill(0);
    this.liqT.fill(0);
    this.liqV_x.fill(0);
    this.liqV_y.fill(0);
    this.liqV_z.fill(0);
    this.vapTotal = 0;
    this.simTime = 0; 
    this.igniteT = 1.5;
  }

  allumer() { this.igniteT = 1.5; }

  /* ------------------ Un pas de simulation ------------------ */
  step() {
    const { NX, NY, DT, TAMB, TMAX, TIGN, A_ARR, TA, HEAT, RADC, KD, P, CX, CZ, FL, BD, react, tmp, N0, N1, N2, N3, N4, N5 } = this;
    const idx = (x, y, z) => x + NX * (y + NY * z);
    const [v_x, v_y, v_z, T, yf, yo, yp, yv] = this.A;

    // Sources : émetteur de combustible + étincelle d'allumage
    for (let z = CZ - 2; z <= CZ + 2; z++) 
    {
      for (let x = CX - 2; x <= CX + 2; x++) 
      {
        for (let y = 3; y <= 4; y++) 
        {
          const currentCell = idx(x, y, z);
          yf[currentCell] = P.fuel; 
          yo[currentCell] = 0; 
          yp[currentCell] = 0; 
          yv[currentCell] = 0;
          T[currentCell] = TAMB;
          v_y[currentCell] = 0.8 + 0.3 * Math.random(); 
          v_x[currentCell] = (Math.random() - .5) * .12; 
          v_z[currentCell] = (Math.random() - .5) * .12;
        }
      }
    }
    if (this.igniteT > 0) 
    {
      this.igniteT -= DT;
      for (let z = CZ - 2; z <= CZ + 2; z++) 
      {
        for (let x = CX - 2; x <= CX + 2; x++) 
        {
          for (let y = 5; y <= 6; y++) {
            const currentCellTemp = idx(x, y, z); 
            if (T[currentCellTemp] < 1300) 
              T[currentCellTemp] = 1300;
          }
        }
      }
    }

    // Flottabilité de Boussinesq : v += g(1 − Tamb/T)
    for (let n = 0; n < FL.length; n++) 
    { 
      const currentCellFluid = FL[n]; 
      v_y[currentCellFluid] += DT * 9.81 * (1 - TAMB / Math.max(T[currentCellFluid], TAMB));
    }

    // Combustion : Arrhenius + seuil, consommation des espèces, chaleur Jc pondérée par φ
    for (let n = 0; n < FL.length; n++) {
      const currentCellFluid = FL[n];
      const Temperature = T[currentCellFluid];
      const fuel = yf[currentCellFluid];
      const o2 = yo[currentCellFluid]; 
      let r = 0;
      if (Temperature > TIGN && fuel > 1e-4 && o2 > 1e-4) 
      {
        const rate = A_ARR * Math.exp(-TA / Temperature) * fuel * o2;          // v_c = A·exp(−Ea/RT)·c_f^a·c_o^b (a=b=1)
        const wv = Math.min(rate * DT, fuel, o2 / 4);                 // CH4 + 2 O2 → produits : 1 : 4 : 5 en masse
        yf[currentCellFluid] = fuel - wv; 
        yo[currentCellFluid] = o2 - 4 * wv; 
        yp[currentCellFluid] += 5 * wv;
        T[currentCellFluid] = Math.min(TMAX, Temperature + P.phi * HEAT * wv);            // J_c = −φ·v_c·ΔcH
        r = Math.min(1, wv * 40);
      }
      react[currentCellFluid] = react[currentCellFluid] * 0.7 + r * 0.3;
      // Rayonnement de refroidissement  ε σ (Tamb⁴ − T⁴)  (échelle réduite)
      const t = T[currentCellFluid] / 1000;
      const ta = TAMB / 1000;
      T[currentCellFluid] = Math.max(TAMB, T[currentCellFluid] - P.rad * RADC * (t ** 4 - ta ** 4) * DT);
      yv[currentCellFluid] *= 0.995;
    }

    // Diffusion (T et espèces)
    for (const champ of [T, yf, yo, yp, yv]) 
    {
      for (let n = 0; n < FL.length; n++) 
      {
        const currentCellFluid = FL[n];
        const a = N0[currentCellFluid] < 0 ? currentCellFluid : N0[currentCellFluid];      //Test si un voisin existe
        const b = N1[currentCellFluid] < 0 ? currentCellFluid : N1[currentCellFluid];
        const c = N2[currentCellFluid] < 0 ? currentCellFluid : N2[currentCellFluid];
        const d = N3[currentCellFluid] < 0 ? currentCellFluid : N3[currentCellFluid];
        const e = N4[currentCellFluid] < 0 ? currentCellFluid : N4[currentCellFluid];
        const f = N5[currentCellFluid] < 0 ? currentCellFluid : N5[currentCellFluid];
        tmp[currentCellFluid] = champ[currentCellFluid] + KD * (champ[a] + champ[b] + champ[c] + champ[d] + champ[e] + champ[f] - 6 * champ[currentCellFluid]);
      }
      for (let n = 0; n < FL.length; n++) 
      { 
        const currentCellFluid = FL[n];
        champ[currentCellFluid] = tmp[currentCellFluid]; 
      }
    }
    this._evaporer();
    this._projeter();
    this._advecter();

    // Frontières : relaxation vers l'air ambiant (O2 réglable -> manque d'oxygène)
    const [, , , Temperature, fuel, o2, produits, vapeur] = this.A;
    for (let n = 0; n < BD.length; n++) {
      const currentCellBorder = BD[n];
      Temperature[currentCellBorder] += (TAMB - Temperature[currentCellBorder]) * 0.3;
      fuel[currentCellBorder] *= 0.7;
      produits[currentCellBorder] *= 0.7;
      o2[currentCellBorder] += (P.o2 - o2[currentCellBorder]) * 0.3;
      vapeur[currentCellBorder] *= 0.7;
    }
    this.simTime += DT;
  }

  /* Projection de pression (Jacobi) : ∇²p = div(v_x)/Δt, puis v_x ← v_x − Δt ∇p */
  _projeter() {
    const { DX, DT, JAC, FL, div, nb, N0, N1, N2, N3, N4, N5 } = this;
    const [v_x, v_y, v_z] = this.A;
    const inv = 1 / (2 * DX);
    const vel = (vitesse, neighbour, current) => neighbour < 0 ? vitesse[current] : (neighbour == current ? 0 : vitesse[neighbour]); //vitesse de la cellule en x,y,z
    let pa = this.pa, pb = this.pb;
    for (let n = 0; n < FL.length; n++) {
      const currentCellFluid = FL[n];
      div[currentCellFluid] = ((vel(v_x, nb[1][currentCellFluid], currentCellFluid) - vel(v_x, nb[0][currentCellFluid], currentCellFluid)) + (vel(v_y, nb[3][currentCellFluid], currentCellFluid) - vel(v_y, nb[2][currentCellFluid], currentCellFluid)) + (vel(v_z, nb[5][currentCellFluid], currentCellFluid) - vel(v_z, nb[4][currentCellFluid], currentCellFluid))) * inv; //divergence du fluide
    }
    const k2 = DX * DX / DT;
    for (let it = 0; it < JAC; it++) 
    {
      for (let n = 0; n < FL.length; n++) 
      {
        const currentCellFluid = FL[n];
        let sumPressionNeighbour = 0;
        let currentNeighbor = N0[currentCellFluid];
        sumPressionNeighbour += currentNeighbor < 0 ? 0 : pa[currentNeighbor];
        currentNeighbor = N1[currentCellFluid];
        sumPressionNeighbour += currentNeighbor < 0 ? 0 : pa[currentNeighbor];
        currentNeighbor = N2[currentCellFluid];
        sumPressionNeighbour += currentNeighbor < 0 ? 0 : pa[currentNeighbor];
        currentNeighbor = N3[currentCellFluid];
        sumPressionNeighbour += currentNeighbor < 0 ? 0 : pa[currentNeighbor];
        currentNeighbor = N4[currentCellFluid];
        sumPressionNeighbour += currentNeighbor < 0 ? 0 : pa[currentNeighbor];
        currentNeighbor = N5[currentCellFluid];
        sumPressionNeighbour += currentNeighbor < 0 ? 0 : pa[currentNeighbor];
        pb[currentCellFluid] = (sumPressionNeighbour - div[currentCellFluid] * k2) / 6;
      }
      const t = pa;
      pa = pb;
      pb = t;
    }
    this.pa = pa; 
    this.pb = pb;
    const pv = (currentNeighbor) => currentNeighbor < 0 ? 0 : pa[currentNeighbor];
    for (let n = 0; n < FL.length; n++) {
      const curerntCellFluid = FL[n];
      v_x[curerntCellFluid] -= DT * (pv(N1[curerntCellFluid]) - pv(N0[curerntCellFluid])) * inv;
      v_y[curerntCellFluid] -= DT * (pv(N3[curerntCellFluid]) - pv(N2[curerntCellFluid])) * inv;
      v_z[curerntCellFluid] -= DT * (pv(N5[curerntCellFluid]) - pv(N4[curerntCellFluid])) * inv;
    }
  }

  /* Advection semi-lagrangienne (rétro-trajectoire + interpolation trilinéaire) */
  _advecter() {
    const { NX, NY, NZ, DX, DT, FL, A, B } = this;
    const v_x = A[0];
    const v_y = A[1];
    const v_z = A[2];
    const depth = NX * NY;
    for (let n = 0; n < 8; n++)
      B[n].set(A[n]);
    for (let n = 0; n < FL.length; n++) 
    {
      const currentCellFluid = FL[n];
      const i = currentCellFluid % NX;
      const j = ((currentCellFluid / NX) | 0) % NY;
      const k = (currentCellFluid / depth) | 0;
      const x = Math.min(NX - 1.001, Math.max(0, i - DT * v_x[currentCellFluid] / DX));
      const y = Math.min(NY - 1.001, Math.max(0, j - DT * v_y[currentCellFluid] / DX));
      const z = Math.min(NZ - 1.001, Math.max(0, k - DT * v_z[currentCellFluid] / DX));
      const i0 = x | 0;
      const j0 = y | 0;
      const k0 = z | 0;
      const fx = x - i0;
      const fy = y - j0;
      const fz = z - k0;
      const cell000 = this.idx(i0, j0, k0);
      const  cell100 = cell000 + 1;
      const  cell010 = cell000 + NX;
      const  cell110 = cell010 + 1;
      const  cell001 = cell000 + depth;
      const  cell101 = cell100 + depth;
      const  cell011 = cell010 + depth;
      const  cell111 = cell110 + depth;
        for (let q = 0; q < 8; q++)
        {
          const  f = A[q];
          B[q][currentCellFluid] = (f[cell000] * (1 - fx) + f[cell100] * fx) * (1 - fy) * (1 - fz) + (f[cell010] * (1 - fx) + f[cell110] * fx) * fy * (1 - fz)
                  + (f[cell001] * (1 - fx) + f[cell101] * fx) * (1 - fy) * fz + (f[cell011] * (1 - fx) + f[cell111] * fx) * fy * fz;
        }
    }
    this.A = B; this.B = A;
  }

    /* ------------------ Eau : couplage liquide ↔ gaz ------------------ */
  /* Pour chaque cellule contenant de l'eau (liqM > 0), dans l'ordre :
     1) conduction goutte↔gaz (échange de chaleur à taux kdc), 2) déplacement du gaz par le liquide,
     3) évaporation limitée par l'énergie disponible, puis mélange avec la vapeur (Éq. 29–32). */
  _evaporer() {
    const { FL, DX, DT, TAMB, TB, CPL, LV, CPG, PAMB, P, MREF, liqM, liqT, liqV_x, liqV_y, liqV_z, liqR, liqDT } = this;
    const [v_x, v_y, v_z, T, yf, yo, yp, yv] = this.A;
    const Vc = DX * DX * DX;
    const Rg = 8.314;
    const a = 1 - Math.exp(-P.kdc * DT);                         //Fraction de l'ecart de temperature echangee sur ce pas
    const eLat = CPL * (TB - TAMB) + LV;                         //Energie pour chauffer puis vaporiser 1 kg d'eau (J/kg)
    liqR.fill(1);
    liqDT.fill(0);
    for (let n = 0; n < FL.length; n++)
    {
      const currentCellFluid = FL[n]
      const M = liqM[currentCellFluid];
      if (M < 1e-9) 
        continue;
      // Masse volumique du gaz par la loi des gaz parfaits (Éq. 8)
      const yn = Math.max(0, 1 - yf[currentCellFluid] - yo[currentCellFluid] - yp[currentCellFluid] - yv[currentCellFluid]);
      const rg = PAMB / (T[currentCellFluid] * Rg * (yf[currentCellFluid] / 0.016 + yo[currentCellFluid] / 0.032 + yp[currentCellFluid] / 0.0267 + yv[currentCellFluid] / 0.018 + yn / 0.028));
      const Cg = rg * CPG * Vc
      const Cl = M * CPL;                    // capacités thermiques du gaz et du liquide de la cellule (J/K)
      const Tl0 = liqT[currentCellFluid];
      let Tl = Tl0;
      // 1) conduction par gouttelettes
      const Q = a * (T[currentCellFluid] - Tl) * Cg * Cl / (Cg + Cl);
      T[currentCellFluid] -= Q / Cg;
      Tl += Q / Cl;
      // 2) déplacement : le gaz est entraîné vers la vitesse du liquide
      const f = P.depl * Math.min(1, M / MREF);
      v_x[currentCellFluid] += f * (liqV_x[currentCellFluid] - v_x[currentCellFluid]);
      v_y[currentCellFluid] += f * (liqV_y[currentCellFluid] - v_y[currentCellFluid]);
      v_z[currentCellFluid] += f * (liqV_z[currentCellFluid] - v_z[currentCellFluid]);
      // 3) évaporation : tout le surplus d'énergie du liquide (Tl − Tamb) est converti en vapeur
      let Me = 0;
      if (Tl > TAMB)
      {
        Me = Math.min(M, (Tl - TAMB) * CPL * M / eLat);
        Tl = TAMB;
      }
      if (Me > 0) 
      {
        const r1 = rg / (rg + Me / Vc);                          // Éq. 29 : ρ' = ρ / (ρ + Δρl)
        T[currentCellFluid] = (1 - r1) * TB + r1 * T[currentCellFluid];                        // Éq. 30 : mélange thermique avec la vapeur à TB
        yf[currentCellFluid] *= r1;
        yo[currentCellFluid] *= r1;
        yp[currentCellFluid] *= r1;                   // Éq. 31 : dilution des espèces
        yv[currentCellFluid] = r1 * yv[currentCellFluid] + (1 - r1);                           //         la vapeur prend la part libérée
        v_x[currentCellFluid] = (1 - r1) * liqV_x[currentCellFluid] + r1 * v_x[currentCellFluid];                   // Éq. 32 : accélération du gaz par l'expansion
        v_y[currentCellFluid] = (1 - r1) * liqV_y[currentCellFluid] + r1 * v_y[currentCellFluid];
        v_z[currentCellFluid] = (1 - r1) * liqV_z[currentCellFluid] + r1 * v_z[currentCellFluid];
        this.vapTotal += Me;
      }
      liqR[currentCellFluid] = (M - Me) / M;
      liqDT[currentCellFluid] = Tl - Tl0;               // renvoyés aux particules (Éq. 21 et 24)
    }
  }

  /* Vitesse du gaz interpolée (trilinéaire) à une position en mètres ; résultat dans out[0..2] */
  echantillonnerVitesse(x, y, z, out) {
    const { NX, NY, NZ, DX, A } = this
    const s = NX * NY;
    const gx = Math.min(NX - 1.001, Math.max(0, x / DX - 0.5));
    const gy = Math.min(NY - 1.001, Math.max(0, y / DX - 0.5));
    const gz = Math.min(NZ - 1.001, Math.max(0, z / DX - 0.5));
    const i0 = gx | 0;
    const j0 = gy | 0;
    const k0 = gz | 0;
    const champsx = gx - i0;
    const champsy = gy - j0;
    const champsz = gz - k0;
    const c000 = this.idx(i0, j0, k0);
    const c100 = c000 + 1;
    const c010 = c000 + NX;
    const c110 = c010 + 1;
    const c001 = c000 + s;
    const c101 = c100 + s;
    const c011 = c010 + s;
    const c111 = c110 + s;
    for (let q = 0; q < 3; q++)
    {
      const champs = A[q];
      out[q] = (champs[c000] * (1 - champsx) + champs[c100] * champsx) * (1 - champsy) * (1 - champsz) + (champs[c010] * (1 - champsx) + champs[c110] * champsx) * champsy * (1 - champsz)
             + (champs[c001] * (1 - champsx) + champs[c101] * champsx) * (1 - champsy) * champsz + (champs[c011] * (1 - champsx) + champs[c111] * champsx) * champsy * champsz;
    }
  }

  /* Seconde texture RGBA8 : R = vapeur d'eau, G = eau liquide */
  remplirVapeur(vox2) {
    const { N, liqM, MREF } = this;
    const vapeur = this.A[7];
    for (let c = 0; c < N; c++) {
      const o = c * 4;
      vox2[o] = Math.min(255, vapeur[c] * 3 * 255);
      vox2[o + 1] = Math.min(255, liqM[c] / MREF * 255);
      vox2[o + 2] = 0;
      vox2[o + 3] = 255;
    }
  }

  /* ------------------ Interface avec le rendu ------------------ */
  /* Remplit un tableau RGBA8 (N*4) : R=T, G=zone de réaction, B=produits/suie, A=carburant */
  remplirVoxels(vox) {
    const { N, TAMB, react } = this;
    const [, , , T, yf, , yp] = this.A;
    for (let currentCell = 0; currentCell < N; currentCell++) {
      const o = currentCell * 4;
      vox[o]     = Math.max(0, Math.min(255, (T[currentCell] - TAMB) / 1700 * 255));
      vox[o + 1] = react[currentCell] * 255;
      vox[o + 2] = Math.min(255, yp[currentCell] * 8 * 255);
      vox[o + 3] = Math.min(255, yf[currentCell] * 2 * 255);
    }
  }

  /* Statistiques pour l'affichage (T max, T moyenne, fractions massiques moyennes) */
  stats() {
    const FL = this.FL, T = this.A[3];
    let mx = 0;
    let sm = 0;
    let fuel = 0;
    let oxy = 0;
    for (let n = 0; n < FL.length; n++) {
      const c = FL[n]; 
      if (T[c] > mx) 
        mx = T[c]; 
      sm += T[c]; 
      fuel += this.A[4][c]; 
      oxy += this.A[5][c];
    }
    return { 
      tMax: mx, 
      tMoy: sm / FL.length, 
      fuel: fuel / FL.length, 
      o2: oxy / FL.length,
      vap: this.vapTotal };
  }
}
