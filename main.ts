// Rubik's Cube solver for make.fun's rubiks-cube-solver-01 (29 November 2026).
//
// Strategy: Herbert Kociemba's two-phase algorithm, searched from many viewpoints.
// The cube is modelled geometrically (cubies as positions plus 3x3 rotation matrices),
// which gives the parser, the move tables and the verifier from one definition.
// Coordinates (twist, flip, FRtoBR, URFtoDLF, URtoUL, UBtoDF, URtoDF) and their move
// and pruning tables are built at startup from representative states, in the style of
// the classic cubejs coordinates. The search is a deterministic, node-budgeted
// two-phase IDA: phase 1 drives the cube into the subgroup <U, D, R2, F2, L2, B2>,
// phase 2 finishes inside it. Every viewpoint (24 rotations, and the inverse cube)
// is tried with a fixed node budget, and the shortest verified solution wins.
// No clocks, no randomness: two runs write the same bytes.
import { mkdirSync, readdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';

// ---------------------------------------------------------------- geometry
const FACES = 'URFDLB';
const NORMAL = { U: [0, 1, 0], D: [0, -1, 0], F: [0, 0, 1], B: [0, 0, -1], R: [1, 0, 0], L: [-1, 0, 0] };
const FACE_OF_NORMAL = {};
for (const f of FACES) FACE_OF_NORMAL[NORMAL[f].join(',')] = f;
const key3 = (v) => v.join(',');

function faceletPos(face, r, c) {
  switch (face) {
    case 'U': return [c - 1, 1, r - 1];
    case 'D': return [c - 1, -1, 1 - r];
    case 'F': return [c - 1, 1 - r, 1];
    case 'B': return [1 - c, 1 - r, -1];
    case 'R': return [1, 1 - r, 1 - c];
    case 'L': return [-1, 1 - r, c - 1];
  }
}
const FL = [];
for (const f of FACES) for (let r = 0; r < 3; r++) for (let c = 0; c < 3; c++) FL.push({ pos: faceletPos(f, r, c), n: NORMAL[f] });
const FL_INDEX = {};
FL.forEach((x, i) => { FL_INDEX[key3(x.pos) + '|' + key3(x.n)] = i; });

// All 24 proper rotations of the cube, as {p, signs, apply} signed permutations.
const ROTS = [];
{
  const perms = [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]];
  const detSign = (p) => { let inv = 0; for (let i = 0; i < 3; i++) for (let j = i + 1; j < 3; j++) if (p[i] > p[j]) inv++; return inv % 2 ? -1 : 1; };
  for (const p of perms) for (let s = 0; s < 8; s++) {
    const signs = [s & 1 ? -1 : 1, s & 2 ? -1 : 1, s & 4 ? -1 : 1];
    if (detSign(p) * signs[0] * signs[1] * signs[2] !== 1) continue;
    ROTS.push({ p, signs, apply: (v) => [signs[0] * v[p[0]], signs[1] * v[p[1]], signs[2] * v[p[2]]] });
  }
}
function rotInvApply(R, v) { const x = [0, 0, 0]; for (let i = 0; i < 3; i++) x[R.p[i]] = R.signs[i] * v[i]; return x; }
function rotMatrix(R) {
  const e = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
  const img = e.map((v) => R.apply(v));
  const M = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
  for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) M[i][j] = img[j][i];
  return M;
}
const ROT_MATS = ROTS.map(rotMatrix);
const matVec = (M, v) => [
  M[0][0] * v[0] + M[0][1] * v[1] + M[0][2] * v[2],
  M[1][0] * v[0] + M[1][1] * v[1] + M[1][2] * v[2],
  M[2][0] * v[0] + M[2][1] * v[1] + M[2][2] * v[2],
];
const matMul = (A, B) => {
  const C = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
  for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) C[i][j] = A[i][0] * B[0][j] + A[i][1] * B[1][j] + A[i][2] * B[2][j];
  return C;
};
const ROT_INDEX = new Map(ROT_MATS.map((m, i) => [JSON.stringify(m), i]));
const IDENTITY_ROT = ROT_INDEX.get('[[1,0,0],[0,1,0],[0,0,1]]');

const CPOS = [[1, 1, 1], [-1, 1, 1], [-1, 1, -1], [1, 1, -1], [1, -1, 1], [-1, -1, 1], [-1, -1, -1], [1, -1, -1]];
const EPOS = [[1, 1, 0], [0, 1, 1], [-1, 1, 0], [0, 1, -1], [1, -1, 0], [0, -1, 1], [-1, -1, 0], [0, -1, -1], [1, 0, 1], [-1, 0, 1], [-1, 0, -1], [1, 0, -1]];
const posIndex = (list, p) => list.findIndex((q) => q[0] === p[0] && q[1] === p[1] && q[2] === p[2]);

function solvedGeom() {
  return {
    cCub: [0, 1, 2, 3, 4, 5, 6, 7], cRot: new Array(8).fill(IDENTITY_ROT),
    eCub: [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11], eRot: new Array(12).fill(IDENTITY_ROT),
  };
}
// Rotation matrix of a clockwise quarter turn of `face`, seen from outside that face:
// -90 degrees about the face's outward normal (Rodrigues' formula, cos = 0, sin = -1).
function moveRotMatrix(face) {
  const n = NORMAL[face];
  const [x, y, z] = n;
  const K = [[0, -z, y], [z, 0, -x], [-y, x, 0]];
  const M = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
  for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) M[i][j] = -K[i][j] + n[i] * n[j];
  return M;
}
const MOVE_ROT = {};
for (const f of FACES) MOVE_ROT[f] = moveRotMatrix(f);

function geomTurn(g, face) {
  const M = MOVE_ROT[face];
  const n = NORMAL[face];
  const axis = face === 'U' || face === 'D' ? 1 : face === 'F' || face === 'B' ? 2 : 0;
  const layerVal = n[axis];
  const out = { cCub: new Array(8), cRot: new Array(8), eCub: new Array(12), eRot: new Array(12) };
  for (let i = 0; i < 8; i++) {
    const p = CPOS[i];
    if (p[axis] === layerVal) {
      const j = posIndex(CPOS, matVec(M, p));
      out.cCub[j] = g.cCub[i];
      out.cRot[j] = ROT_INDEX.get(JSON.stringify(matMul(M, ROT_MATS[g.cRot[i]])));
    } else { out.cCub[i] = g.cCub[i]; out.cRot[i] = g.cRot[i]; }
  }
  for (let i = 0; i < 12; i++) {
    const p = EPOS[i];
    if (p[axis] === layerVal) {
      const j = posIndex(EPOS, matVec(M, p));
      out.eCub[j] = g.eCub[i];
      out.eRot[j] = ROT_INDEX.get(JSON.stringify(matMul(M, ROT_MATS[g.eRot[i]])));
    } else { out.eCub[i] = g.eCub[i]; out.eRot[i] = g.eRot[i]; }
  }
  return out;
}
function geomApplyMove(g, m) {
  const face = FACES[(m / 3) | 0];
  const times = [1, 2, 3][m % 3];
  let out = g;
  for (let k = 0; k < times; k++) out = geomTurn(out, face);
  return out;
}
function geomToFacelets(g) {
  const out = new Array(54);
  for (let idx = 0; idx < 54; idx++) {
    const { pos, n } = FL[idx];
    const ci = posIndex(CPOS, pos);
    let rot;
    if (ci >= 0) rot = ROT_MATS[g.cRot[ci]];
    else {
      const ei = posIndex(EPOS, pos);
      if (ei < 0) { out[idx] = FACE_OF_NORMAL[key3(n)]; continue; }
      rot = ROT_MATS[g.eRot[ei]];
    }
    const d = [
      rot[0][0] * n[0] + rot[1][0] * n[1] + rot[2][0] * n[2],
      rot[0][1] * n[0] + rot[1][1] * n[1] + rot[2][1] * n[2],
      rot[0][2] * n[0] + rot[1][2] * n[1] + rot[2][2] * n[2],
    ];
    out[idx] = FACE_OF_NORMAL[key3(d)];
  }
  return out.join('');
}
function geomFromFacelets(str) {
  const g = { cCub: new Array(8), cRot: new Array(8), eCub: new Array(12), eRot: new Array(12) };
  const homeColors = (p) => {
    const cols = [];
    if (p[0]) cols.push(FACE_OF_NORMAL[key3([Math.sign(p[0]), 0, 0])]);
    if (p[1]) cols.push(FACE_OF_NORMAL[key3([0, Math.sign(p[1]), 0])]);
    if (p[2]) cols.push(FACE_OF_NORMAL[key3([0, 0, Math.sign(p[2])])]);
    return cols;
  };
  function place(posList, cubArr, rotArr) {
    for (let i = 0; i < posList.length; i++) {
      const p = posList[i];
      const dirs = [];
      if (p[0]) dirs.push([Math.sign(p[0]), 0, 0]);
      if (p[1]) dirs.push([0, Math.sign(p[1]), 0]);
      if (p[2]) dirs.push([0, 0, Math.sign(p[2])]);
      const cols = dirs.map((d) => str[FL_INDEX[key3(p) + '|' + key3(d)]]);
      let home = -1;
      for (let h = 0; h < posList.length; h++) {
        const hc = homeColors(posList[h]);
        if (hc.length === cols.length && hc.every((c) => cols.includes(c))) { home = h; break; }
      }
      if (home < 0) throw new Error('facelet string names no cube');
      cubArr[i] = home;
      const colsOfR = [null, null, null];
      dirs.forEach((d, k) => {
        const hn = NORMAL[cols[k]];
        const a = hn.findIndex((v) => v !== 0);
        colsOfR[a] = d.map((v) => v * hn[a]);
      });
      for (let a = 0; a < 3; a++) if (!colsOfR[a]) {
        const ib = colsOfR[(a + 1) % 3], ic = colsOfR[(a + 2) % 3];
        colsOfR[a] = [ib[1] * ic[2] - ib[2] * ic[1], ib[2] * ic[0] - ib[0] * ic[2], ib[0] * ic[1] - ib[1] * ic[0]];
      }
      const M = [
        [colsOfR[0][0], colsOfR[1][0], colsOfR[2][0]],
        [colsOfR[0][1], colsOfR[1][1], colsOfR[2][1]],
        [colsOfR[0][2], colsOfR[1][2], colsOfR[2][2]],
      ];
      rotArr[i] = ROT_INDEX.get(JSON.stringify(M));
    }
  }
  place(CPOS, g.cCub, g.cRot);
  place(EPOS, g.eCub, g.eRot);
  return g;
}
const SOLVED_FACELETS = 'UUUUUUUUURRRRRRRRRFFFFFFFFFDDDDDDDDDLLLLLLLLLBBBBBBBBB';
function geomSolvedAfter(g, moves) {
  let s = g;
  for (const m of moves) s = geomApplyMove(s, m);
  return geomToFacelets(s) === SOLVED_FACELETS;
}
// The facelet string of the same physical cube seen after rotating it by R
// (positions rotate, and colour names follow the centres).
function viewString(str, R) {
  const out = new Array(54);
  for (let i = 0; i < 54; i++) {
    const x = FL[i];
    const j = FL_INDEX[key3(R.apply(x.pos)) + '|' + key3(R.apply(x.n))];
    out[j] = FACE_OF_NORMAL[key3(R.apply(NORMAL[str[i]]))];
  }
  return out.join('');
}

// ---------------------------------------------------------------- cubie form
// cp/co: corner permutation and twist per position; ep/eo: edge permutation and flip.
// Twist convention: co[i] is the index, in the corner position's facelet triple ordered
// [U/D face, then clockwise as seen from outside the corner], of the facelet that shows
// the cubie's U/D colour. Flip convention: eo[i] is 0 when the cubie's primary colour
// (U/D colour for U/D-layer edges, F/B colour for middle-layer edges) sits on the
// position's primary face. With these conventions a move applies as
//   cp'[to] = cp[m.cp[to]],  co'[to] = (co[m.cp[to]] + m.co[to]) mod 3
//   ep'[to] = ep[m.ep[to]],  eo'[to] = (eo[m.ep[to]] + m.eo[to]) mod 2
// where the move effects m.* are read off the geometric model.
function geomToCubie(g) {
  const cp = g.cCub.slice(), ep = g.eCub.slice();
  const co = new Array(8), eo = new Array(12);
  for (let i = 0; i < 8; i++) {
    const cub = g.cCub[i];
    const R = ROT_MATS[g.cRot[i]];
    const d = matVec(R, [0, Math.sign(CPOS[cub][1]), 0]);
    const p = CPOS[i];
    const ny = [0, p[1], 0], nx = [p[0], 0, 0], nz = [0, 0, p[2]];
    const det = ny[0] * (nx[1] * nz[2] - nx[2] * nz[1]) - ny[1] * (nx[0] * nz[2] - nx[2] * nz[0]) + ny[2] * (nx[0] * nz[1] - nx[1] * nz[0]);
    const triple = det === -1 ? [ny, nx, nz] : [ny, nz, nx];
    co[i] = triple.findIndex((t) => t[0] === d[0] && t[1] === d[1] && t[2] === d[2]);
  }
  for (let i = 0; i < 12; i++) {
    const cub = g.eCub[i];
    const R = ROT_MATS[g.eRot[i]];
    const hp = EPOS[cub], pp = EPOS[i];
    const primHome = hp[1] !== 0 ? [0, Math.sign(hp[1]), 0] : [0, 0, Math.sign(hp[2])];
    const primPos = pp[1] !== 0 ? [0, Math.sign(pp[1]), 0] : [0, 0, Math.sign(pp[2])];
    const d = matVec(R, primHome);
    eo[i] = d[0] === primPos[0] && d[1] === primPos[1] && d[2] === primPos[2] ? 0 : 1;
  }
  return { cp, co, ep, eo };
}
const MOVE_EFFECT = [];
for (let m = 0; m < 18; m++) MOVE_EFFECT.push(geomToCubie(geomApplyMove(solvedGeom(), m)));
function multiplyCorners(st, m) {
  const e = MOVE_EFFECT[m];
  const cp = new Array(8), co = new Array(8);
  for (let to = 0; to < 8; to++) { const from = e.cp[to]; cp[to] = st.cp[from]; co[to] = (st.co[from] + e.co[to]) % 3; }
  return { cp, co };
}
function multiplyEdges(st, m) {
  const e = MOVE_EFFECT[m];
  const ep = new Array(12), eo = new Array(12);
  for (let to = 0; to < 12; to++) { const from = e.ep[to]; ep[to] = st.ep[from]; eo[to] = (st.eo[from] + e.eo[to]) % 2; }
  return { ep, eo };
}
function invertCubie(c) {
  const cp = new Array(8), co = new Array(8), ep = new Array(12), eo = new Array(12);
  for (let i = 0; i < 8; i++) { cp[c.cp[i]] = i; co[c.cp[i]] = (3 - c.co[i]) % 3; }
  for (let i = 0; i < 12; i++) { ep[c.ep[i]] = i; eo[c.ep[i]] = c.eo[i]; }
  return { cp, co, ep, eo };
}

// ---------------------------------------------------------------- coordinates
const Cnk = (n, k) => {
  if (k < 0 || k > n) return 0;
  if (k > n - k) k = n - k;
  let s = 1;
  for (let i = n, j = 1; i > n - k; i--, j++) { s *= i; s /= j; }
  return s;
};
const FACT = [1, 1, 2, 6, 24, 120, 720, 5040, 40320];
const twistOf = (co) => { let v = 0; for (let i = 0; i < 7; i++) v = v * 3 + co[i]; return v; };
const flipOf = (eo) => { let v = 0; for (let i = 0; i < 11; i++) v = v * 2 + eo[i]; return v; };
// Permutation coordinate of the cubies start..end inside a permutation array:
// a = colex rank of the set of positions they occupy, b = Lehmer rank of their order
// in position order; the coordinate is a * (len)! + b.
function permCoord(perm, start, end) {
  const len = end - start + 1;
  let a = 0, x = 0;
  const seq = [];
  for (let j = 0; j < perm.length; j++) {
    if (perm[j] >= start && perm[j] <= end) { a += Cnk(j, x + 1); seq.push(perm[j]); x++; }
  }
  const used = new Array(len).fill(false);
  let b = 0;
  for (let i = 0; i < len; i++) {
    let c = 0;
    for (let v = start; v < seq[i]; v++) if (!used[v - start]) c++;
    used[seq[i] - start] = true;
    b = b * (len - i) + c;
  }
  return a * FACT[len] + b;
}
// Inverse of permCoord for the tracked part: a full permutation array whose tracked
// cubies realise the coordinate; untracked positions get -1, tracked positions that
// hold untracked cubies also get -1.
function permCoordRep(coord, start, end, size) {
  const len = end - start + 1;
  const b = coord % FACT[len];
  let a = (coord / FACT[len]) | 0;
  // decode colex: positions p_0 < p_1 < ... < p_{len-1}
  const pos = new Array(len);
  let rem = a;
  for (let k = len; k >= 1; k--) {
    let p = k - 1;
    while (Cnk(p + 1, k) <= rem) p++;
    pos[k - 1] = p;
    rem -= Cnk(p, k);
  }
  // decode Lehmer rank b into the sequence of cubies in position order
  const avail = [];
  for (let v = start; v <= end; v++) avail.push(v);
  let bb = b;
  const dig = new Array(len);
  for (let i = len - 1; i >= 0; i--) { dig[i] = bb % (len - i); bb = ((bb / (len - i)) | 0); }
  const seq = new Array(len);
  for (let i = 0; i < len; i++) seq[i] = avail.splice(dig[i], 1)[0];
  const perm = new Array(size).fill(-1);
  for (let i = 0; i < len; i++) perm[pos[i]] = seq[i];
  return perm;
}
const cornerParityOf = (cp) => {
  let s = 0;
  for (let i = 7; i >= 1; i--) for (let j = i - 1; j >= 0; j--) if (cp[j] > cp[i]) s++;
  return s % 2;
};

// Move tables for each coordinate, built from representative states.
function moveTable(size, repCubie, coordOf) {
  const T = new Int32Array(size * 18);
  for (let v = 0; v < size; v++) {
    const rep = repCubie(v);
    for (let m = 0; m < 18; m++) {
      const nc = multiplyCorners(rep, m);
      const ne = multiplyEdges(rep, m);
      T[v * 18 + m] = coordOf({ cp: nc.cp, co: nc.co, ep: ne.ep, eo: ne.eo });
    }
  }
  return T;
}
function twistRep(v) {
  const co = new Array(8).fill(0);
  let s = 0, x = v;
  for (let i = 6; i >= 0; i--) { co[i] = x % 3; x = (x / 3) | 0; s += co[i]; }
  co[7] = (3 - (s % 3)) % 3;
  return { cp: [0, 1, 2, 3, 4, 5, 6, 7], co, ep: [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11], eo: new Array(12).fill(0) };
}
function flipRep(v) {
  const eo = new Array(12).fill(0);
  let s = 0, x = v;
  for (let i = 10; i >= 0; i--) { eo[i] = x % 2; x = (x / 2) | 0; s += eo[i]; }
  eo[11] = s % 2;
  return { cp: [0, 1, 2, 3, 4, 5, 6, 7], co: new Array(8).fill(0), ep: [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11], eo };
}
const ID_CP = [0, 1, 2, 3, 4, 5, 6, 7], ID_EP = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11], Z_CO = new Array(8).fill(0), Z_EO = new Array(12).fill(0);

const N_TWIST = 2187, N_FLIP = 2048, N_FRTOBR = 11880, N_SLICE = 495;
const N_URFTODLF = 20160, N_URTODF = 20160, N_URTOUL = 1320, N_UBTODF = 1320;
let MT = null; // move tables
let PT = null; // pruning tables
function buildTables() {
  if (MT) return;
  const twist = moveTable(N_TWIST, twistRep, (c) => twistOf(c.co));
  const flip = moveTable(N_FLIP, flipRep, (c) => flipOf(c.eo));
  const frtobr = moveTable(N_FRTOBR, (v) => ({ cp: ID_CP, co: Z_CO, ep: permCoordRep(v, 8, 11, 12), eo: Z_EO }), (c) => permCoord(c.ep, 8, 11));
  const urftodlf = moveTable(N_URFTODLF, (v) => ({ cp: permCoordRep(v, 0, 5, 8), co: Z_CO, ep: ID_EP, eo: Z_EO }), (c) => permCoord(c.cp, 0, 5));
  // URtoDF follows the six U/D edges among the eight U/D-layer positions only; it is
  // defined for subgroup states (and its table is only ever used with subgroup moves).
  const urtodfRep = (v) => {
    const head = permCoordRep(v, 0, 5, 8);
    const ep = new Array(12).fill(-1);
    const used = new Set(head.filter((x) => x >= 0));
    for (let i = 0; i < 8; i++) ep[i] = head[i];
    let n = 0;
    for (let i = 8; i < 12; i++) { while (used.has(n)) n++; ep[i] = n; used.add(n); }
    return { cp: ID_CP, co: Z_CO, ep, eo: Z_EO };
  };
  const urtodf = moveTable(N_URTODF, urtodfRep, (c) => permCoord(c.ep.slice(0, 8), 0, 5));
  // Merge the two half coordinates into URtoDF, as defined on a subgroup state.
  const merge = new Int32Array(N_URTOUL * N_UBTODF).fill(-1);
  const repsY = [];
  for (let y = 0; y < N_UBTODF; y++) repsY.push(permCoordRep(y, 3, 5, 12));
  for (let x = 0; x < N_URTOUL; x++) {
    const a = permCoordRep(x, 0, 2, 12);
    for (let y = 0; y < N_UBTODF; y++) {
      const b = repsY[y];
      const ep = new Array(12).fill(-1);
      let bad = false;
      for (let i = 0; i < 12 && !bad; i++) {
        if (a[i] >= 0 && b[i] >= 0) bad = true;
        else ep[i] = a[i] >= 0 ? a[i] : b[i];
      }
      if (!bad) {
        for (let cub = 0; cub <= 5 && !bad; cub++) if (ep.indexOf(cub) >= 8) bad = true;
      }
      merge[x * N_UBTODF + y] = bad ? -1 : permCoord(ep.slice(0, 8), 0, 5);
    }
  }
  MT = { twist, flip, frtobr, urftodlf, urtodf, merge };
  // Pruning tables: breadth-first distances from the solved coordinate.
  const bfs = (size, start, next) => {
    const dist = new Uint8Array(size).fill(255);
    dist[start] = 0;
    const q = new Int32Array(size);
    let qh = 0, qt = 0;
    q[qt++] = start;
    while (qh < qt) {
      const v = q[qh++];
      const dv = dist[v] + 1;
      for (let m = 0; m < 18; m++) {
        const w = next(v, m);
        if (dist[w] === 255) { dist[w] = dv; q[qt++] = w; }
      }
    }
    return dist;
  };
  // The slice coordinate (colex rank of the slice edges' positions) of the solved
  // cube is 494, the rank of the home set {8, 9, 10, 11}; the phase-1 pruning BFS
  // starts there, at flip / twist 0.
  const SLICE_HOME = 494;
  const sliceFlip = bfs(N_SLICE * N_FLIP, SLICE_HOME * N_FLIP, (v, m) => {
    const s = (v / N_FLIP) | 0, f = v % N_FLIP;
    return ((MT.frtobr[(s * 24) * 18 + m] / 24) | 0) * N_FLIP + MT.flip[f * 18 + m];
  });
  const sliceTwist = bfs(N_SLICE * N_TWIST, SLICE_HOME * N_TWIST, (v, m) => {
    const s = (v / N_TWIST) | 0, t = v % N_TWIST;
    return ((MT.frtobr[(s * 24) * 18 + m] / 24) | 0) * N_TWIST + MT.twist[t * 18 + m];
  });
  // Phase-2 pruning: distances inside the subgroup (only the 10 subgroup moves),
  // over (slice permutation, coordinate, corner parity).
  const MOVES2 = [0, 1, 2, 4, 7, 9, 10, 11, 13, 16];
  const bfs2 = (size, next) => {
    const dist = new Uint8Array(size).fill(255);
    dist[0] = 0;
    const q = new Int32Array(size);
    let qh = 0, qt = 0;
    q[qt++] = 0;
    while (qh < qt) {
      const v = q[qh++];
      const dv = dist[v] + 1;
      for (const m of MOVES2) {
        const w = next(v, m);
        if (dist[w] === 255) { dist[w] = dv; q[qt++] = w; }
      }
    }
    return dist;
  };
  // The slice permutation of a state whose slice edges are home: FRtoBR = 494 * 24 + b.
  const slicePermNext = (b, m) => MT.frtobr[(494 * 24 + b) * 18 + m] % 24;
  const parityNext = (p, m) => p ^ (m % 3 === 1 ? 0 : 1);
  const sliceURFtoDLFParity = bfs2(24 * N_URFTODLF * 2, (v, m) => {
    const p = v % 2;
    const c = ((v / 2) | 0) % N_URFTODLF;
    const s = (v / (2 * N_URFTODLF)) | 0;
    return (slicePermNext(s, m) * N_URFTODLF + MT.urftodlf[c * 18 + m]) * 2 + parityNext(p, m);
  });
  const sliceURtoDFParity = bfs2(24 * N_URTODF * 2, (v, m) => {
    const p = v % 2;
    const c = ((v / 2) | 0) % N_URTODF;
    const s = (v / (2 * N_URTODF)) | 0;
    return (slicePermNext(s, m) * N_URTODF + MT.urtodf[c * 18 + m]) * 2 + parityNext(p, m);
  });
  PT = { sliceFlip, sliceTwist, sliceURFtoDLFParity, sliceURtoDFParity };
}

// ---------------------------------------------------------------- two-phase search
const MOVES2_LIST = [0, 1, 2, 4, 7, 9, 10, 11, 13, 16];
const IN_MOVES2 = new Uint8Array(18);
for (const m of MOVES2_LIST) IN_MOVES2[m] = 1;
// Moves allowed after a move of face `last` (6 = none): no same face twice, and
// opposite faces only in the fixed order (U before D, R before L, F before B in the
// sense that the later-numbered opposite may not follow the earlier one).
const NEXT1 = [], NEXT2 = [];
for (let last = 0; last < 7; last++) {
  const a = [], b = [];
  for (let face = 0; face < 6; face++) {
    if (last !== 6 && (face === last || face === last - 3)) continue;
    for (let p = 0; p < 3; p++) a.push(face * 3 + p);
  }
  for (const m of MOVES2_LIST) {
    const face = (m / 3) | 0;
    if (last !== 6 && (face === last || face === last - 3)) continue;
    b.push(m);
  }
  NEXT1.push(Int8Array.from(a));
  NEXT2.push(Int8Array.from(b));
}
const dist1Of = (flip, twist, slice) =>
  Math.max(PT.sliceFlip[slice * N_FLIP + flip], PT.sliceTwist[slice * N_TWIST + twist]);

// Shortest solution the two-phase search finds for `cube` within `nodeBudget`
// counted search nodes (deterministic), or null when none fits maxLength.
function solveTwoPhase(cube, nodeBudget, maxLength) {
  buildTables();
  const SF = PT.sliceFlip, ST = PT.sliceTwist, SUDP = PT.sliceURtoDFParity, SUDLP = PT.sliceURFtoDLFParity;
  const TF = MT.flip, TT = MT.twist, TFR = MT.frtobr, TUDF = MT.urtodf, TUDL = MT.urftodlf, TMG = MT.merge;
  const flip0 = flipOf(cube.eo), twist0 = twistOf(cube.co);
  const fr0 = permCoord(cube.ep, 8, 11);
  const path = new Int8Array(64);
  let best = null, bestLen = maxLength + 1, spent = 0, stop = false;

  function phase2(depth, togo, urtodf, urftodlf, slicePerm, parity, last) {
    if (++spent > nodeBudget) { stop = true; return false; }
    const d2 = Math.max(SUDP[(slicePerm * N_URTODF + urtodf) * 2 + parity], SUDLP[(slicePerm * N_URFTODLF + urftodlf) * 2 + parity]);
    if (togo === 0) return d2 === 0;
    if (d2 > togo) return false;
    for (const m of NEXT2[last]) {
      path[depth] = m;
      if (phase2(depth + 1, togo - 1, TUDF[urtodf * 18 + m], TUDL[urftodlf * 18 + m],
        TFR[(494 * 24 + slicePerm) * 18 + m] % 24, parity ^ (m % 3 === 1 ? 0 : 1), (m / 3) | 0)) return true;
      if (stop) return false;
    }
    return false;
  }
  function startPhase2(d1) {
    // Replay the phase-1 path on the cubie state to get the phase-2 coordinates.
    let st = cube;
    for (let i = 0; i < d1; i++) {
      const nc = multiplyCorners(st, path[i]);
      const ne = multiplyEdges(st, path[i]);
      st = { cp: nc.cp, co: nc.co, ep: ne.ep, eo: ne.eo };
    }
    const urtodf = TMG[permCoord(st.ep, 0, 2) * N_UBTODF + permCoord(st.ep, 3, 5)];
    if (urtodf < 0) return;
    const urftodlf = permCoord(st.cp, 0, 5);
    const frtobr = permCoord(st.ep, 8, 11);
    const slicePerm = frtobr % 24;
    const parity = cornerParityOf(st.cp);
    const d2min = Math.max(SUDP[(slicePerm * N_URTODF + urtodf) * 2 + parity], SUDLP[(slicePerm * N_URFTODLF + urftodlf) * 2 + parity]);
    for (let d2 = d2min; d1 + d2 < bestLen; d2++) {
      if (phase2(d1, d2, urtodf, urftodlf, slicePerm, parity, d1 === 0 ? 6 : (path[d1 - 1] / 3) | 0)) {
        best = Array.from(path.subarray(0, d1 + d2));
        bestLen = d1 + d2;
        return;
      }
      if (stop) return;
    }
  }
  function phase1(depth, togo, flip, twist, frtobr, last) {
    if (++spent > nodeBudget) { stop = true; return; }
    const slice = (frtobr / 24) | 0;
    const d1 = Math.max(SF[slice * N_FLIP + flip], ST[slice * N_TWIST + twist]);
    if (togo === 0) {
      if (d1 === 0 && (depth === 0 || !IN_MOVES2[path[depth - 1]])) startPhase2(depth);
      return;
    }
    if (d1 > togo) return;
    for (const m of NEXT1[last]) {
      path[depth] = m;
      phase1(depth + 1, togo - 1, TF[flip * 18 + m], TT[twist * 18 + m], TFR[frtobr * 18 + m], (m / 3) | 0);
      if (stop) return;
    }
  }
  for (let d1 = 0; d1 < bestLen && !stop; d1++) {
    phase1(0, d1, flip0, twist0, fr0, 6);
  }
  return best;
}


// ------------------------------------------------- G1 sandwich + MITM finish
// The meet-in-the-middle table: every subgroup state within 6 moves of solved,
// keyed by its phase-2 coordinates, with a shortest solving sequence. A
// phase-1 path that lands on one of these states finishes immediately; a
// short phase-2 walk from a phase-1 leaf reaches still more of them.
function applyMoveC(st, m) {
  const nc = multiplyCorners(st, m), ne = multiplyEdges(st, m);
  return { cp: nc.cp, co: nc.co, ep: ne.ep, eo: ne.eo };
}
const SOLVED_CUBIE = { cp: ID_CP.slice(), co: Z_CO.slice(), ep: ID_EP.slice(), eo: Z_EO.slice() };
const invMoveOf = (m) => ((m / 3) | 0) * 3 + [2, 1, 0][m % 3];
const revInvSeq = (seq) => seq.slice().reverse().map(invMoveOf);
function g1KeyOf(st) {
  const urtodf = MT.merge[permCoord(st.ep, 0, 2) * N_UBTODF + permCoord(st.ep, 3, 5)];
  if (urtodf < 0) return -1;
  return ((permCoord(st.cp, 0, 5) * N_URTODF + urtodf) * 24 + permCoord(st.ep, 8, 11) % 24) * 2 + cornerParityOf(st.cp);
}
const g1KeyFromCoords = (urftodlf, urtodf, slicePerm, parity) =>
  ((urftodlf * N_URTODF + urtodf) * 24 + slicePerm) * 2 + parity;
let MITM = null;
function buildMitm() {
  if (MITM) return MITM;
  MITM = new Map();
  const path = [];
  function dfs(st, flip, twist, frtobr, depth, target, last) {
    if (depth === target) {
      if (flip === 0 && twist === 0 && ((frtobr / 24) | 0) === 494) {
        const key = g1KeyOf(st);
        if (key >= 0 && !MITM.has(key)) MITM.set(key, { len: depth, solve: revInvSeq(path.slice()) });
      }
      return;
    }
    for (const m of NEXT1[last]) {
      path.push(m);
      dfs(applyMoveC(st, m), MT.flip[flip * 18 + m], MT.twist[twist * 18 + m], MT.frtobr[frtobr * 18 + m], depth + 1, target, (m / 3) | 0);
      path.pop();
    }
  }
  for (let d = 0; d <= 6; d++) dfs(SOLVED_CUBIE, 0, 0, 494 * 24, 0, d, 6);
  return MITM;
}

// Best sandwich solution for cubie state `cube` with total length at most
// maxTotal, within a deterministic node budget; null when none is found.
function solveSandwich(cube, maxTotal, nodeBudget) {
  buildTables(); buildMitm();
  const SF = PT.sliceFlip, ST = PT.sliceTwist, SUDP = PT.sliceURtoDFParity, SUDLP = PT.sliceURFtoDLFParity;
  const TF = MT.flip, TT = MT.twist, TFR = MT.frtobr, TUDF = MT.urtodf, TUDL = MT.urftodlf;
  const path = new Int8Array(64);
  let spent = 0, stop = false, best = null, bestLen = maxTotal + 1;

  function phase2Look(depth, maxDepth, urtodf, urftodlf, slicePerm, parity, last, baseLen) {
    const hit = MITM.get(g1KeyFromCoords(urftodlf, urtodf, slicePerm, parity));
    if (hit && baseLen + depth + hit.len < bestLen) {
      best = Array.from(path.subarray(0, baseLen + depth)).concat(hit.solve);
      bestLen = baseLen + depth + hit.len;
      if (bestLen <= 15) stop = true;
      return;
    }
    if (depth >= maxDepth || stop) return;
    const d2 = Math.max(SUDP[(slicePerm * N_URTODF + urtodf) * 2 + parity], SUDLP[(slicePerm * N_URFTODLF + urftodlf) * 2 + parity]);
    if (d2 > 6 && baseLen + depth + d2 >= bestLen) return;
    for (const m of NEXT2[last]) {
      path[baseLen + depth] = m;
      phase2Look(depth + 1, maxDepth, TUDF[urtodf * 18 + m], TUDL[urftodlf * 18 + m],
        TFR[(494 * 24 + slicePerm) * 18 + m] % 24, parity ^ (m % 3 === 1 ? 0 : 1), (m / 3) | 0, baseLen);
      if (stop) return;
    }
  }

  function phase1(depth, flip, twist, frtobr, last) {
    if (stop) return;
    if (++spent > nodeBudget) { stop = true; return; }
    const slice = (frtobr / 24) | 0;
    const d1 = Math.max(SF[slice * N_FLIP + flip], ST[slice * N_TWIST + twist]);
    if (d1 === 0 && depth < bestLen) {
      let st = cube;
      for (let i = 0; i < depth; i++) st = applyMoveC(st, path[i]);
      const hit = MITM.get(g1KeyOf(st));
      if (hit && depth + hit.len < bestLen) {
        best = Array.from(path.subarray(0, depth)).concat(hit.solve);
        bestLen = depth + hit.len;
        if (bestLen <= 15) { stop = true; return; }
      } else if (depth + 1 < bestLen) {
        const urtodf = MT.merge[permCoord(st.ep, 0, 2) * N_UBTODF + permCoord(st.ep, 3, 5)];
        if (urtodf >= 0) {
          phase2Look(0, Math.min(4, bestLen - depth - 1), urtodf, permCoord(st.cp, 0, 5),
            permCoord(st.ep, 8, 11) % 24, cornerParityOf(st.cp), last, depth);
          if (stop) return;
        }
      }
    }
    if (depth >= 12 || depth + d1 >= bestLen) return;
    if (d1 > 12 - depth) return;
    for (const m of NEXT1[last]) {
      path[depth] = m;
      phase1(depth + 1, TF[flip * 18 + m], TT[twist * 18 + m], TFR[frtobr * 18 + m], (m / 3) | 0);
      if (stop) return;
    }
  }
  phase1(0, flipOf(cube.eo), twistOf(cube.co), permCoord(cube.ep, 8, 11), 6);
  return best;
}

// One representative rotation per cube axis (the subgroup depends only on
// which physical axis plays the U/D role).
const AXIS_REPS = (() => {
  const seen = new Map();
  for (const R of ROTS) {
    const img = rotInvApply(R, [0, 1, 0]);
    const axisKey = img.map(Math.abs).join(',');
    if (!seen.has(axisKey)) seen.set(axisKey, R);
  }
  return [...seen.values()];
})();

// ---------------------------------------------------------------- viewpoints
const moveName = (m) => FACES[(m / 3) | 0] + ['', '2', "'"][m % 3];
// Map a move made in the rotated view back to the original frame.
function unviewMove(m, R) {
  const face = FACES[(m / 3) | 0];
  const nf = FACE_OF_NORMAL[key3(rotInvApply(R, NORMAL[face]))];
  return FACES.indexOf(nf) * 3 + (m % 3);
}
function solveFromViews(facelets, geom) {
  let best = null;
  const consider = (moves) => {
    if (moves && (!best || moves.length < best.length) && geomSolvedAfter(geom, moves)) best = moves;
  };
  const cube = geomToCubie(geom);
  // Sandwich first: it is the only route that has reached optimal lengths.
  consider(solveSandwich(cube, 20, 14000000));
  if (best && best.length <= 16) return best;
  consider(revInvSeq(solveSandwich(invertCubie(cube), 20, 14000000) ?? []));
  if (best && best.length <= 16) return best;
  // Two-phase on the cube as given.
  consider(solveTwoPhase(cube, 8000000, 22));
  if (best && best.length <= 16) return best;
  // Sandwich from the other two axes, both orientations.
  for (const R of AXIS_REPS.slice(1)) {
    const viewCubie = geomToCubie(geomFromFacelets(viewString(facelets, R)));
    const s1 = solveSandwich(viewCubie, 20, 3000000);
    if (s1) consider(s1.map((m) => unviewMove(m, R)));
    const s2 = solveSandwich(invertCubie(viewCubie), 20, 3000000);
    if (s2) consider(revInvSeq(s2).map((m) => unviewMove(m, R)));
    if (best && best.length <= 16) return best;
  }
  // Two-phase from every rotation, and the inverse cube (the v1 portfolio).
  for (const R of ROTS) {
    const viewCubie = geomToCubie(geomFromFacelets(viewString(facelets, R)));
    const s1 = solveTwoPhase(viewCubie, 150000, 21);
    if (s1) consider(s1.map((m) => unviewMove(m, R)));
    const s2 = solveTwoPhase(invertCubie(viewCubie), 150000, 21);
    if (s2) consider(revInvSeq(s2).map((m) => unviewMove(m, R)));
    if (best && best.length <= 16) return best;
  }
  const inv = solveTwoPhase(invertCubie(cube), 5000000, 22);
  if (inv) consider(revInvSeq(inv));
  return best;
}

// ---------------------------------------------------------------- main
const I = process.env.MAKEFUN_INPUT_DIR ?? '/input';
const O = process.env.MAKEFUN_OUTPUT_DIR ?? '/output';
buildTables();
for (const id of readdirSync(I).sort()) {
  const facelets = readFileSync(join(I, id, 'cube.txt'), 'utf8').trim();
  const geom = geomFromFacelets(facelets);
  const best = solveFromViews(facelets, geom);
  mkdirSync(join(O, id), { recursive: true });
  writeFileSync(join(O, id, 'solution.txt'), best ? best.map(moveName).join(' ') + '\n' : '\n');
}
