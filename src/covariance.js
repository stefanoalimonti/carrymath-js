/**
 * Exact covariance computation for the carry chain.
 * Uses rational arithmetic (numerator/denominator pairs) for exact results.
 */

function _gcd(a, b) {
  a = Math.abs(a);
  b = Math.abs(b);
  while (b) {
    [a, b] = [b, a % b];
  }
  return a;
}

function frac(n, d = 1) {
  if (d < 0) {
    n = -n;
    d = -d;
  }
  const g = _gcd(Math.abs(n), Math.abs(d)) || 1;
  return { n: n / g, d: d / g };
}

function fadd(a, b) {
  return frac(a.n * b.d + b.n * a.d, a.d * b.d);
}
function fsub(a, b) {
  return frac(a.n * b.d - b.n * a.d, a.d * b.d);
}
function fmul(a, b) {
  return frac(a.n * b.n, a.d * b.d);
}
function fdiv(a, b) {
  return frac(a.n * b.d, a.d * b.n);
}
function feq(a, b) {
  return a.n === b.n && a.d === b.d;
}

const FZERO = frac(0);

function _enumerateCov(K) {
  const nConfigs = 1 << (2 * K);
  const D = K + 1;
  const N = frac(nConfigs);

  const Ec = Array.from({ length: D + 1 }, () => FZERO);
  const Ev = Array.from({ length: D }, () => FZERO);
  const Ecv = Array.from({ length: D }, () => FZERO);

  for (let cfg = 0; cfg < nConfigs; cfg++) {
    const g = [1];
    const h = [1];
    for (let i = 0; i < K; i++) g.push((cfg >> (2 * K - 1 - i)) & 1);
    for (let i = 0; i < K; i++) h.push((cfg >> (K - 1 - i)) & 1);

    const carries = [0];
    for (let j = 0; j < D; j++) {
      let cv = 0;
      for (let i = 0; i <= j; i++) {
        if (i < D && j - i < D) cv += g[i] * h[j - i];
      }
      carries.push(Math.floor((cv + carries[carries.length - 1]) / 2));
      Ev[j] = fadd(Ev[j], frac(cv));
      Ecv[j] = fadd(Ecv[j], frac(carries[j] * cv));
    }
    for (let j = 0; j <= D; j++) {
      Ec[j] = fadd(Ec[j], frac(carries[j]));
    }
  }

  return {
    Ec: Ec.map((e) => fdiv(e, N)),
    Ev: Ev.map((e) => fdiv(e, N)),
    Ecv: Ecv.map((e) => fdiv(e, N)),
  };
}

/**
 * Exact Cov(carry_j, conv_j) for all j at window size K.
 * @param {number} K
 * @returns {{ cov: Array<{n:number,d:number}>, E_carry: Array, E_conv: Array, K: number, D: number, formulaCheck: object }}
 */
export function bulkCovariance(K) {
  const D = K + 1;
  const { Ec, Ev, Ecv } = _enumerateCov(K);
  const cov = [];
  for (let j = 0; j < D; j++) {
    cov.push(fsub(Ecv[j], fmul(Ec[j], Ev[j])));
  }

  const formulaCheck = {};
  for (let j = 3; j < D; j += 2) {
    const expected = frac(j - 1, 8);
    formulaCheck[j] = {
      computed: cov[j],
      formula: expected,
      match: feq(cov[j], expected),
    };
  }

  return { cov, E_carry: Ec, E_conv: Ev, K, D, formulaCheck };
}

/**
 * Cov(carry_j, g_i h_{j-i}) for all (j, i) pairs (Lemma D verification).
 * @param {number} K
 * @returns {object} result[j][i] = {n, d} fraction
 */
export function offdiagonalCovariance(K) {
  const nConfigs = 1 << (2 * K);
  const D = K + 1;
  const N = frac(nConfigs);

  const Ec = Array.from({ length: D + 1 }, () => FZERO);
  const Egh = {};
  const Ecgh = {};

  for (let cfg = 0; cfg < nConfigs; cfg++) {
    const g = [1];
    const h = [1];
    for (let i = 0; i < K; i++) g.push((cfg >> (2 * K - 1 - i)) & 1);
    for (let i = 0; i < K; i++) h.push((cfg >> (K - 1 - i)) & 1);

    const carries = [0];
    for (let j = 0; j < D; j++) {
      let cv = 0;
      for (let i = 0; i <= j; i++) {
        if (i < D && j - i < D) cv += g[i] * h[j - i];
      }
      carries.push(Math.floor((cv + carries[carries.length - 1]) / 2));
    }
    for (let j = 0; j <= D; j++) {
      Ec[j] = fadd(Ec[j], frac(carries[j]));
    }
    for (let j = 1; j < D; j++) {
      for (let i = 0; i <= j; i++) {
        if (i < D && j - i < D) {
          const key = `${j},${i}`;
          const prod = g[i] * h[j - i];
          Egh[key] = fadd(Egh[key] || FZERO, frac(prod));
          Ecgh[key] = fadd(Ecgh[key] || FZERO, frac(carries[j] * prod));
        }
      }
    }
  }

  const EcNorm = Ec.map((e) => fdiv(e, N));
  for (const key of Object.keys(Egh)) {
    Egh[key] = fdiv(Egh[key], N);
    Ecgh[key] = fdiv(Ecgh[key], N);
  }

  const result = {};
  for (let j = 1; j < D; j++) {
    result[j] = {};
    for (let i = 0; i <= j; i++) {
      if (i < D && j - i < D) {
        const key = `${j},${i}`;
        result[j][i] = fsub(Ecgh[key], fmul(EcNorm[j], Egh[key]));
      }
    }
  }
  return result;
}

/**
 * Verify Lemma D: Cov(carry_j, g_i h_{j-i}) = 1/8 for off-diagonal.
 * @param {number} K
 * @returns {{ K: number, D: number, lemmaDHolds: boolean, nInteriorOffdiag: number, nMatch: number }}
 */
export function verifyLemmaD(K) {
  const eighth = frac(1, 8);
  const result = offdiagonalCovariance(K);
  const D = K + 1;
  let allMatch = true;
  let nInterior = 0;
  let nMatch = 0;

  for (let j = 1; j < D; j++) {
    for (const iStr of Object.keys(result[j])) {
      const i = Number(iStr);
      const isDiag = i === j - i;
      const isBoundary = i === 0 || i === j;
      if (!isDiag && !isBoundary) {
        nInterior++;
        if (feq(result[j][i], eighth)) {
          nMatch++;
        } else {
          allMatch = false;
        }
      }
    }
  }

  return { K, D, lemmaDHolds: allMatch, nInteriorOffdiag: nInterior, nMatch };
}

/**
 * Even-j corrections: epsilon_j = Cov(c_j, v_j) - (j-1)/8.
 * @param {number} K
 * @returns {object} { j: {n, d} }
 */
export function evenJCorrections(K) {
  const r = bulkCovariance(K);
  const corrections = {};
  for (let j = 2; j < r.D; j += 2) {
    corrections[j] = fsub(r.cov[j], frac(j - 1, 8));
  }
  return corrections;
}

/**
 * Induction step: Delta = Cov(c_{j+2}, v_{j+2}) - Cov(c_j, v_j).
 * @param {number} K
 * @returns {object} { j: {n, d} }
 */
export function inductionStep(K) {
  const r = bulkCovariance(K);
  const deltas = {};
  for (let j = 1; j < r.D - 2; j++) {
    deltas[j] = fsub(r.cov[j + 2], r.cov[j]);
  }
  return deltas;
}
