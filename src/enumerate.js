/**
 * Exact enumeration over 2^{2K} bit configurations.
 */

function _gcd(a, b) {
  a = Math.abs(a);
  b = Math.abs(b);
  while (b) {
    [a, b] = [b, a % b];
  }
  return a;
}

class Frac {
  constructor(n, d = 1) {
    if (d < 0) {
      n = -n;
      d = -d;
    }
    const g = _gcd(Math.abs(n), Math.abs(d)) || 1;
    this.n = n / g;
    this.d = d / g;
  }
  add(o) {
    return new Frac(this.n * o.d + o.n * this.d, this.d * o.d);
  }
  sub(o) {
    return new Frac(this.n * o.d - o.n * this.d, this.d * o.d);
  }
  mul(o) {
    return new Frac(this.n * o.n, this.d * o.d);
  }
  eq(o) {
    return this.n === o.n && this.d === o.d;
  }
  toNumber() {
    return this.n / this.d;
  }
  toString() {
    return this.d === 1 ? `${this.n}` : `${this.n}/${this.d}`;
  }
}

const ZERO = new Frac(0);

/**
 * Exact enumeration of all 2^{2K} configurations.
 * Returns exact rational expectations as {n, d} (numerator/denominator) objects.
 * @param {number} K - number of free bit pairs
 * @returns {{ E_carry: Array<{n:number,d:number}>, E_conv: Array<{n:number,d:number}>, c1: {n:number,d:number}, K: number, D: number }}
 */
export function enumerateExact(K) {
  const nConfigs = 1 << (2 * K);
  const D = K + 1;
  const N = new Frac(nConfigs);

  const E_carry = Array.from({ length: D + 1 }, () => ZERO);
  const E_conv = Array.from({ length: D }, () => ZERO);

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
      E_conv[j] = E_conv[j].add(new Frac(cv));
    }
    for (let j = 0; j <= D; j++) {
      E_carry[j] = E_carry[j].add(new Frac(carries[j]));
    }
  }

  const rCarry = E_carry.map((e) => {
    const r = new Frac(e.n, e.d * N.n);
    return { n: r.n, d: r.d };
  });
  const rConv = E_conv.map((e) => {
    const r = new Frac(e.n, e.d * N.n);
    return { n: r.n, d: r.d };
  });
  const c1 = rCarry[D - 1];

  return { E_carry: rCarry, E_conv: rConv, c1, K, D };
}

/**
 * Float-based enumeration (faster, not exact).
 * @param {number} K
 * @returns {{ carries: number[], convs: number[], c1: number, covCarryConv: number[], K: number, D: number }}
 */
export function enumerateFloat(K) {
  const nConfigs = 1 << (2 * K);
  const D = K + 1;

  const E_carry = new Float64Array(D + 1);
  const E_conv = new Float64Array(D);
  const E_cc = new Float64Array(D);
  const E_c2 = new Float64Array(D + 1);
  const E_v2 = new Float64Array(D);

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
      E_conv[j] += cv;
      E_cc[j] += carries[j] * cv;
      E_v2[j] += cv * cv;
    }
    for (let j = 0; j <= D; j++) {
      E_carry[j] += carries[j];
      E_c2[j] += carries[j] * carries[j];
    }
  }

  const N = nConfigs;
  const rCarry = Array.from(E_carry, (v) => v / N);
  const rConv = Array.from(E_conv, (v) => v / N);
  const rCc = Array.from(E_cc, (v) => v / N);
  const rC2 = Array.from(E_c2, (v) => v / N);
  const rV2 = Array.from(E_v2, (v) => v / N);
  const cov = rCc.map((cc, j) => cc - rCarry[j] * rConv[j]);

  return {
    carries: rCarry,
    convs: rConv,
    c1: rCarry[D - 1],
    covCarryConv: cov,
    varCarry: rC2.map((c2, j) => c2 - rCarry[j] * rCarry[j]),
    varConv: rV2.map((v2, j) => v2 - rConv[j] * rConv[j]),
    K,
    D,
  };
}
