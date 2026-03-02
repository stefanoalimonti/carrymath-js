/**
 * BFS entropy computation for carry-chain factorization.
 */

/**
 * Simplified BFS: valid (p_partial, q_partial) pairs at each position.
 * @param {number} N - the semiprime
 * @param {number} [maxPos] - max position (default: bit length of N)
 * @returns {number[]}
 */
export function bfsSimple(N, maxPos = null) {
  if (maxPos === null) {
    maxPos = 0;
    let tmp = N;
    while (tmp > 0) {
      maxPos++;
      tmp >>= 1;
    }
  }
  const counts = [];
  for (let k = 1; k <= maxPos; k++) {
    const mod = 1 << k;
    const nMod = N % mod;
    let count = 0;
    for (let p = 1; p < mod; p += 2) {
      const pInv = _modInverse(p, mod);
      if (pInv === null) continue;
      const q = (nMod * pInv) % mod;
      if (q % 2 === 1 && (p * q) % mod === nMod) count++;
    }
    counts.push(count);
  }
  return counts;
}

function _modInverse(a, m) {
  let [old_r, r] = [a, m];
  let [old_s, s] = [1, 0];
  while (r !== 0) {
    const q = Math.floor(old_r / r);
    [old_r, r] = [r, old_r - q * r];
    [old_s, s] = [s, old_s - q * s];
  }
  if (old_r !== 1) return null;
  return ((old_s % m) + m) % m;
}

/**
 * BFS enumeration of valid carry-chain states at each position.
 * @param {number} N
 * @param {number} [maxPos]
 * @returns {number[]}
 */
export function bfsStates(N, maxPos = null) {
  if (maxPos === null) {
    maxPos = 0;
    let tmp = N;
    while (tmp > 0) {
      maxPos++;
      tmp >>= 1;
    }
  }
  let states = new Set();
  for (let a = 0; a < 2; a++) {
    for (let b = 0; b < 2; b++) {
      const prodBit = a * b;
      if (prodBit % 2 === N % 2) {
        states.add(`${a},${b},${Math.floor(prodBit / 2)}`);
      }
    }
  }
  const counts = [states.size];
  for (let k = 1; k < maxPos; k++) {
    const nextStates = new Set();
    for (const key of states) {
      const [pp, qq, cin] = key.split(",").map(Number);
      for (let a = 0; a < 2; a++) {
        for (let b = 0; b < 2; b++) {
          const newP = pp | (a << k);
          const newQ = qq | (b << k);
          let colSum = 0;
          for (let i = 0; i <= k; i++) {
            colSum += ((newP >> i) & 1) * ((newQ >> (k - i)) & 1);
          }
          colSum += cin;
          const digit = colSum % 2;
          if (digit === ((N >> k) & 1)) {
            nextStates.add(`${newP},${newQ},${Math.floor(colSum / 2)}`);
          }
        }
      }
    }
    states = nextStates;
    counts.push(states.size);
  }
  return counts;
}

/**
 * H(k) = log2(S0(k)) at each position.
 * @param {number} N
 * @param {number} [maxPos]
 * @returns {number[]}
 */
export function entropyCurve(N, maxPos = null) {
  return bfsSimple(N, maxPos).map((c) => (c > 0 ? Math.log2(c) : 0));
}

/**
 * Divisor component tau(M_k).
 * @param {number} N
 * @param {number} [maxPos]
 * @returns {number[]}
 */
export function divisorComponent(N, maxPos = null) {
  if (maxPos === null) {
    maxPos = 0;
    let tmp = N;
    while (tmp > 0) {
      maxPos++;
      tmp >>= 1;
    }
  }
  const tau = [];
  for (let k = 1; k <= maxPos; k++) {
    const mod = 1 << k;
    const mK = N % (mod * 2);
    let count = 0;
    for (let d = 1; d < mod; d++) {
      if (mK % d === 0) {
        const q = Math.floor(mK / d);
        if (q >= 1 && q < mod) count++;
      }
    }
    tau.push(count);
  }
  return tau;
}

/**
 * Phantom state count: Phi(k) = S0(k) - tau(M_k).
 * @param {number} N
 * @param {number} [maxPos]
 * @returns {number[]}
 */
export function phantomCounts(N, maxPos = null) {
  const s0 = bfsSimple(N, maxPos);
  const tau = divisorComponent(N, maxPos);
  return s0.map((s, i) => s - tau[i]);
}

/**
 * Complete entropy profile.
 * @param {number} N
 * @param {number} [maxPos]
 * @returns {{ S0: number[], tau: number[], phantom: number[], H: number[], phantomRatio: number[] }}
 */
export function entropyProfile(N, maxPos = null) {
  const S0 = bfsSimple(N, maxPos);
  const tau = divisorComponent(N, maxPos);
  const phantom = S0.map((s, i) => s - tau[i]);
  const H = S0.map((s) => (s > 0 ? Math.log2(s) : 0));
  const phantomRatio = phantom.map((p, i) => (S0[i] > 0 ? p / S0[i] : 0));
  return { S0, tau, phantom, H, phantomRatio };
}
