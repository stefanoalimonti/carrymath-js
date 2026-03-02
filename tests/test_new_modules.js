import { describe, it } from "node:test";
import assert from "node:assert/strict";

import {
  enumerateExact,
  enumerateFloat,
  bulkCovariance,
  verifyLemmaD,
  evenJCorrections,
  inductionStep,
  bfsSimple,
  bfsStates,
  entropyCurve,
  divisorComponent,
  phantomCounts,
  entropyProfile,
  eulerTotient,
  multiplicativeOrder,
  primitiveRoot,
  legendreSymbol,
  discreteLog,
  buildCharacterTable,
  polyRootsMod,
  randomSemiprime,
  randomSemiprimeExact,
  randomPrimeRange,
  carryPolynomialCoeffs,
  carryDifference,
  spectralDet,
  carryProduct,
  modularMatrixRow,
  companionFromSemiprime,
  spectralEigenvalues,
  carryAnalysis,
  offdiagonalCovariance,
  isPrime,
} from "../src/index.js";

// ---- Cross-validation values from Python carrymath ----

describe("enumerate", () => {
  it("enumerateExact K=3: c1 = 1/2", () => {
    const r = enumerateExact(3);
    assert.equal(r.c1.n, 1);
    assert.equal(r.c1.d, 2);
  });

  it("enumerateExact K=3: carry_0 = 0", () => {
    const r = enumerateExact(3);
    assert.equal(r.E_carry[0].n, 0);
  });

  it("enumerateFloat K=3: c1 close to 0.5", () => {
    const r = enumerateFloat(3);
    assert.ok(Math.abs(r.c1 - 0.5) < 1e-10);
  });

  it("enumerateFloat K=4: has variance keys", () => {
    const r = enumerateFloat(4);
    assert.ok(r.varCarry !== undefined);
    assert.ok(r.varConv !== undefined);
    assert.ok(r.covCarryConv !== undefined);
  });
});

describe("covariance", () => {
  it("bulkCovariance K=4: Cov(c_3, v_3) = 1/4", () => {
    const r = bulkCovariance(4);
    assert.equal(r.cov[3].n, 1);
    assert.equal(r.cov[3].d, 4);
  });

  it("bulkCovariance K=4: Cov(c_1, v_1) = 0", () => {
    const r = bulkCovariance(4);
    assert.equal(r.cov[1].n, 0);
  });

  it("verifyLemmaD K=3: holds", () => {
    const r = verifyLemmaD(3);
    assert.equal(r.lemmaDHolds, true);
  });

  it("evenJCorrections K=4: returns fractions for even j", () => {
    const r = evenJCorrections(4);
    assert.ok(r[2] !== undefined);
    assert.ok(r[4] !== undefined);
  });

  it("inductionStep K=4: odd->odd step is 1/4", () => {
    const r = inductionStep(4);
    assert.equal(r[1].n, 1);
    assert.equal(r[1].d, 4);
  });
});

describe("entropy", () => {
  it("bfsSimple N=15: S0 = [1, 2, 4, 8]", () => {
    assert.deepEqual(bfsSimple(15, 4), [1, 2, 4, 8]);
  });

  it("divisorComponent N=15: tau = [0, 0, 2, 4]", () => {
    assert.deepEqual(divisorComponent(15, 4), [0, 0, 2, 4]);
  });

  it("phantomCounts N=15: phantom = [1, 2, 2, 4]", () => {
    assert.deepEqual(phantomCounts(15, 4), [1, 2, 2, 4]);
  });

  it("entropyProfile N=15: all fields present", () => {
    const ep = entropyProfile(15, 4);
    assert.deepEqual(ep.S0, [1, 2, 4, 8]);
    assert.deepEqual(ep.tau, [0, 0, 2, 4]);
    assert.deepEqual(ep.phantom, [1, 2, 2, 4]);
    assert.equal(ep.H.length, 4);
  });

  it("bfsStates N=15: returns array of counts", () => {
    const r = bfsStates(15, 4);
    assert.equal(r.length, 4);
    assert.ok(r[0] > 0);
  });

  it("entropyCurve N=15: returns log2 values", () => {
    const r = entropyCurve(15, 4);
    assert.equal(r.length, 4);
    assert.ok(Math.abs(r[3] - 3.0) < 0.01); // log2(8) = 3
  });
});

describe("number_theory", () => {
  it("eulerTotient(12) = 4", () => {
    assert.equal(eulerTotient(12), 4);
  });

  it("primitiveRoot(7) = 3", () => {
    assert.equal(primitiveRoot(7), 3);
  });

  it("legendreSymbol(2, 7) = 1", () => {
    assert.equal(legendreSymbol(2, 7), 1);
  });

  it("multiplicativeOrder(3, 7) = 6", () => {
    assert.equal(multiplicativeOrder(3, 7), 6);
  });

  it("discreteLog(2, 3, 7) = 2", () => {
    assert.equal(discreteLog(2, 3, 7), 2);
  });

  it("polyRootsMod([7,0,1], 8) = {1,3,5,7}", () => {
    const roots = polyRootsMod([7, 0, 1], 8);
    assert.deepEqual([...roots].sort(), [1, 3, 5, 7]);
  });

  it("buildCharacterTable(7): g=3, phi=6", () => {
    const { g, logTable, phi } = buildCharacterTable(7);
    assert.equal(g, 3);
    assert.equal(phi, 6);
    assert.equal(logTable.get(1), 0);
  });
});

describe("primes (new)", () => {
  it("randomSemiprime returns valid factorization", () => {
    const r = randomSemiprime(20);
    assert.equal(r.N, r.p * r.q);
    assert.ok(isPrime(r.p));
    assert.ok(isPrime(r.q));
  });

  it("randomSemiprimeExact returns correct bit length", () => {
    const r = randomSemiprimeExact(20);
    assert.ok(r !== null);
    let bits = 0n;
    let tmp = r.N;
    while (tmp > 0n) {
      bits++;
      tmp >>= 1n;
    }
    assert.equal(Number(bits), 20);
  });

  it("randomPrimeRange returns prime in range", () => {
    const p = randomPrimeRange(100, 200);
    assert.ok(p >= 100n);
    assert.ok(p < 200n);
    assert.ok(isPrime(p));
  });
});

describe("matrix (new)", () => {
  it("spectralDet 7*11 at s=0.5 matches Python", () => {
    const M = companionFromSemiprime(7, 11, 2);
    const sd = spectralDet(M, 2, 0.5);
    assert.ok(Math.abs(sd - 2.81066017) < 1e-4);
  });

  it("spectralDet with complex s", () => {
    const M = companionFromSemiprime(7, 11, 2);
    const sd = spectralDet(M, 2, { re: 0.5, im: 14.134 });
    assert.ok(typeof sd === "number");
    assert.ok(sd > 0);
  });

  it("spectralDet returnComplex", () => {
    const M = companionFromSemiprime(7, 11, 2);
    const det = spectralDet(M, 2, 0.5, true);
    assert.ok(typeof det.re === "number");
    assert.ok(typeof det.im === "number");
  });

  it("modularMatrixRow(7, 3, 7) matches Python", () => {
    assert.deepEqual(modularMatrixRow(7, 3, 7), [0, 3, 6, 2, 5, 1, 4]);
  });
});

describe("carry (new)", () => {
  it("carryPolynomialCoeffs 7*11 matches Python", () => {
    assert.deepEqual(carryPolynomialCoeffs(7, 11, 2), [0, 0, 1, 1, 1, 1, 1]);
  });

  it("carryDifference returns array", () => {
    const cd = carryDifference(7, 11, 2);
    assert.ok(Array.isArray(cd));
    assert.ok(cd.length > 0);
  });
});

describe("matrix (extra)", () => {
  it("spectralEigenvalues returns sorted by magnitude", () => {
    const eigs = spectralEigenvalues(7, 11, 2);
    assert.ok(eigs.length > 0);
    for (let i = 1; i < eigs.length; i++) {
      const prev = Math.sqrt(eigs[i - 1].re ** 2 + eigs[i - 1].im ** 2);
      const curr = Math.sqrt(eigs[i].re ** 2 + eigs[i].im ** 2);
      assert.ok(prev >= curr - 1e-10);
    }
  });

  it("carryAnalysis returns all keys", () => {
    const r = carryAnalysis(7, 11, 2);
    for (const key of [
      "N",
      "p",
      "q",
      "g",
      "h",
      "f",
      "carries",
      "convolutions",
      "carryPoly",
      "companion",
      "eigenvalues",
      "spectralRadius",
      "traceAnomaly",
    ]) {
      assert.ok(key in r, `missing key: ${key}`);
    }
    assert.strictEqual(r.N, 77);
    assert.strictEqual(r.traceAnomaly, 1);
  });

  it("carryProduct returns a number", () => {
    const z = carryProduct(77, 0.5, [2, 3], 2, 5);
    assert.ok(typeof z === "number");
    assert.ok(z > 0);
  });
});

describe("covariance (extra)", () => {
  it("offdiagonalCovariance returns j->i map", () => {
    const r = offdiagonalCovariance(3);
    assert.ok(r[2] !== undefined);
    assert.ok(r[2][0] !== undefined);
    assert.ok(typeof r[2][0].n === "number");
  });
});
