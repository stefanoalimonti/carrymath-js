import { describe, it } from "node:test";
import assert from "node:assert/strict";

import {
  toDigits,
  fromDigits,
  toBitsMsb,
  evalPoly,
  evalPolyBig,
  evalPolyMod,
} from "../src/digits.js";

import { isPrime, sieve, randomPrime } from "../src/primes.js";

import {
  convAt,
  convolution,
  carryChain,
  carryChainWithConv,
  carryPolynomial,
  CarryChain,
} from "../src/carry.js";

import { companionMatrix, quotientPolynomial, companionFromSemiprime } from "../src/matrix.js";

// digits

describe("toDigits", () => {
  it("base 2 decomposition", () => {
    assert.deepStrictEqual(toDigits(13, 2), [1, 0, 1, 1]);
  });

  it("base 10 decomposition", () => {
    assert.deepStrictEqual(toDigits(1234, 10), [4, 3, 2, 1]);
  });

  it("n = 0 returns [0]", () => {
    assert.deepStrictEqual(toDigits(0, 2), [0]);
  });

  it("accepts BigInt input", () => {
    assert.deepStrictEqual(toDigits(255n, 16), [15, 15]);
  });

  it("negative input throws RangeError", () => {
    assert.throws(() => toDigits(-1), RangeError);
    assert.throws(() => toDigits(-5n), RangeError);
  });
});

describe("fromDigits", () => {
  it("roundtrip with toDigits (base 2)", () => {
    for (const val of [0, 1, 13, 255, 1024]) {
      assert.strictEqual(fromDigits(toDigits(val, 2), 2), BigInt(val));
    }
  });

  it("roundtrip with toDigits (base 10)", () => {
    for (const val of [0, 9, 1234, 99999]) {
      assert.strictEqual(fromDigits(toDigits(val, 10), 10), BigInt(val));
    }
  });
});

describe("toBitsMsb", () => {
  it("known values", () => {
    assert.deepStrictEqual(toBitsMsb(13), [1, 1, 0, 1]);
    assert.deepStrictEqual(toBitsMsb(1), [1]);
    assert.deepStrictEqual(toBitsMsb(8), [1, 0, 0, 0]);
  });

  it("n = 0 returns [0]", () => {
    assert.deepStrictEqual(toBitsMsb(0), [0]);
  });

  it("accepts BigInt", () => {
    assert.deepStrictEqual(toBitsMsb(255n), [1, 1, 1, 1, 1, 1, 1, 1]);
  });
});

describe("evalPoly", () => {
  it("evaluates small polynomial", () => {
    assert.strictEqual(evalPoly([3, 2, 1], 2), 11);
  });

  it("empty coefficients returns 0", () => {
    assert.strictEqual(evalPoly([], 5), 0);
  });
});

describe("evalPolyBig", () => {
  it("BigInt evaluation", () => {
    assert.strictEqual(evalPolyBig([3, 2, 1], 2), 11n);
  });

  it("empty coefficients returns 0n", () => {
    assert.strictEqual(evalPolyBig([], 5), 0n);
  });

  it("large values", () => {
    assert.strictEqual(evalPolyBig([1, 0, 1], 10n), 101n);
  });
});

describe("evalPolyMod", () => {
  it("correct modular evaluation", () => {
    assert.strictEqual(evalPolyMod([3, 2, 1], 2, 7), 4n);
  });

  it("result is always non-negative", () => {
    assert.ok(evalPolyMod([1, -3], 5, 7) >= 0n);
  });
});

// primes

describe("isPrime", () => {
  it("known primes", () => {
    for (const p of [2, 3, 5, 7, 11, 97]) {
      assert.strictEqual(isPrime(p), true, `${p} should be prime`);
    }
  });

  it("known composites", () => {
    for (const n of [0, 1, 4, 9, 100]) {
      assert.strictEqual(isPrime(n), false, `${n} should not be prime`);
    }
  });

  it("accepts BigInt", () => {
    assert.strictEqual(isPrime(97n), true);
  });
});

describe("sieve", () => {
  it("primes up to 20", () => {
    assert.deepStrictEqual(sieve(20), [2, 3, 5, 7, 11, 13, 17, 19]);
  });

  it("limit < 2 returns empty", () => {
    assert.deepStrictEqual(sieve(1), []);
  });
});

describe("randomPrime", () => {
  it("returns a prime of correct bit length", () => {
    const p = randomPrime(16);
    assert.strictEqual(isPrime(p), true);
    assert.ok(p >= 1n << 15n, "high bit should be set");
    assert.ok(p < 1n << 16n, "should fit in 16 bits");
  });
});

// carry

describe("convAt", () => {
  it("basic cases", () => {
    assert.strictEqual(convAt([1, 2], [3, 4], 0), 3);
    assert.strictEqual(convAt([1, 2], [3, 4], 1), 10);
    assert.strictEqual(convAt([1, 2], [3, 4], 2), 8);
  });

  it("j beyond both arrays returns 0", () => {
    assert.strictEqual(convAt([1], [1], 5), 0);
  });
});

describe("convolution", () => {
  it("[1,1]*[1,1] = [1,2,1]", () => {
    assert.deepStrictEqual(convolution([1, 1], [1, 1]), [1, 2, 1]);
  });

  it("[1,2,3]*[1,1] = [1,3,5,3]", () => {
    assert.deepStrictEqual(convolution([1, 2, 3], [1, 1]), [1, 3, 5, 3]);
  });

  it("single element", () => {
    assert.deepStrictEqual(convolution([5], [3]), [15]);
  });
});

describe("carryChain", () => {
  it("3*5=15 known carries", () => {
    const g = toDigits(3, 2);
    const h = toDigits(5, 2);
    assert.deepStrictEqual(carryChain(g, h), [0, 0, 0, 0, 0]);
  });

  it("7*11=77 known carries", () => {
    const g = toDigits(7, 2);
    const h = toDigits(11, 2);
    assert.deepStrictEqual(carryChain(g, h), [0, 0, 1, 1, 1, 1, 1]);
  });

  it("first carry is always 0", () => {
    assert.strictEqual(carryChain([1, 1], [1, 1])[0], 0);
  });
});

describe("carryChainWithConv", () => {
  it("returns carries and convs", () => {
    const { carries, convs } = carryChainWithConv([1, 1], [1, 1]);
    assert.ok(Array.isArray(carries));
    assert.ok(Array.isArray(convs));
    assert.deepStrictEqual(convs, [1, 2, 1]);
    assert.strictEqual(carries[0], 0);
  });
});

describe("carryPolynomial", () => {
  it("CRT identity for several semiprimes", () => {
    for (const [p, q] of [
      [3, 5],
      [7, 11],
      [13, 17],
    ]) {
      const cp = carryPolynomial(p, q);
      const gd = toDigits(p);
      const hd = toDigits(q);
      const fd = toDigits(p * q);
      for (const x of [3n, 10n, 100n]) {
        const lhs = evalPolyBig(gd, x) * evalPolyBig(hd, x);
        const rhs = evalPolyBig(fd, x) + (x - 2n) * evalPolyBig(cp, x);
        assert.strictEqual(lhs, rhs, `CRT failed for ${p}*${q} at x=${x}`);
      }
    }
  });
});

describe("CarryChain class", () => {
  it("fromIntegers constructs correctly", () => {
    const cc = CarryChain.fromIntegers(7, 5);
    assert.strictEqual(cc.carries[0], 0);
    assert.ok(cc.D > 0);
  });

  it("productDigits roundtrip", () => {
    const cc = CarryChain.fromIntegers(7, 11);
    const n = fromDigits(cc.productDigits, 2);
    assert.strictEqual(n, 77n);
  });

  it("traceAnomaly returns expected values", () => {
    const cc = CarryChain.fromIntegers(7, 11);
    assert.strictEqual(cc.traceAnomaly(), 1);

    const cc2 = CarryChain.fromIntegers(3, 5);
    assert.strictEqual(cc2.traceAnomaly(), 0);
  });
});

// matrix

describe("companionMatrix", () => {
  it("correct shape for degree-3 polynomial", () => {
    const M = companionMatrix([1, 2, 3, 1]);
    assert.strictEqual(M.length, 3);
    assert.strictEqual(M[0].length, 3);
  });

  it("single coefficient returns [[0]]", () => {
    assert.deepStrictEqual(companionMatrix([5]), [[0]]);
  });
});

describe("quotientPolynomial", () => {
  it("basic synthetic division", () => {
    // d(x) = 0 + 2x + 1x^2 + 1x^3 + 1x^4 + 1x^5 - 1x^6 has d(2)=0
    const q = quotientPolynomial([0, 2, 1, 1, 1, 1, -1], 2);
    assert.ok(Array.isArray(q));
    assert.strictEqual(q.length, 6);
  });

  it("single coefficient returns [0]", () => {
    assert.deepStrictEqual(quotientPolynomial([0]), [0]);
  });
});

describe("companionFromSemiprime", () => {
  it("does not throw for small primes", () => {
    assert.doesNotThrow(() => companionFromSemiprime(7, 11));
  });

  it("returns a 2D array", () => {
    const M = companionFromSemiprime(13, 17);
    assert.ok(Array.isArray(M));
    assert.ok(Array.isArray(M[0]));
  });
});
