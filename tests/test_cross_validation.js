import { describe, it } from "node:test";
import assert from "node:assert/strict";

import {
  toDigits,
  fromDigits,
  evalPolyBig,
  carryChain,
  convolution,
  carryPolynomial,
  CarryChain,
} from "../src/index.js";

function arrEq(a, b) {
  return a.length === b.length && a.every((v, i) => v === b[i]);
}

const VECTORS = [
  {
    p: 3,
    q: 5,
    N: 15n,
    g_digits: [1, 1],
    h_digits: [1, 0, 1],
    carries: [0, 0, 0, 0, 0],
    convolution_expected: [1, 1, 1, 1],
    carry_poly: [0],
    trace_anomaly: 0,
  },
  {
    p: 7,
    q: 11,
    N: 77n,
    g_digits: [1, 1, 1],
    h_digits: [1, 1, 0, 1],
    carries: [0, 0, 1, 1, 1, 1, 1],
    convolution_expected: [1, 2, 2, 2, 1, 1],
    carry_poly: [0, -1, -1, -1, -1, -1],
    trace_anomaly: 1,
  },
  {
    p: 13,
    q: 17,
    N: 221n,
    g_digits: [1, 0, 1, 1],
    h_digits: [1, 0, 0, 0, 1],
    carries: [0, 0, 0, 0, 0, 0, 0, 0, 0],
    convolution_expected: [1, 0, 1, 1, 1, 0, 1, 1],
    carry_poly: [0],
    trace_anomaly: 0,
  },
  {
    p: 127,
    q: 131,
    N: 16637n,
    g_digits: [1, 1, 1, 1, 1, 1, 1],
    h_digits: [1, 1, 0, 0, 0, 0, 0, 1],
    carries: [0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1],
    trace_anomaly: 1,
  },
  {
    p: 1009,
    q: 1013,
    N: 1022117n,
    carries_prefix: [0, 0, 0, 0, 0, 1, 1, 2, 2, 3],
    trace_anomaly: 2,
  },
  {
    p: 65537,
    q: 65539,
    N: 4295229443n,
    g_digits: [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1],
    h_digits: [1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1],
    carries_prefix: [0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    trace_anomaly: 0,
  },
  {
    p: 4294967311n,
    q: 4294967357n,
    N: 18446744400127067027n,
    carries_prefix: [0, 0, 0, 1, 2, 2, 3, 3, 2, 1],
    carry_poly_prefix: [0, 0, -1, -2, -2, -3, -3, -2, -1, 0],
    trace_anomaly: 0,
  },
];

describe("Cross-validation vectors", () => {
  for (const v of VECTORS) {
    const p = v.p,
      q = v.q;
    const N = typeof v.N === "bigint" ? v.N : BigInt(v.N);
    const label = `${p}*${q}=${N}`;

    describe(label, () => {
      const gd = toDigits(p, 2);
      const hd = toDigits(q, 2);

      if (v.g_digits) {
        it("toDigits(p)", () => {
          assert.ok(arrEq(gd, v.g_digits));
        });
        it("toDigits(q)", () => {
          assert.ok(arrEq(hd, v.h_digits));
        });
      }

      it("fromDigits roundtrip p", () => {
        assert.strictEqual(fromDigits(gd, 2), BigInt(p));
      });

      it("fromDigits roundtrip q", () => {
        assert.strictEqual(fromDigits(hd, 2), BigInt(q));
      });

      const carries = carryChain(gd, hd);
      if (v.carries) {
        it("carryChain exact", () => {
          assert.ok(arrEq(carries, v.carries));
        });
      }
      if (v.carries_prefix) {
        it("carryChain prefix", () => {
          const prefix = carries.slice(0, v.carries_prefix.length);
          assert.ok(arrEq(prefix, v.carries_prefix));
        });
      }

      if (v.convolution_expected) {
        it("convolution", () => {
          const conv = convolution(gd, hd);
          assert.ok(arrEq(conv, v.convolution_expected));
        });
      }

      const cpoly = carryPolynomial(p, q);
      if (v.carry_poly) {
        it("carryPolynomial exact", () => {
          assert.ok(arrEq(cpoly, v.carry_poly));
        });
      }
      if (v.carry_poly_prefix) {
        it("carryPolynomial prefix", () => {
          const prefix = cpoly.slice(0, v.carry_poly_prefix.length);
          assert.ok(arrEq(prefix, v.carry_poly_prefix));
        });
      }

      it("CRT identity", () => {
        const fd = toDigits(N, 2);
        for (const x of [3n, 10n, 100n]) {
          const lhs = evalPolyBig(gd, x) * evalPolyBig(hd, x);
          const rhs = evalPolyBig(fd, x) + (x - 2n) * evalPolyBig(cpoly, x);
          assert.strictEqual(lhs, rhs, `CRT at x=${x}`);
        }
      });

      it("productDigits -> N", () => {
        const cc = CarryChain.fromIntegers(p, q);
        const productN = fromDigits(cc.productDigits, 2);
        assert.strictEqual(productN, N);
      });

      if (v.trace_anomaly !== undefined) {
        it("traceAnomaly", () => {
          const cc = CarryChain.fromIntegers(p, q);
          assert.strictEqual(cc.traceAnomaly(), v.trace_anomaly);
        });
      }
    });
  }
});
