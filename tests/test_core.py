import math
import unittest
from collections import Counter
from fractions import Fraction

from pownei_lab.core import (
    LOSS_BOUNDS, THM63_EXAMPLE, THM63_P, THM63_Q, consecutive_powerful,
    count_odd_full, count_square_case, crt, enum_odd_full,
    exponent_pattern_ok_2k, factorize, gain_g, iroot, is_k_full,
    is_powerful, is_powerful_strip, is_prime, lemma32_constants,
    odd_min_exponent, odd_part_k_full, powerful_upto, primitive_divisor_count,
    prop41_bound_exponent, prop52_search, primes_upto, r_y, run_table,
    tau, tau_sieve, theorem14_search, theorem62_example,
)


class TestFactorisation(unittest.TestCase):
    def test_factorize(self):
        self.assertEqual(factorize(57122), {2: 1, 13: 4})
        self.assertEqual(factorize(57121), {239: 2})
        self.assertEqual(factorize(1), {})
        self.assertEqual(factorize(2 * 13 ** 4 * 239 ** 2),
                         {2: 1, 13: 4, 239: 2})

    def test_tau(self):
        self.assertEqual(tau(57122), 10)
        self.assertEqual(tau(57120), 96)
        self.assertEqual(tau(2 * 239 ** 4), 10)
        self.assertEqual(tau(1), 1)

    def test_tau_sieve_matches(self):
        taus = tau_sieve(5000)
        for m in range(1, 5001):
            self.assertEqual(taus[m], tau(m))

    def test_is_prime(self):
        self.assertTrue(is_prime(239))
        self.assertFalse(is_prime(239 ** 2))
        self.assertTrue(is_prime(THM63_EXAMPLE[0]))
        self.assertTrue(is_prime(THM63_EXAMPLE[1]))

    def test_iroot(self):
        for n, k in [(10 ** 30, 4), (2 ** 99, 6), (123456789, 3), (0, 4)]:
            r = iroot(n, k)
            self.assertLessEqual(r ** k, max(n, 0))
            self.assertGreater((r + 1) ** k, n)


class TestPowerful(unittest.TestCase):
    def test_is_powerful(self):
        self.assertTrue(is_powerful(1))
        self.assertTrue(is_powerful(8))
        self.assertTrue(is_powerful(9))
        self.assertTrue(is_powerful(288))
        self.assertFalse(is_powerful(12))
        self.assertFalse(is_powerful(57122))

    def test_k_full(self):
        self.assertTrue(is_k_full(16, 4))
        self.assertTrue(odd_part_k_full(57122, 4))
        self.assertFalse(odd_part_k_full(12167, 4))  # 23^3
        self.assertTrue(odd_part_k_full(12167, 3))
        self.assertEqual(odd_min_exponent(57122), 4)
        self.assertEqual(odd_min_exponent(8), None)
        self.assertEqual(r_y(2 * 13 ** 5 * 17 ** 4), 13)

    def test_powerful_upto(self):
        pw = powerful_upto(100)
        self.assertEqual(pw[:10], [1, 4, 8, 9, 16, 25, 27, 32, 36, 49])
        self.assertTrue(all(is_powerful(n) for n in pw))

    def test_consecutive_powerful(self):
        pairs = consecutive_powerful(10 ** 6)
        self.assertEqual(pairs[0], (8, 9))
        self.assertEqual(len(pairs), 8)
        # Corollary 1.5: each member has a prime exponent exactly 2 or 3
        for x, y in pairs:
            for n in (x, y):
                self.assertIn(min(factorize(n).values()), (2, 3))

    def test_strip_test_matches_factorisation(self):
        primes = primes_upto(64)
        for x in range(2, 5000):
            self.assertEqual(is_powerful_strip(x, 64, primes),
                             is_powerful(x), x)


class TestTheorem12(unittest.TestCase):
    def test_no_violation_small(self):
        taus = tau_sieve(200000)
        bad = [n for n in range(2, 200000, 2)
               if taus[n] % 12 in (2, 10) and taus[n + 2] % 12 in (2, 10)]
        self.assertEqual(bad, [])

    def test_exponent_pattern(self):
        taus = tau_sieve(50000)
        checked = 0
        for m in range(2, 50001):
            k = taus[m]
            if k % 2 == 0 and math.gcd(k // 2, 6) == 1 and k > 2:
                checked += 1
                self.assertTrue(exponent_pattern_ok_2k(m), m)
        self.assertGreater(checked, 100)

    def test_runs(self):
        best, first_triple = run_table(200000)
        # no triple for k = 10, 14 (classes +-2 mod 12) in this range
        self.assertNotIn(10, first_triple)
        self.assertNotIn(14, first_triple)
        self.assertEqual(best[6][0] >= 4, True)
        self.assertEqual(first_triple[4], 33)


class TestFiniteClassification(unittest.TestCase):
    def test_enum_odd_full(self):
        vals = enum_odd_full((1 << 30) - 1)
        self.assertEqual(len(vals), 262)
        self.assertTrue(all(odd_part_k_full(v, 4) and v % 2 == 1
                            for v in vals))

    def test_count_odd_full_matches_enum(self):
        for d in (30, 40, 50):
            self.assertEqual(count_odd_full((1 << d) - 1),
                             len(enum_odd_full((1 << d) - 1)))

    def test_count_odd_full_paper_values(self):
        # Section 5, a = 0 row and Proposition 5.2 count
        self.assertEqual(count_odd_full((1 << 70) - 1), 385641)

    def test_square_case_counts(self):
        self.assertEqual(count_square_case(80, 1), 704489)
        self.assertEqual(
            sum(count_square_case(80, a) for a in range(2, 80, 2)),
            2017679)

    def test_theorem14_search(self):
        total, hits = theorem14_search(40)
        self.assertEqual(hits, [(9, 8), (57121, 57122)])
        self.assertGreater(total, 9000)

    def test_prop52(self):
        self.assertEqual(prop52_search(60), [(11, 243)])


class TestConstants(unittest.TestCase):
    def test_lemma32(self):
        c = lemma32_constants()
        self.assertGreater(c["rho"], 0.1359)
        self.assertGreater(c["eta"], 0.1405)
        self.assertLess(c["phi"], -0.426)
        self.assertAlmostEqual(c["margin"], 0.0109, places=3)

    def test_gain_closed_form(self):
        c = lemma32_constants()
        self.assertAlmostEqual(gain_g(1, 0.75, c["w0"], 0.0), c["g0"],
                               places=12)
        self.assertAlmostEqual(
            gain_g(1, 0.75, c["w1"], math.log(2) / 2), c["g1"], places=12)
        # zero weight, d <= 0: gain d/2 (Lemma 3.2 first sentence)
        self.assertAlmostEqual(gain_g(1, -0.4, 0.0, 0.0), -0.2, places=12)

    def test_gain_weight_optimal(self):
        c = lemma32_constants()
        for s, w_star in [(0.0, c["w0"]), (math.log(2) / 2, c["w1"])]:
            best = max(gain_g(1, 0.75, w / 2000, s) for w in range(50, 1600))
            self.assertAlmostEqual(best, gain_g(1, 0.75, w_star, s),
                                   delta=2e-6)

    def test_prop41_bounds(self):
        # rounded bounds of Proposition 4.1
        self.assertLess(prop41_bound_exponent(0), 70)
        self.assertLess(prop41_bound_exponent(1), 100)
        for a in (2, 4, 6, 8):
            self.assertLess(prop41_bound_exponent(a), 40)
        for a in (3, 5, 7):
            self.assertLess(prop41_bound_exponent(a), 80)
        self.assertEqual(LOSS_BOUNDS[1], Fraction(-21, 16))


class TestSection6(unittest.TestCase):
    def test_lemma61(self):
        for l in (3, 5):
            for z in (3, 4, 5, 6):
                for j in (1, 2):
                    for sign in (-1, 1):
                        need = j + (1 if z % 2 == 0 else 0)
                        self.assertGreaterEqual(
                            primitive_divisor_count(z, l, j, sign), need)

    def test_theorem62_example(self):
        ex = theorem62_example()
        self.assertTrue(ex["condition_61"])
        self.assertEqual(ex["gcd_p_minus_1"], 2)
        self.assertTrue(all(is_prime(p) for p in ex["primes"]))

    def test_theorem63_crt(self):
        self.assertEqual(crt(THM63_P), (444121429753, 6754420827000))
        self.assertEqual(crt(THM63_Q), (292008251, 984753000))

    def test_theorem63_example(self):
        p, q = THM63_EXAMPLE
        self.assertTrue(all(p % m == r for r, m in THM63_P))
        self.assertTrue(all(q % m == r for r, m in THM63_Q))
        self.assertEqual(math.gcd(p - 1, q - 1), 2)


class TestCoverMap(unittest.TestCase):
    def test_identities(self):
        # (1 - 2U^4)^2 + 4U^4(1 - U^4) = 1 as polynomials (coeffs of U^k)
        lhs = Counter()
        for i, ci in [(0, 1), (4, -4), (8, 4)]:      # (1-2U^4)^2
            lhs[i] += ci
        for i, ci in [(4, 4), (8, -4)]:              # 4U^4(1-U^4)
            lhs[i] += ci
        self.assertEqual(dict(lhs), {0: 1, 4: 0, 8: 0})
        # Y = 4U^4(1-U^4) at the four rational targets U in {0, +-1, +-i}
        # gives Y = 0; targets [1+U : i(1-U)] are the four
        # rational points [1:0], [0:1], [1:1], [1:-1] of Section 4.
        for u in (0, 1, -1):
            self.assertEqual(4 * u ** 4 * (1 - u ** 4), 0)


if __name__ == "__main__":
    unittest.main()
