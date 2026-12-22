"""Tests use full binary words, without parity compression or symmetry."""
from collections import Counter
from fractions import Fraction
from itertools import product
import unittest

from windows import independent, scan_mean, three


def brute(n, k):
    hist = Counter()
    mask = (1 << n) - 1
    for text in range(1 << (n+k-1)):
        words = [(text >> i) & mask for i in range(k)]
        for a in range(1 << n):
            hist[min((a ^ b).bit_count() for b in words)] += 1
    assert sum(hist.values()) == (1 << (2*n + k-1))
    return hist


def mean(hist):
    return Fraction(sum(i*w for i, w in hist.items()), sum(hist.values()))


class Overlap(unittest.TestCase):
    def test_grid(self):
        for n, k in product(range(7), range(1, 7)):
            with self.subTest(n=n, k=k):
                self.assertEqual(scan_mean(n, k), mean(brute(n, k)))

    def test_three_windows(self):
        for n in range(21):
            with self.subTest(n=n):
                self.assertEqual(three(n), scan_mean(n, 3))
                self.assertEqual(three(n), independent(n, 3))

    def test_lean_numerators(self):
        for n, total in enumerate([0, 2, 28, 204, 1208, 6460, 32520]):
            self.assertEqual(three(n) * 4**(n+1), total)

    def test_endpoints(self):
        for k in range(1, 10):
            self.assertEqual(scan_mean(1, k), Fraction(1, 2**k))
            self.assertEqual(scan_mean(0, k), 0)
        for n in range(21):
            self.assertEqual(scan_mean(n, 1), Fraction(n, 2))
            self.assertEqual(scan_mean(n, 2), independent(n, 2))

    def test_equal_mean_different_hits(self):
        self.assertEqual(brute(2, 3), {0: 38, 1: 24, 2: 2})
        self.assertEqual(three(2), Fraction(7, 16))
        self.assertEqual(independent(2, 3), three(2))
        self.assertEqual(1 - Fraction(3, 4)**3, Fraction(37, 64))

    def test_four_window_sign_change(self):
        self.assertEqual(brute(2, 4), {0: 90, 1: 36, 2: 2})
        self.assertEqual(scan_mean(2, 4) - independent(2, 4), Fraction(-1, 128))
        self.assertEqual(scan_mean(3, 4) - independent(3, 4), Fraction(15, 2048))

    def test_invalid(self):
        for args in [(-1, 3), (3, 0), (True, 2), (2, 2.5)]:
            with self.assertRaises(ValueError):
                scan_mean(*args)


if __name__ == "__main__":
    unittest.main()
