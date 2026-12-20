from dataclasses import replace
from fractions import Fraction as F
from itertools import product
from random import Random
import unittest

from residue_diagram import DiagramSize, ResidueCertificate, ResidueDomain


def literal(classes, x):
    return any(x % m == r % m for r, m in classes)


def interval_class(r, m, l, u):
    return (u - 1 - r) // m - (l - 1 - r) // m


class ResidueDiagramTest(unittest.TestCase):
    def test_public_example_and_signed_intervals(self):
        domain = ResidueDomain((1, 2, 6, 30))
        a = domain.from_classes([(0, 2), (1, 6)])
        b = domain.residue(7, 30)
        self.assertEqual(a.period_count, 20)
        self.assertEqual(a.density, F(2, 3))
        self.assertEqual(a & b, b)
        self.assertEqual((a - b).period_count, 19)
        self.assertEqual((a - b).count(-30, 30), 38)
        self.assertNotIn(7, a - b)
        self.assertNotIn(-23, a - b)
        self.assertIn(-29, a - b)
        self.assertEqual((a - b).certificate().restore().count(-30, 30), 38)
        self.assertEqual(a | ~a, domain.full)
        self.assertEqual(a & ~a, domain.empty)

    def test_exhaustive_binary_operations_and_canonical_reductions(self):
        domain = ResidueDomain((1, 2, 6))
        masks = range(64)
        universe = 63
        sets = {mask: domain.from_classes((i, 6) for i in range(6) if mask & (1 << i))
                for mask in masks}
        self.assertEqual(len(set(sets.values())), 64)
        for mask, got in sets.items():
            self.assertEqual(got.period_count, mask.bit_count())
            self.assertEqual(got.count(-8, 13), sum(bool(mask & (1 << (i % 6))) for i in range(-8, 13)))
            self.assertEqual(~got, sets[universe ^ mask])
            self.assertEqual(got.certificate().restore().certificate(), got.certificate())
            reverse = ResidueDomain((1, 2, 6)).from_classes(
                (i, 6) for i in reversed(range(6)) if mask & (1 << i))
            self.assertEqual(got.certificate(), reverse.certificate())
            self.assertEqual(tuple(i for i in range(6) if i in got),
                             tuple(i for i in range(6) if mask & (1 << i)))
        for a, b in product(masks, repeat=2):
            self.assertEqual(sets[a] | sets[b], sets[a | b])
            self.assertEqual(sets[a] & sets[b], sets[a & b])
            self.assertEqual(sets[a] ^ sets[b], sets[a ^ b])
            self.assertEqual(sets[a] - sets[b], sets[a & (universe ^ b)])
        repeated_on_first_digit = domain.from_classes([(2, 6), (3, 6)])
        self.assertEqual(repeated_on_first_digit.diagram_size, DiagramSize(1, 1))
        self.assertEqual(repeated_on_first_digit.count(-7, 4), 4)

    def test_random_literal_membership_counts_partitions_and_certificates(self):
        rng = Random(895733)
        for _ in range(320):
            depth = rng.randrange(1, 5)
            moduli = [1]
            for _ in range(depth):
                moduli.append(moduli[-1] * rng.randrange(2, 6))
            period = moduli[-1]
            domain = ResidueDomain(moduli)
            raw = []
            for _ in range(3):
                classes = []
                for _ in range(rng.randrange(7)):
                    m = rng.choice(moduli[1:])
                    classes.append((rng.randrange(-2 * m, 2 * m), m))
                raw.append(tuple(classes))
            a, b, c = map(domain.from_classes, raw)
            partition = domain.validate_partition((a, b, c))
            checks = (
                (a, lambda i: literal(raw[0], i)),
                (b, lambda i: literal(raw[1], i)),
                (~c, lambda i: not literal(raw[2], i)),
                (a - b, lambda i: literal(raw[0], i) and not literal(raw[1], i)),
                ((a ^ b) & c, lambda i: (literal(raw[0], i) != literal(raw[1], i)) and literal(raw[2], i)),
                (partition.missing, lambda i: not any(literal(r, i) for r in raw)),
                (partition.overlapping, lambda i: sum(literal(r, i) for r in raw) >= 2),
            )
            full = not any(any(fn(i) for i in range(period)) for _, fn in checks[-2:])
            self.assertEqual(partition.is_partition, full)
            for got, f in checks:
                reference = [f(i) for i in range(period)]
                self.assertEqual([i in got for i in range(period)], reference)
                self.assertEqual(got.period_count, sum(reference))
                witness = got.witness()
                self.assertEqual(witness is not None, any(reference))
                if witness is not None:
                    self.assertTrue(0 <= witness < period and f(witness))
                for _ in range(3):
                    l = rng.randrange(-3 * period, 3 * period)
                    u = l + rng.randrange(4 * period)
                    self.assertEqual(got.count(l, u), sum(f(i) for i in range(l, u)))
                cert = got.certificate()
                self.assertEqual(cert.restore().certificate(), cert)
            self.assertEqual(a - b, a & ~b)
            self.assertEqual((a | b) & c, (a & c) | (b & c))
            self.assertEqual(a | (b | c), (a | b) | c)

    def test_partition_witnesses(self):
        d = ResidueDomain((1, 3, 9))
        a, b, c = [d.residue(i, 3) for i in range(3)]
        self.assertTrue(d.validate_partition((a, b, c)).is_partition)
        why = d.validate_partition((a, a, b))
        self.assertFalse(why.is_partition)
        self.assertEqual(why.missing, c)
        self.assertEqual(why.overlapping, a)
        self.assertIn(why.missing.witness(), c)
        self.assertIn(why.overlapping.witness(), a)
        empty = d.validate_partition(())
        self.assertEqual(empty.missing, d.full)
        self.assertEqual(empty.overlapping, d.empty)

    def test_thousands_of_bit_radices_without_expansion(self):
        a = (1 << 4403) + 11
        b = a * ((1 << 4301) + 7)
        domain = ResidueDomain((1, a, b))
        a_class = domain.residue(-1, a)
        b_class = domain.residue(-1, b)
        self.assertEqual(a_class & b_class, b_class)
        sparse = a_class - b_class
        dense = ~sparse
        self.assertLessEqual(dense.diagram_size.exception_edges, 2)
        l, u = -10 * b + 3, 7 * b + a
        exp = interval_class(-1, a, l, u) - interval_class(-1, b, l, u)
        self.assertEqual(sparse.count(l, u), exp)
        self.assertEqual(dense.count(l, u), u - l - exp)
        self.assertEqual(sparse.density, F(1, a) - F(1, b))
        self.assertIn(sparse.witness(), sparse)
        self.assertIn(dense.witness(), dense)
        self.assertEqual(dense.certificate().restore().count(l, u), u - l - exp)

    def test_long_binary_chain_iterative_worklists(self):
        domain = ResidueDomain(1 << i for i in range(1451))
        p = domain.period
        a = domain.residue(1, p)
        b = domain.residue(p - 1, p)
        pair = a | b
        self.assertEqual(pair.period_count, 2)
        self.assertEqual(a & b, domain.empty)
        self.assertEqual((~pair).count(-p, p + 1), 2 * p - 3)
        self.assertEqual((~pair).certificate().restore().period_count, p - 2)
        self.assertEqual(pair.count(-17, 17), 2)

    def test_invalid_chains_intervals_operands_and_certificates(self):
        for chain, error in [
            ((), ValueError), ((2, 4), ValueError), ((1, 2, 3), ValueError),
            ((1, 1), ValueError), ((1, -4), ValueError), ((True, 2), TypeError),
        ]:
            with self.subTest(chain=chain), self.assertRaises(error):
                ResidueDomain(chain)
        d = ResidueDomain((1, 2, 6))
        self.assertEqual(ResidueDomain((1,)).full.count(-734, 12), 746)
        for residue, modulus, error in ((0, 3, ValueError), (True, 2, TypeError), (1, 6.0, TypeError)):
            with self.subTest(r=residue, m=modulus), self.assertRaises(error):
                d.residue(residue, modulus)
        with self.assertRaises(ValueError):
            d.full.count(2, -2)
        with self.assertRaises(TypeError):
            d.full.count(True, 2)
        with self.assertRaises(ValueError):
            _ = d.full | ResidueDomain(d.moduli).full
        with self.assertRaises(TypeError):
            _ = d.empty & (1, 2)
        cert = d.residue(1, 6).certificate()
        invalid = (
            replace(cert, root=-1),
            replace(cert, root=0),
            ResidueCertificate(d.moduli, 2, ((0, 2, ()),)),
            ResidueCertificate(d.moduli, 2, ((0, 0, ((0, 1), (0, 0))),)),
            ResidueCertificate(d.moduli, 2, ((5, 0, ((0, 1),)),)),
            ResidueCertificate(d.moduli, 2, ((0, 0, ((2, 1),)),)),
            ResidueCertificate(d.moduli, 2, ((0, 0, ((0, 0),)),)),
            ResidueCertificate(d.moduli, 3, ((0, 0, ((1, 1),)), (1, 2, ((0, 1),)))),
        )
        for certificate in invalid:
            with self.subTest(certificate=certificate), self.assertRaises(ValueError):
                certificate.restore()
