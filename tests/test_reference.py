"""Exact rational reference for the restricted five-patch polynomial model."""
import unittest
from fractions import Fraction as F
from tools.reference import poles, evaluate, jet, crown

class ReferenceTests(unittest.TestCase):
    def test_polynomial_identity_and_center(self):
        for i in range(5):
            for u in (F(0), F(1,3), F(1)):
                for v in (F(0), F(2,5), F(1)):
                    s=(i+u)/5
                    self.assertEqual(evaluate(poles(i, F(37)),u,v), crown(s,v,F(37)))
        self.assertEqual(evaluate(poles(2,F(37)),F(1,2),F(1,2))-evaluate(poles(2,F(0)),F(1,2),F(1,2)),37)
    def test_perimeter_unchanged(self):
        for i in range(5):
            for t in (F(j,20) for j in range(21)):
                for u,v in ((t,F(0)),(t,F(1))):
                    self.assertEqual(evaluate(poles(i,F(50)),u,v),evaluate(poles(i,F(0)),u,v))
                for edge,u in ((0,F(0)),(4,F(1))):
                    self.assertEqual(evaluate(poles(edge,F(50)),u,t),evaluate(poles(edge,F(0)),u,t))
    def test_all_mixed_derivatives_across_seams(self):
        for i in range(4):
            for t in (F(j,20) for j in range(21)):
                for a in range(4):
                    for b in range(4-a):
                        self.assertEqual(jet(poles(i,F(50)),F(1),t,a,b),jet(poles(i+1,F(50)),F(0),t,a,b))
    def test_all_patches_respond(self):
        for i in range(5):
            self.assertGreater(evaluate(poles(i,F(50)),F(1,2),F(1,2)),evaluate(poles(i,F(0)),F(1,2),F(1,2)))
