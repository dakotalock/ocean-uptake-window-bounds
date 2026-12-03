import random
import unittest
from fractions import Fraction as F
from bounds import bounds,evaluate,mean_only,witnesses


class Bounds(unittest.TestCase):
    def test_example(self):
        lo,hi=bounds(10,49,40,.06)
        self.assertAlmostEqual(lo,.39663328146885446)
        self.assertAlmostEqual(hi,.4212517288801022)
        self.assertLess(hi,.44)
        self.assertGreater(mean_only(10,40,.06)[1],.44)

    def test_deterministic_boundaries(self):
        for m in (0,10,40):
            self.assertEqual(*bounds(m,0,40,.06))
        self.assertEqual(bounds(10,49,40,0),(0,0))

    def test_maximal_variance(self):
        self.assertEqual(*witnesses(10,300,40))

    def test_infeasible(self):
        for args in [(10,301,40),(1,-1,40),(41,0,40),(0,0,0)]:
            with self.assertRaises(ValueError):
                witnesses(*args)
        with self.assertRaises(ValueError):
            bounds(10,49,40,-.1)

    def test_mixture_and_exact_moments(self):
        rng=random.Random(204)
        for _ in range(500):
            ts=[rng.randint(0,40) for __ in range(rng.randint(2,12))]
            weights=[rng.randint(1,15) for t in ts]
            law=list(zip(ts,[F(w,sum(weights)) for w in weights]))
            m=sum(t*w for t,w in law)
            m2=sum(t*t*w for t,w in law)
            v=m2-m*m
            k=rng.randrange(1,101)/100
            low,high=witnesses(m,v,40)
            for x in (low,high):
                self.assertEqual(sum(w for t,w in x),1)
                self.assertEqual(sum(t*w for t,w in x),m)
                self.assertEqual(sum(t*t*w for t,w in x),m2)
            self.assertLessEqual(evaluate(low,k),evaluate(law,k)+1e-12)
            self.assertGreaterEqual(evaluate(high,k),evaluate(law,k)-1e-12)


if __name__=="__main__":
    unittest.main()
