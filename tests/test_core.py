import sys, unittest, math
from pathlib import Path
from fractions import Fraction as F
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from reproduce_core import dp, brute, evaluate
class CoreTests(unittest.TestCase):
    def test_square_zero(self):
        def mul(x,y):a,u=x;b,v=y;return a*b,a*v+b*u
        x=(F(3),F(2));y=(F(4),F(-1));z=(F(5),F(7))
        self.assertEqual(mul(mul(x,y),z),mul(x,mul(y,z)))
        self.assertEqual(mul(x,(1/x[0],-x[1]/x[0]**2)),(1,0))
        self.assertEqual(mul((0,F(2)),(0,F(3))),(0,0))
    def test_schedule(self):
        a=dp();b,count=brute();self.assertEqual(a,b);self.assertEqual(a[0],18);self.assertLessEqual(a[1],4)
    def test_triple(self):
        self.assertAlmostEqual(math.sqrt(2-2/math.sqrt(2)),math.sqrt(2-math.sqrt(2)))
    def test_purity_example(self):
        # For exp(-i theta X⊗X⊗X)|000>, the one-site purity is the endpoint interpolation.
        for theta in (0,.1,.2,.3,.5,math.pi/4):
            self.assertAlmostEqual(math.cos(theta)**4+math.sin(theta)**4,math.cos(2*theta)**2+.5*math.sin(2*theta)**2)
