"""Independent rational stationary sums, regression and error behaviour."""
import csv
from fractions import Fraction as F
from pathlib import Path
import unittest
from unittest.mock import patch
import bridge


def reference(lam,p,d):
    """Use rational sums of stationary weights for both chains.
    Calculate w and B directly without using the flow identities.
    """
    q = 1-p
    def ratios(j,C):
        if C:
            return lam*q**d/(1-q**j)
        first = 1+(1-lam)*q if j == 1 else q**(2*j-2)
        return lam*first/((1-q**j)*(1-lam*q**j))
    values = {}
    for C in [False,True]:
        e = 0 if C else 1-lam
        x = [F(1)]
        J = 80
        for j in range(1,J+1):
            x.append(x[-1]*ratios(j,C))
        z = sum(x)+e
        h = sum(j*v for j,v in enumerate(x))
        a = ratios(J+1,C)
        tail = x[-1]*a/(1-a)
        moment = tail*(J+1/(1-a))
        values["EH_C_entry" if C else "EH_U"] = h/(z+tail),(h+moment)/z
        if not C:
            known = sum(q**j*v for j,v in enumerate(x))
            values["w"] = (known+q*e)/(z+tail),(known+q*e+tail)/z
            values["B_U"] = q+p*known/(z+tail),q+p*(known+tail)/z
    return values


class Check(unittest.TestCase):
    def test_alternative_rational_weights(self):
        for lam,p in [(F(47,100),F(1,10)),(F(3,5),F(1,4)),(F(1,2),F(1,10))]:
            row = bridge.calculate(lam,p)
            for key,(lo,hi) in reference(lam,p,row["entry_d"]).items():
                self.assertLessEqual(F(row[key+"_lo"]),lo)
                self.assertGreaterEqual(F(row[key+"_hi"]),hi)

    def test_thresholds(self):
        for a,p,entry,mean,every in [
            (".47",".1",4,4,5), (".6",".25",2,2,3), (".1",".9",1,1,1),
            (".5",".1",4,5,5), (".5",".01",41,41,41), (".8",".01",59,59,60)]:
            row = bridge.calculate(F(a),F(p))
            self.assertEqual((entry,mean,every),tuple(row[k] for k in ("entry_d","mean_d","every_d")))
            self.assertEqual(row["crossing_d"],entry if every>entry else "none")

    def test_grid_against_outward_bounds(self):
        with Path(__file__).with_name("examples.csv").open(encoding="utf8",newline="") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows),len(bridge.GRID))
        for row in rows:
            q = 1-F(row["p"])
            d,m,r = (int(row[k]) for k in ("entry_d","mean_d","every_d"))
            self.assertLess(q**d,F(row["w_lo"]))
            self.assertGreaterEqual(q**(d-1),F(row["w_hi"]))
            self.assertLessEqual(q**r,F(row["tau_lo"]))
            self.assertGreater(q**(r-1),F(row["tau_hi"]))
            self.assertTrue(d<=m<=r<=d+1)
            if m == d:
                self.assertLess(F(row["difference_entry_hi"]),0)
            else:
                self.assertGreaterEqual(F(row["difference_entry_lo"]),0)

    def test_invalid_values_and_cap(self):
        for s in ("-1","na","1/0","0.1/0.2","1e-3","9"*55):
            with self.assertRaises(ValueError):
                bridge.fraction(s)
        for a,p in [(0,.2),(1,.2),(.5,.00001),(.3,1)]:
            with self.assertRaises(ValueError):
                bridge.calculate(F(a),F(p))
        with patch.object(bridge,"CAP",2):
            with self.assertRaises(ArithmeticError):
                bridge.calculate(F(1,2),F(1,100))


if __name__ == "__main__":
    unittest.main()
