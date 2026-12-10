"""No network or private records. Run python3 -B test_audit.py."""
import json
import subprocess
import sys
import tempfile
import unittest
from fractions import Fraction as F
from pathlib import Path
import audit

HERE = Path(__file__).resolve().parent
ROSTER = (HERE/'roster.csv').read_text()
OUTCOMES = (HERE/'outcomes.csv').read_text()


class AuditTest(unittest.TestCase):
    def run_example(self,r=ROSTER,o=OUTCOMES,stop=F(12),horizon=None,deadline=F(5)):
        with tempfile.TemporaryDirectory() as tmp:
            rr,oo=Path(tmp)/'r',Path(tmp)/'o'
            rr.write_text(r,encoding='utf8')
            oo.write_text(o,encoding='utf8')
            return audit.analyse(audit.load(rr,oo,stop,horizon),deadline)

    def test_reversal(self):
        s=self.run_example()['all']
        a,b,d=s['A'],s['B'],s['B_minus_A']
        self.assertEqual((a['matched'],a['withdrawn'],a['unresolved'],a['immediate']),(4,1,3,2))
        self.assertEqual((b['matched'],b['withdrawn'],b['unresolved'],b['immediate']),(6,1,1,2))
        self.assertEqual((a['accrued_total'],b['accrued_total']),(44,37))
        self.assertEqual((a['nonmatched_total'],b['nonmatched_total']),(39,16))
        self.assertEqual((a['matched_mean'],b['matched_mean']),(F(5,4),F(7,2)))
        self.assertEqual((d['accrued_mean'],d['nonmatched_contribution']),(F(-7,8),F(-23,8)))
        self.assertEqual(s['identity']['weighted_conditional_change'], F(27,16))
        self.assertEqual(s['identity']['residual'],0)
        self.assertEqual(s['transition_A_to_B']['open']['matched'],2)
        self.assertEqual(s['transition_A_to_B']['matched']['withdrawn'],1)

    def test_group_omission(self):
        result=self.run_example()
        self.assertEqual(result['groups']['E'],result['omit_one_group']['H'])
        self.assertEqual(result['groups']['H'],result['omit_one_group']['E'])
        self.assertEqual(result['groups']['E']['B_minus_A']['accrued_mean'],1)
        self.assertEqual(result['groups']['H']['B_minus_A']['accrued_mean'],F(-11,4))

    def test_deadline(self):
        s=self.run_example()['all']
        self.assertEqual([s[arm]['above_fraction'] for arm in 'AB'],[F(1,2)]*2)
        self.assertEqual([s[arm]['excess_mean'] for arm in 'AB'],[F(19,8),F(5,4)])
        late=self.run_example(deadline=F(11))['all']
        self.assertEqual(late['windows_beyond_deadline'],5)
        self.assertEqual(late['A']['above_fraction_full_window'],F(2,5))
        self.assertEqual(late['A']['above_fraction'],F(1,4))
        self.assertIsNone(self.run_example(deadline=F(12))['all']['A']['above_fraction_full_window'])

    def test_same_opportunity(self):
        s=self.run_example(stop=None,horizon=F(10))['all']
        self.assertEqual([s[arm]['accrued_total'] for arm in 'AB'],[41,38])
        self.assertEqual(s['identity']['residual'],0)

    def test_entry_and_end(self):
        s=self.run_example(stop=F(3))['all']
        self.assertEqual(s['zero_windows'],1)
        self.assertEqual(s['A']['matched'],3)
        self.assertEqual(s['A']['events_after_cutoff'],2)
        self.assertEqual(s['A']['unresolved'],5)
        self.assertEqual(s['B']['events_after_cutoff'],4)

    def test_no_matches(self):
        s=self.run_example(r='id,group,entry\nP,H,2.25\n',
             o='id,arm,event,time\nP,B,matched,2.25\nP,A,open,12\n')
        self.assertIsNone(s['all']['A']['matched_mean'])
        self.assertIsNone(s['all']['B_minus_A']['matched_mean'])
        self.assertIsNone(s['all']['identity']['residual'])
        self.assertEqual(s['all']['A']['accrued_mean'],F(39,4))
        self.assertEqual(s['all']['B']['immediate'],1)
        self.assertFalse(s['omit_one_group'])

    def test_decimal_and_order(self):
        changed=OUTCOMES.replace('P2,B,matched,6','P2,B,matched,6.01')
        lines=changed.splitlines()
        s=self.run_example(o='\n'.join(lines[:1]+lines[:0:-1]))['all']
        self.assertEqual(s['B']['matched_mean'],F(2101,600))
        self.assertEqual(s['identity']['residual'],0)

    def test_invalid_roster(self):
        for r in ('','id,group,entry\n',ROSTER+'P1,E,0\n',ROSTER.replace('P1,H','P1,'),
                  ROSTER.replace('P1,H,0','P1,H,13'),ROSTER.replace('P1,H,0','P1,H,-1'),
                  ROSTER.replace('P1,H','P 1,H'),ROSTER+'\n',ROSTER.replace('P1,H,0','P1,H,NaN')):
            with self.subTest(r=r),self.assertRaises(ValueError): self.run_example(r=r)

    def test_invalid_outcomes(self):
        for o in (OUTCOMES+'P1,A,matched,0\n',OUTCOMES.replace('P1,A,matched,0\n',''),
                  OUTCOMES.replace('P2,A,open,12','P2,A,open,11.999'),
                  OUTCOMES.replace('P2,A,open,12','P2,A,open,'),
                  OUTCOMES.replace('P1,A','P1,C'),OUTCOMES.replace('P1,A','P9,A'),
                  OUTCOMES.replace('P6,A,matched,3','P6,A,matched,0'),
                  OUTCOMES.replace('matched','missing'),OUTCOMES.replace('event','time'),
                  OUTCOMES.replace('P1,A,matched,0','P1,A,matched,0,extra'),
                  OUTCOMES.replace('P1,A,matched,0','P1,A,matched,0.0000000001')):
            with self.subTest(o=o),self.assertRaises(ValueError):self.run_example(o=o)

    def test_short_followup(self):
        with self.assertRaises(ValueError):self.run_example(stop=None,horizon=F(11))
        with self.assertRaises(ValueError):self.run_example(stop=None,horizon=F(0))
        with self.assertRaises(ValueError):self.run_example(horizon=F(10))

    def test_cli(self):
        command=[sys.executable,'-B','audit.py','roster.csv','outcomes.csv','--stop','12','--deadline','5']
        normal=subprocess.check_output(command,cwd=HERE,text=True)
        self.assertIn('27/16 = (-7/8) - (-23/8) - (5/16)',normal)
        data=subprocess.check_output(command+['--json'],cwd=HERE,text=True)
        self.assertEqual(json.loads(data)['all']['B']['accrued_mean'],'37/8')
        self.assertNotIn('P1',data)
        for invalid in (command+['--horizon','10'],command[:-1]+['-5'],command[:-2]):
            rejected=subprocess.run(invalid,cwd=HERE,capture_output=True)
            self.assertNotEqual(rejected.returncode,0)
            self.assertEqual(rejected.stdout,b'')


if __name__=='__main__':
    unittest.main()
