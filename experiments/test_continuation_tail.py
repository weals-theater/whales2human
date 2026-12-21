"""Synthetic controls for the interval, abstention and sensitivity logic."""
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parent))
import continuation_tail as audit


class AuditTest(unittest.TestCase):
    def test_masks(self):
        full = dict(audio=[(0, 2), (2, 12)], usable=[(0, 12)], review_B=[(1, 12)])
        self.assertEqual(audit.evidence(1,11,full)['verified'],1)
        for col, value in [('audio',[(0,11)]), ('audio',[(0,2),(2.01,12)]),
                           ('eof',[11]), ('gap',[(9,10)]), ('poor',[(11,12)]),
                           ('usable',[]), ('review_B',[])]:
            with self.subTest(column=col):
                self.assertFalse(audit.evidence(1,11,full | {col:value})['verified'])
        clean=full | dict(gap=[(-1,1)], poor=[(12,13)], eof=[1])
        self.assertTrue(audit.evidence(1,11,clean)['verified'])
        self.assertEqual(audit.evidence(1,11,{})['continuity'],'unknown')

    def test_early_success_and_boundary(self):
        b=(0,1,[.25,.25],2)
        a=(1,2,[.25,.25],3)
        for when, keep, y in [(2,0,1),(11.5,1,1),(11.50001,1,0),(1.5,None,None)]:
            with TemporaryDirectory() as d:
                recs={('20150302','sw061b_test'):[b,a,(when,1,[.25,.25],4)]}
                rows=audit.recover(recs,Path(d))
                self.assertEqual([(r['included'],r['y']) for r in rows if r['A']==3],
                                 [] if keep is None else [(keep,y)])

    def test_weights(self):
        def row(i,day,arm,y):
            return dict(A=i,match=arm,y=y,date=day,rec='x',verified=0)
        z=audit.summarize('synthetic','all',[row(1,'d',1,0),row(2,'d',0,1),row(3,'e',1,1)])
        self.assertEqual((z['MH_pp'],z['lower_pp'],z['upper_pp']),(-100,-100,0))
        self.assertEqual(audit.summarize('empty','all',[])['MH_pp'],'NA')

    def test_match_ambiguity(self):
        def mark(i,g=100000000):
            return audit.pair.Mark(i,'sw061b',0,(g,g),1)
        x,y,z = mark(1),mark(2),mark(3)
        self.assertEqual(audit.links({x:0},{y:0,z:0},True,0),([],3))
        bad=mark(4,103000000)
        self.assertEqual(audit.links({x:0},{bad:0},True,0),([],0))
        self.assertEqual(audit.links({x:0},{bad:0},False,0),([(x,bad)],0))


if __name__=='__main__':
    unittest.main()
