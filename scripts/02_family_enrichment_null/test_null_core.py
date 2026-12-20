import unittest
import numpy as np
from null_core import aggregate,tail_stats,consistency_direction

class NullTests(unittest.TestCase):
 def test_weighted_family_and_carrier_totals(self):
  st=np.array([0,10]);en=np.array([10,20]);fa=np.array([0,1],dtype='i4')
  s=np.array([[5],[10]],dtype='i8');e=np.array([[15],[20]],dtype='i8')
  w=np.array([2.]);bits=np.array([3],dtype='i8');sel=np.array([0,-1,-1],dtype='i4')
  bg=np.zeros((2,3));unit=np.zeros((2,26,2))
  aggregate(st,en,fa,s,e,w,bits,sel,bg,unit)
  np.testing.assert_array_equal(bg,[[10,10,0],[0,20,0]])
  np.testing.assert_array_equal(unit[:,0,:],[[10,20],[0,20]])
  np.testing.assert_array_equal(unit[:,1,:],[[10,20],[0,20]])
  self.assertEqual(unit[:,2:,:].sum(),0)
 def test_ambiguous_enters_denominator_not_model(self):
  bg=np.zeros((1,3));un=np.zeros((1,26,2))
  aggregate(np.array([0]),np.array([10]),np.array([-1],dtype='i4'),np.array([[0]]),np.array([[10]]),np.array([1.]),np.array([1]),np.array([0,-1,-1],dtype='i4'),bg,un)
  np.testing.assert_array_equal(bg,[[0,0,10]])
  self.assertEqual(un[0,0,0],0);self.assertEqual(un[0,0,1],10)
 def test_sixteenth_model_not_overwritten_by_denominator(self):
  bg=np.zeros((1,3));un=np.zeros((1,26,17))
  aggregate(np.array([0]),np.array([10]),np.array([0],dtype='i4'),np.array([[0]]),np.array([[10]]),np.array([1.]),np.array([1]),np.array([15,-1,-1],dtype='i4'),bg,un)
  self.assertEqual(un[0,0,15],10);self.assertEqual(un[0,0,16],10);self.assertEqual(un[0,0,:15].sum(),0)
 def test_zero_observation_no_pseudocount(self):
  r=tail_stats(0,np.array([.1,.2,.3,.4]))
  self.assertTrue(np.isnan(r['log2_ratio']));self.assertEqual(r['reason'],'zero_observed');self.assertEqual(r['outside'],'below')
 def test_null_interval_is_on_share_scale(self):
  r=tail_stats(.5,np.array([.1,.2,.3,.4]));self.assertAlmostEqual(r['null_mean'],.25);self.assertAlmostEqual(r['log2_ratio'],1.);self.assertEqual(r['outside'],'above')
 def test_zero_expected_cannot_define_consistency_direction(self):
  self.assertEqual(consistency_direction(tail_stats(.1,np.zeros(10000))),'undetermined')
 def test_zero_observed_can_define_depletion_direction(self):
  self.assertEqual(consistency_direction(tail_stats(0,np.array([.1,.2,.3]))),'below')

if __name__=='__main__':unittest.main()
