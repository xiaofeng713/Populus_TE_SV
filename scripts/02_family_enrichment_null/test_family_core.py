import unittest
import numpy as np
import family_core as c

class FamilyTests(unittest.TestCase):
    def test_group_tie_remains_ambiguous(self):
        r=c.partition([(0,10,100,'LTR',1,'a'),(0,10,100,'LINE',2,'b')])
        self.assertEqual(r,[(0,10,'ambiguous',-1,('a','b'))])
    def test_same_group_different_family_ambiguous(self):
        self.assertEqual(c.partition([(0,10,100,'LTR',1,'a'),(0,10,100,'LTR',2,'b')]),[(0,10,'LTR',-1,('a','b'))])
    def test_components_of_same_family_do_not_split(self):
        self.assertEqual(c.partition([(0,10,100,'LTR',1,'a'),(0,10,100,'LTR',1,'b')]),[(0,10,'LTR',1,('a','b'))])
    def test_raw_length_tie_is_window_independent(self):
        self.assertEqual(c.partition([(0,100,100,'LTR',1,'a'),(20,80,100,'LTR',2,'b')]),[(0,100,'LTR',1,('a',))])
    def test_unique_extension_preserved(self):
        self.assertEqual(c.partition([(0,100,100,'LTR',1,'a'),(90,200,90,'LINE',2,'b')]),[(0,100,'LTR',1,('a',)),(100,200,'LINE',2,('b',))])
    def test_query_union_not_envelope(self):
        idx=c.SegmentIndex([(0,10,'LTR',1,('a',)),(20,30,'LINE',2,('b',))])
        self.assertEqual(idx.count(5,25),{1:5,2:5})
        self.assertEqual(idx.count(10,20),{})
    def test_rank_deterministic_filter_first(self):
        rows=[dict(model_id='b',support_bp=99,n_records=3,breadth=2),dict(model_id='c',support_bp=10,n_records=2,breadth=10),dict(model_id='a',support_bp=10,n_records=2,breadth=10)]
        self.assertEqual(c.rank_eligible(rows,2),['a','c'])
    def test_representatives_cover_each_group_from_all_eligible(self):
        rows=[dict(model_id=m,display_group=g,support_bp=b,n_records=2,breadth=10) for m,g,b in [('a','Gypsy',100),('b','Gypsy',90),('c','Helitron',5),('d','Helitron',4)]]
        self.assertEqual(c.representatives(rows,['Gypsy','Helitron']),['a','b','c','d'])

if __name__=='__main__':unittest.main()
