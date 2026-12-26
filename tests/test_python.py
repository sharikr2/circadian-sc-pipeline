import sys,unittest
sys.path.insert(0,'scripts')
from rhythm import nested,bh
import numpy as np
class Test(unittest.TestCase):
 def test_harmonic(self):
  t=np.linspace(0,2*np.pi,80,endpoint=False);x=np.ones((80,1));h=np.column_stack([x,np.cos(t),np.sin(t)]);b,p=nested((10+3*np.cos(t)+2*np.sin(t))[:,None],x,h);np.testing.assert_allclose(b[:,0],[10,3,2]);self.assertLess(p[0],.001)
 def test_bh(self):np.testing.assert_allclose(bh([.01,.04,.03]),[.03,.04,.04])
if __name__=='__main__':unittest.main()
