"""Recheck the three final boxes using a second grid of triple distances."""
from state import build,check,here,require,np
from fineprice import Envelope,merge,split,direct

def finish(tab,extra):
    r=np.loadtxt(here/'after_state.csv',dtype=np.int64,delimiter=',',skiprows=1)
    require(r.tolist()==[[4,4,6,4,6,6],[4,4,6,5,5,5],[4,4,6,5,5,6]])
    a=np.loadtxt(here/'stateprices.csv',dtype=np.int64,delimiter=',')
    env=Envelope(merge(tab,extra),[(*p[:3],p[3:].reshape(6,23))for p in a])
    passed,l,h=split(env,r)
    require(np.all(passed))
    margin=env.evaluate(l,h)
    require(margin.max()<0 and np.array_equal(margin,direct(env,l,h,False)))
    print('PASS second grid',len(a),'rows',len(l),'verified subboxes',len(r),'excluded')
    print('PASS direct comparison, largest upper margin',margin.max(),'/ 24000000')

if __name__=='__main__':
    tab=build()
    check(tab,'state')
    finish(tab,build(True))

