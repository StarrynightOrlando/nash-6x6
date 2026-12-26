"""Recheck all RUP proofs with the corrected typed-offset checker. 
Run from 4xn/verification. No online access needed."""
import pathlib,subprocess as sp,sys
def py(*a):sp.run([sys.executable,'-B',*map(str,a)],check=True)
if __name__=='__main__':
 sp.run(['tmp/cc/ziglang/zig.exe','cc','-O3','-UNDEBUG','-Werror=pointer-arith','-o','tmp/rup.exe','code/rup.c'],check=True)
 for m,g,h in [(13,52,0),(13,52,1),(13,52,3),(15,74,0)]:
  print(m,g,h,flush=True)
  py('code/odd_sat.py',m,g,h,0)
 py('work/geometric/small_flips.py')
 py('work/geometric/long_path.py')
 py('work/geometric/long_path.py','--short')
 print('PASS corrected verifier',flush=True)
