"""Replay the finite tests for the face-mixing theorem. Standard Python only."""
from verify_moments import verify

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    for row in verify():
        print("mix, supports, spectral, rectangle, tight, cut, Gram:", row)


    from pathlib import Path
    import sys
    sys.path.insert(0,str(Path(__file__).resolve().parent/'fixed-root-check'))
    from walsh_cnf import main as fixed_root
    covered,steps=fixed_root()
    assert covered[-1]==[8,0,0,203490] and steps==3990
