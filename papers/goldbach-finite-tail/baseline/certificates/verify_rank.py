"""Recheck the complete finite order statistics up to one billion."""

from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import subprocess

from rank_literal import run as literal
from rank_short_audit import verify as short
from verify import BASE,complete,compiler,quick,require,run_logged


def validate_table(census,loc):
    out=loc/'ordered.txt';rows=literal(census,out,True);short(census,out)
    require(len(rows)==105 and rows[0]==(58354,62,445380215101223,445380215101224)
            and rows[1]==(268066,110,438247628446744,438247628446745),'extremal ranks')
    require(out.read_text(encoding='ascii').splitlines()==(BASE/'order_1b.txt').read_text(encoding='ascii').splitlines(),'complete rank table differs')
    require(max(n for n,d,l,h in rows)==295024,'last conductor over the threshold')
    return rows


def run(fast,cxx=None):
    quick()
    scratch=BASE/'scratch-verifier';scratch.mkdir(exist_ok=True)
    with TemporaryDirectory(dir=scratch) as t:
        loc=Path(t).resolve();require(loc.is_relative_to(scratch.resolve()),'temporary directory escape')
        if fast:
            validate_table(BASE/'rank_2p27.txt',loc)
            print('PASS archived candidate list, direct high-range extreme points, and independent 105-value order. Full exclusion was not rerun in --quick mode.')
            return
        cxx=compiler(cxx);complete(cxx)
        env=os.environ.copy()
        for k in ['TEMP','TMP','TMPDIR','XDG_CONFIG_HOME','XDG_CACHE_HOME','XDG_DATA_HOME','PIP_CACHE_DIR','PYTHONPYCACHEPREFIX','MPLCONFIGDIR']:
            env[k]=str(loc)
        env['PYTHONDONTWRITEBYTECODE']='1'
        if os.name=='nt':env.update(APPDATA=str(loc),LOCALAPPDATA=str(loc))
        exe=loc/('rank_low.exe' if os.name=='nt' else 'rank_low')
        run_logged([cxx,'-O3','-std=c++17',BASE/'rank_low.cpp','-o',exe],env)
        mmap=loc/'h3-mapped';mmap.mkdir()
        result=subprocess.run([str(exe),str(2**27)],cwd=mmap,env=env,capture_output=True,text=True,check=True,
                              creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
        lines=result.stdout.splitlines();require('number of upper-bound contenders at 2/5: 117;' in lines[-1],'incomplete low run')
        local=loc/'census.txt';local.write_text(result.stdout,encoding='ascii');validate_table(local,loc)
    print('PASS. All 499,975,000 even inputs between 50,002 and 1,000,000,000 are covered; the unique maximum occurs at 58,354.')


if __name__=='__main__':
    p=ArgumentParser(description=__doc__);p.add_argument('--quick',action='store_true');p.add_argument('--compiler')
    a=p.parse_args();run(a.quick,a.compiler)
