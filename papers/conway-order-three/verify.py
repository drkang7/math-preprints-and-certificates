"""Verify finite certificates for the order-three triangle classification.

python verify.py        checks the finite reductions and the saved search receipts.
python verify.py --full compiles and repeats every completed leaf test, with no time limit.
"""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
CERT = ROOT / "certificates"
sys.dont_write_bytecode = True
sys.path.insert(0, str(CERT))
from axis_spin_tables import geometry
from empty_exception_tables import PERMS, finish as recover_exceptional, generate as exceptional_profiles
from verify_outer_certificates import graph, inspect_frequencies
from zero_support_check import surviving as nonsaturated_profiles
from high_support import UPPER_ENDPOINTS, verify_upper

FLAGS = subprocess.CREATE_NO_WINDOW if os.name == "nt" else 0
FAMILIES = (
    ("a5", "a5_core_tables.py", 6, "a5-full-quotients.jsonl"),
    ("a2pair", "a2pair_core_tables.py", 6, "a2pair-full-quotients.jsonl"),
    ("d3", "d_shell_tables.py", 12, "d3-full-quotients.jsonl"),
    ("d4-matching", "axis_input.py", 12, "d4-matching-independent-noroot.jsonl"),
    ("d4-star", "axis_input.py", 12, "d4-star-first.jsonl"),
    ("d5-star", "axis_input.py", 12, "d5-star-toy.jsonl"),
    ("d5-matching", "axis_input.py", 12, "d5-single-edge-complete.jsonl"),
    ("empty-six", "empty_exc_input.py", 9, "empty-six-final-profiles.jsonl"),
    ("empty-nine", "empty_exc_input.py", 9, "empty-nine-calibration.jsonl"),
    ("empty-twelve", "empty_exc_input.py", 9, "empty-twelve-000-359.jsonl"),
)


def require(result, message):
    if not result:
        raise RuntimeError(message)


def rows_file(path):
    return [json.loads(line) for line in path.read_text(encoding="utf8").splitlines()]


def fetch_inputs(family, source):
    cmd = [sys.executable, "-B", str(CERT / source), "--gram", "--native"]
    axis_codes = {"d4-matching": 36, "d4-star": 63, "d5-star": 31, "d5-matching": 1}
    if family in axis_codes:
        cmd.extend(("--code", str(axis_codes[family])))
    exceptional_sizes={"empty-six":6,"empty-nine":9,"empty-twelve":12}
    if family in exceptional_sizes:
        cmd.extend(("--exception-count",str(exceptional_sizes[family])))
    lines = subprocess.check_output(cmd, cwd=CERT, creationflags=FLAGS).splitlines()
    output = {}
    offset = 0
    while offset < len(lines):
        fields = list(map(int, lines[offset].split()))
        size, case = fields[1:3]
        require(size == 27 and len(fields) == 30, f"bad input header in {family}")
        block = lines[offset : offset + size + 1]
        require(len(block) == 28 and all(len(row.split()) == size for row in block[1:]),
                f"bad Gram matrix for {case}")
        if family != "d3" or case % 10 <= 2:
            require(case not in output, f"duplicate case {case}")
            output[case] = b"\n".join(block) + b"\n"
        offset += size + 1
    return output


def validated_runs():
    all_jobs, graph_sets = [], []
    for family, source, scale, archive in FAMILIES:
        records = rows_file(CERT / archive)
        if family == "d3":
            records = [r for r in records if r["verdict"] == "excluded"]
            records += rows_file(CERT / "d3-last.jsonl")
        if family == "d4-star":
            records = [r for r in records if r["verdict"] == "excluded"]
            records += rows_file(CERT / "d4-star-replay.jsonl")
        if family == "d5-star":
            records += rows_file(CERT / "d5-star-005-161.jsonl")
        if family == "empty-nine":
            records += rows_file(CERT / "empty-nine-018-446.jsonl")
        if family == "empty-twelve":
            for interval in ("360-2299","2300-4599","4600-6752"):
                records += rows_file(CERT / f"empty-twelve-{interval}.jsonl")
        profiles = fetch_inputs(family, source)
        require(len(records) == len(profiles) and {r["case"] for r in records} == set(profiles),
                f"incomplete receipt coverage for {family}")
        alternate = {}
        if family == "d5-matching":
            alternate_rows = rows_file(CERT / "d5-single-edge-independent-half.jsonl")
            alternate = {r["case"]:r for r in alternate_rows}
            require(len(alternate_rows)==len(alternate)==len(profiles) and set(alternate)==set(profiles),
                    "independent single-edge replay coverage")
        graphs = set()
        for record in records:
            case = record["case"]
            raw = profiles[case]
            hashes = {hashlib.sha256(s).hexdigest() for s in (raw, raw.replace(b"\n", b"\r\n"))}
            require(record["family"] == family and record["sha256_input"] in hashes,
                    f"input changed for {case}")
            require(record["verdict"] == "excluded"
                    and record["output"][-1].startswith("FINAL tested 1 hits 0 nodes ")
                    and not any(token in line for line in record["output"]
                                for token in ("unfinished", "time limit", "COMPLETE")),
                    f"search failed to exhaust {case}")
            if alternate:
                other=alternate[case]
                require(other["sha256_input"] in hashes and other["verdict"]=="excluded"
                        and other["output"][0]==record["output"][0]
                        and other["output"][-1].split()[:7]==record["output"][-1].split()[:7]
                        and not any(token in line for line in other["output"]
                                    for token in ("unfinished", "time limit", "COMPLETE")),
                        f"independent row construction differs for {case}")
            graphs.add((case - 400000000) // 10000 if case >= 400000000 else case // 10)
            all_jobs.append((family, case, scale, raw))
        if not family.startswith("empty-"):
            graph_sets.append(graphs)
        print(f"{family}: {len(profiles)} completed profiles, {len(graphs)} graph classes")
    require([len(s) for s in graph_sets] == [15, 4, 2, 1, 1, 1, 1], "wrong class counts")
    excluded = set.union(*graph_sets)
    base = {r["code"] for r in json.loads((CERT / "triangle_core_moments.json").read_bytes())
            if r["outcome"] == "sat"}
    require(len(excluded) == 25 and base - excluded == {0}, "class coverage")
    require(len(all_jobs) == 9563, "total number of completed profiles")
    return all_jobs


def find_compiler(work, requested, independent=False, program="quotient"):
    programs={"quotient":"grid_rows_native.cpp", "word-census":"empty_group_census.cpp",
              "all-words":"empty_all_words.cpp"}
    stem=program
    target = work / (stem+(".exe" if os.name == "nt" else ""))
    source = str(CERT / programs[program])
    chosen = requested or os.environ.get("CXX") or shutil.which("c++") or shutil.which("g++")
    env = os.environ.copy()
    if not chosen and os.name == "nt":
        tdm = Path(os.environ.get("ProgramFiles(x86)", "")) / "Embarcadero/Dev-Cpp/TDM-GCC-64/bin/g++.exe"
        if tdm.is_file():
            chosen = str(tdm)
    if not chosen and os.name == "nt":
        vswhere = Path(os.environ.get("ProgramFiles(x86)", "")) / "Microsoft Visual Studio/Installer/vswhere.exe"
        if vswhere.is_file():
            path = subprocess.check_output([str(vswhere), "-latest", "-products", "*", "-requires",
                "Microsoft.VisualStudio.Component.VC.Tools.x86.x64", "-property", "installationPath"],
                creationflags=FLAGS).decode("utf8").strip()
            setup = Path(path) / "Common7/Tools/VsDevCmd.bat"
            if setup.is_file():
                shutil.copyfile(source, work / "current.cpp")
                if independent:
                    shutil.copyfile(CERT/"half_rows.hpp",work/"half_rows.hpp")
                define="/DQUOTIENT_HALF_ROWS " if independent else ""
                script = ('@echo off\nset VSCMD_SKIP_SENDTELEMETRY=1\n'
                    f'call "{setup}" -arch=amd64 -host_arch=amd64 >nul\n'
                    'if errorlevel 1 exit /b 1\n'
                    f'cl.exe /nologo /std:c++17 /EHsc /utf-8 /O2 {define}current.cpp /Fe:{target.name}\n')
                (work / "compile.cmd").write_text(script, encoding="mbcs")
                subprocess.run([os.environ.get("COMSPEC", "cmd.exe"), "/d", "/c", "compile.cmd"],
                               cwd=work, env=env, check=True, creationflags=FLAGS)
                require(target.is_file(), "Visual C++ did not produce an executable")
                return target
    chosen = chosen or shutil.which("clang++") or shutil.which("cl")
    require(chosen, "A C++17 compiler is required for --full. Pass --compiler or --exe.")
    if Path(chosen).stem.lower() in ("cl", "clang-cl"):
        command = [str(chosen), "/nologo", "/std:c++17", "/EHsc", "/utf-8", "/O2",
                   source, f"/Fe:{target}"]
        if independent:
            command.insert(1,"/DQUOTIENT_HALF_ROWS")
    else:
        command = [str(chosen), "-std=c++17", "-O3", source, "-o", str(target)]
        if independent:
            command.insert(1,"-DQUOTIENT_HALF_ROWS")
    subprocess.run(command, check=True, cwd=work, env=env, creationflags=FLAGS)
    require(target.is_file(), "compiler did not create an executable")
    return target


def validate_twelve_words():
    representatives=set()
    raw_count=0
    for line in (CERT/"empty-twelve-native.txt").read_text(encoding="ascii").splitlines():
        row=tuple(map(int,line.split()))
        exc=tuple(w for w in row if w.bit_count() not in (1,4))
        require(len(row)==27 and len(exc)==12 and recover_exceptional(exc)==row,"invalid twelve-exception word")
        images={tuple(sorted(p[w] for w in exc)) for p in PERMS}
        canon=min(images)
        require(canon not in representatives,"repeated twelve-exception orbit")
        representatives.add(canon)
        raw_count+=len(images)
    require(len(representatives)==6753 and raw_count==4299876,"twelve-exception orbit counts differ")
    print(f"twelve-exception words: {len(representatives)} disjoint classes, {raw_count} labelings")


def check_additional_cold_runs():
    star=fetch_inputs("d5-star","axis_input.py")
    record=rows_file(ROOT/"audits"/"five-axis-star-cold.jsonl")
    original={row["case"]:row for name in ("d5-star-toy.jsonl","d5-star-005-161.jsonl")
              for row in rows_file(CERT/name)}
    require(len(record)==162 and {r['case'] for r in record}==set(star),"cold star coverage")
    for r in record:
        case=r['case']
        require(hashlib.sha256(star[case]).hexdigest()==r['sha256'] and
                int(original[case]['output'][-1].split()[6])==r['nodes'],"cold star tree differs")
    words={s:json.loads((CERT/f"empty-exc-{s}.json").read_bytes()) for s in (6,9)}
    words[12]=[list(map(int,ln.split())) for ln in (CERT/'empty-twelve-native.txt').read_bytes().splitlines()]
    seen=set()
    with gzip.open(ROOT/'audits'/'prior-empty-independent.tsv.gz','rb') as data:
        for ln in data:
            support,idx,cut,n,sha=ln.split();s,i=int(support),int(idx)
            raw=idx+b' '+cut+b' '+b' '.join(str(v).encode() for v in reversed(words[s][i]))+b'\n'
            require((s,i) not in seen and cut==b'4' and int(n)>0 and
                    hashlib.sha256(raw).hexdigest().encode()==sha,"cold lower-support receipt differs")
            seen.add((s,i))
    require(len(seen)==7214,"cold lower-support coverage")
    print("Alternate native runs verified for all 162 five-axis stars and 7214 low-support tables.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="compile and exhaust all profiles")
    parser.add_argument("--census-only",action="store_true",help="also independently regenerate the full twelve-word census")
    parser.add_argument("--compiler", help="path to a C++17 compiler")
    parser.add_argument("--independent", action="store_true",
                        help="compile the alternate meet-in-the-middle row generator for --full")
    parser.add_argument("--exe", type=Path, help="reuse a supplied compiled search executable")
    parser.add_argument("--case", type=int, help="replay this single case in --full mode")
    parser.add_argument("--family", choices=[f[0] for f in FAMILIES]+[f'upper-{k}' for k in UPPER_ENDPOINTS],
                        help="replay one complete projection family in --full mode")
    parser.add_argument("--empty-only",action="store_true",help="check only the final 146872 word-table trees")
    parser.add_argument("--jobs",type=int,default=1,help="simultaneous native empty-graph replays")
    args = parser.parse_args()
    if args.empty_only or args.family is None and args.case is None:
        cmd=[sys.executable,"-B",str(CERT/"complete-empty"/"verify_empty.py"),"--jobs",str(args.jobs)]
        if args.full: cmd.append("--native")
        elif args.census_only: cmd.append("--census")
        if args.compiler: cmd.extend(("--compiler",args.compiler))
        if args.independent: cmd.append("--independent")
        subprocess.run(cmd,cwd=ROOT,creationflags=FLAGS,check=True)
        if args.empty_only: return
    inspect_frequencies()
    regenerated = geometry(4, 36)
    require(json.loads(json.dumps(regenerated)) == json.loads((CERT / "d4-core-36-tables.json").read_bytes()),
            "four-axis profile regeneration differs")
    require(json.loads((CERT / "d4-core-36-screen.json").read_bytes()) == list(range(29)),
            "unjustified pruning of a four-axis profile")
    for m, code, count, surviving in ((4, 63, 59, 18), (5, 31, 3042, 162)):
        regenerated = geometry(m, code)
        name = f"d{m}-core-{code}"
        require(json.loads(json.dumps(regenerated)) == json.loads((CERT / f"{name}-tables.json").read_bytes()),
                f"axis profile regeneration differs for {code}")
        adjacency = [sum(value << j for j, value in enumerate(row)) for row in graph(code)]
        allowable = [i for i, item in enumerate(regenerated)
                     if all((word & adjacency[j]).bit_count() <= 1
                            for word in item["words"] for j in range(6) if (word >> j) & 1)]
        require(len(regenerated) == count and allowable == list(range(surviving))
                and allowable == json.loads((CERT / f"{name}-screen.json").read_bytes()),
                f"wrong set of words passing the matching test for {code}")
    regenerated = geometry(5, 1)
    require(json.loads(json.dumps(regenerated)) == json.loads((CERT / "d5-core-1-tables.json").read_bytes()),
            "single-edge profile regeneration differs")
    keep = nonsaturated_profiles(regenerated)
    require(len(regenerated)==2476 and len(keep)==2110
            and keep==json.loads((CERT / "d5-core-1-screen.json").read_bytes()),
            "single-edge saturated-row test differs")
    for u, expected, orbits in ((1,0,0),(2,2442,14),(3,225695,447)):
        total, representatives = exceptional_profiles(u)
        supplied = json.loads((CERT / f"empty-exc-{3*u}.json").read_bytes())
        require(total==expected and len(representatives)==orbits
                and [list(word) for word in representatives]==supplied,
                f"empty graph, {3*u} exceptions: profile regeneration differs")
    validate_twelve_words()
    jobs = validated_runs()
    check_additional_cold_runs()
    if args.family and args.family.startswith("upper-"):
        jobs += verify_upper()
    if args.full or args.census_only:
        with tempfile.TemporaryDirectory(prefix="census-",dir=ROOT) as tmp:
            directory=Path(tmp)
            census=find_compiler(directory,args.compiler,program="word-census")
            generated=directory/"words.txt"
            log=subprocess.check_output([str(census),"4",str(generated)],creationflags=FLAGS).decode("ascii")
            require(log.splitlines()[-1]=="FINAL support 12 labeled 4299876 orbits 6753","full word census")
            require(generated.read_text(encoding="ascii")==
                    (CERT/"empty-twelve-native.txt").read_text(encoding="ascii"),"twelve-word list differs")
            print("Fresh exhaustive twelve-exception word census passed.",flush=True)
            unrestricted=find_compiler(directory,args.compiler,program="all-words")
            prefix=directory/"upper"
            lines=subprocess.check_output([str(unrestricted),"6",str(prefix)],creationflags=FLAGS).decode("ascii").splitlines()
            expect={0:(1,1),6:(14,2442),9:(447,225695),12:(6753,4299876),
                    15:(36222,24399450),18:(66729,45558742),21:(38673,25998666),
                    24:(5162,3223407),27:(86,21520)}
            actual={int(s[1]):(int(s[3]),int(s[5])) for line in lines
                    for s in (line.split(),) if s and s[0]=="exceptions"}
            require(actual==expect and "columns 6 classes 154087 labelings 103729799" in lines,
                    "independent six-column incidence census")
            for k in UPPER_ENDPOINTS:
                require((directory/f"upper-{k}.txt").read_bytes()==(CERT/f"empty-complete-{k}.txt").read_bytes() or (directory/f"upper-{k}.txt").read_text(encoding="ascii")== (CERT/f"empty-complete-{k}.txt").read_text(encoding="ascii"),"upper-endpoint representative list")
            print("Fresh independent column augmentation reproduced all 154087 classes and upper-endpoint inputs.",flush=True)
    if args.full:
        if args.family is not None:
            jobs = [entry for entry in jobs if entry[0] == args.family]
        if args.case is not None:
            jobs = [entry for entry in jobs if entry[1] == args.case]
            require(len(jobs) == 1, "unknown case")
        with tempfile.TemporaryDirectory(prefix="replay-", dir=ROOT) as name:
            exe = args.exe.resolve() if args.exe else find_compiler(Path(name), args.compiler,args.independent)
            for family, case, scale, data in jobs:
                command = [str(exe), "--core", "--gram", "--scale", str(scale)]
                if family in ("d4-star", "d5-star", "d5-matching", "empty-six", "empty-nine", "empty-twelve") or family.startswith("upper-"):
                    command.append("--triple-roots")
                proc = subprocess.run(command, input=data, capture_output=True, creationflags=FLAGS)
                if proc.returncode:
                    proc = subprocess.run(command, input=data, capture_output=True, creationflags=FLAGS)
                require(proc.returncode == 0,
                        f"search failed for {family} case {case}: {proc.stderr.decode('ascii', errors='replace')}")
                output = proc.stdout.decode("ascii").splitlines()
                require(output and output[-1].startswith("FINAL tested 1 hits 0 nodes ")
                        and not any(token in line for line in output
                                    for token in ("unfinished", "time limit", "COMPLETE")),
                        f"fresh search failed for {family} case {case}")
                print(f"fresh search {family} {case}: {output[-1]}", flush=True)
    print("All requested checks passed.")


if __name__ == "__main__":
    main()
