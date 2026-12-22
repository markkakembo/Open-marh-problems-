#!/bin/sh
set -eu
cd "$(dirname "$0")"
lean --version
audit=$({
    cat Three.lean
    echo '#print axioms Three.threeWindows'
    echo '#print axioms Witness.threeHits'
    echo '#print axioms Witness.fourMean'
    echo '#eval (List.range 7).map (fun n => Three.total n Three.lo)'
} | lean -DwarningAsError=true --stdin)
printf '%s\n' "$audit"
printf '%s\n' "$audit" | python3 -c '
import ast, re, sys
from windows import three
lines = sys.stdin.read().strip().splitlines()
expected = {"Three.threeWindows", "Witness.threeHits", "Witness.fourMean"}
for line in lines[:-1]:
    match = re.fullmatch(r"\x27(.+?)\x27 depends on axioms: \[(.*)\]", line)
    if not match or set(match[2].split(", ")) - {"propext", "Classical.choice", "Quot.sound"}:
        raise SystemExit("Unexpected axiom report: " + line)
    expected.remove(match[1])
if expected or ast.literal_eval(lines[-1]) != [three(n) * 4**(n+1) for n in range(7)]:
    raise SystemExit("Missing theorem or mismatched totals")
'
python3 -m unittest -v test_windows
