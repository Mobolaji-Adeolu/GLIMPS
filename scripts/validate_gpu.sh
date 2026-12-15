#!/usr/bin/env bash
# validate_gpu.sh — Phase 4 item 2: hardware validation for the GLIMPS
# modern engine's --gpu path (MMseqs2-GPU). See PHASE4_NOTES.md, Item 2.
#
# The development VM has no GPU, so the --gpu plumbing ships as
# "implemented, hardware validation pending". This script performs the
# real validation on a CUDA machine (e.g. a WSL2 Ubuntu instance with
# an NVIDIA GPU passed through). It:
#   1. checks that a CUDA device is visible (nvidia-smi);
#   2. probes a direct `mmseqs easy-cluster --gpu 1` run — this is the
#      step that distinguishes a genuinely GPU-capable MMseqs build
#      from a CPU-only build that merely parses the option;
#   3. runs the GLIMPS modern engine twice on the synthetic seed-42
#      dataset (tests/test_e2e.py spec): once on CPU, once with --gpu,
#      and compares core-family counts and the PA/PoCP matrices.
#
# Usage:
#   micromamba run -n glimps bash scripts/validate_gpu.sh [REPO_DIR]
# (or activate the glimps environment first, then run it directly).
# REPO_DIR defaults to the parent directory of this script.
# All work files go to a fresh temp dir; the path is printed at the end.
set -u
REPO="${1:-$(cd "$(dirname "$0")/.." && pwd)}"
WORK="$(mktemp -d /tmp/glimps_gpu_validation.XXXXXX)"
echo "GLIMPS GPU validation"
echo "  repo:    $REPO"
echo "  workdir: $WORK"
echo

echo "== 1. CUDA device =="
HAS_GPU=0
if command -v nvidia-smi >/dev/null 2>&1 && nvidia-smi -L; then
    HAS_GPU=1
else
    echo "  no CUDA device visible via nvidia-smi."
fi
echo

echo "== 2. MMseqs =="
if command -v mmseqs >/dev/null 2>&1; then
    echo "  $(command -v mmseqs), version $(mmseqs version)"
else
    echo "  ERROR: mmseqs not on PATH (activate the glimps environment first)."
    exit 1
fi
echo

# Small protein FASTA for the direct GPU probe: two near-identical
# sequences, one unrelated.
cat > "$WORK/probe.fasta" <<'EOF'
>p1
MKTAYIAKQRQISFVKSHFSRQDILDLWIYHTQGYFPQSRQKCRQVLKTAIESVGRRVEA
>p2
MKTAYIAKQRQISFVKSHFSRQDILDLWIYHTQGYFPQSRQKCRQVLKTAIESVGRRVES
>p3
GGGGSSSSAAAACCCCWWWWYYYYHHHHKKKKDDDDNNNNQQQQEEEEPPPPRRRRTTTT
EOF

echo "== 3. Direct mmseqs easy-cluster --gpu 1 probe =="
GPU_PROBE="not run (no CUDA device)"
if [ "$HAS_GPU" = "1" ]; then
    if mmseqs easy-cluster "$WORK/probe.fasta" "$WORK/probe_out" "$WORK/probe_tmp" \
            --min-seq-id 0.9 --threads 1 --gpu 1 >"$WORK/probe.log" 2>&1 \
            && [ -s "$WORK/probe_out_cluster.tsv" ]; then
        GPU_PROBE="EXECUTED OK (GPU path ran; clusters: $(wc -l < "$WORK/probe_out_cluster.tsv") rows)"
    else
        GPU_PROBE="FAILED — see $WORK/probe.log (the installed MMseqs build likely lacks working GPU support)"
    fi
fi
echo "  $GPU_PROBE"
echo

echo "== 4. GLIMPS modern engine: CPU vs --gpu on the synthetic dataset =="
python3 - "$WORK" <<'PYEOF'
import os, random, sys
work = sys.argv[1]
AAS = "ACDEFGHIKLMNPQRSTVWY"
rng = random.Random(42)
def rand_seq(n):
    return "".join(rng.choice(AAS) for _ in range(n))
def mutate(seq):
    return "".join(
        rng.choice([a for a in AAS if a != ch]) if rng.random() < 0.08 else ch
        for ch in seq)
input_dir = os.path.join(work, "input")
os.makedirs(input_dir)
consensuses = [rand_seq(150) for _ in range(6)]
for g in range(1, 5):
    records = [mutate(c) for c in consensuses] + [rand_seq(130) for _ in range(2)]
    with open(os.path.join(input_dir, "Genome%d.fasta" % g), "w") as fh:
        for i, seq in enumerate(records, 1):
            fh.write(">prot%d\n%s\n" % (i, seq))
print("  synthetic dataset written to", input_dir)
PYEOF

run_engine () {  # $1 = label, $2 = extra args
    local label="$1"; shift
    local start end
    start=$(date +%s)
    python3 "$REPO/GLIMPS_Pipeline.py" -i "$WORK/input" -o "$WORK/${label}_out" \
        --engine modern --PAMatrix --POCP --AAI -t 2 --seed 42 "$@" \
        > "$WORK/${label}.stdout.log" 2>&1
    local rc=$?
    end=$(date +%s)
    echo "  $label run: exit $rc, wall $((end - start))s"
    grep "MMseqs compute mode" "$WORK/${label}.stdout.log" | sed 's/^/    /'
    grep "identified .* protein(s)" "$WORK/${label}.stdout.log" | sed 's/^/    /'
}

run_engine cpu
run_engine gpu --gpu

echo
echo "== 5. Output comparison (CPU vs --gpu) =="
# PA and PoCP are byte-compared. AAI is compared numerically: its
# aggregation sums per-family identities in family processing
# order, which can differ between the CPU and GPU runs (cluster
# return order), so values may differ by ~1 ULP (machine epsilon)
# even when the underlying families are identical. AAI passes
# when the max abs diff is <= 1e-12; the actual max diff is
# reported. Without python3, AAI falls back to a byte comparison
# with an explanatory note.
for f in PA_Matrix.tsv PoCP_Matrix.tsv; do
    a="$WORK/cpu_out/GLIMPSe Output/$f"
    b="$WORK/gpu_out/GLIMPSe Output/$f"
    if [ -f "$a" ] && [ -f "$b" ]; then
        if cmp -s "$a" "$b"; then
            echo "  $f: byte-identical"
        else
            echo "  $f: DIFFERS (inspect before trusting GPU results — see PHASE4_NOTES.md Item 2)"
        fi
    else
        echo "  $f: missing in one of the runs (check the run logs in $WORK)"
    fi
done

f=AAI_Matrix.tsv
a="$WORK/cpu_out/GLIMPSe Output/$f"
b="$WORK/gpu_out/GLIMPSe Output/$f"
if [ ! -f "$a" ] || [ ! -f "$b" ]; then
    echo "  $f: missing in one of the runs (check the run logs in $WORK)"
elif cmp -s "$a" "$b"; then
    echo "  $f: byte-identical"
elif command -v python3 >/dev/null 2>&1; then
    AAI_VERDICT="$(python3 - "$a" "$b" 1e-12 <<'PYEOF'
import csv, sys
def load(path):
    with open(path) as fh:
        rows = [r for r in csv.reader(fh, delimiter="\t") if r]
    header = rows[0][1:]
    return {row[0]: {col: float(val) for col, val in zip(header, row[1:])}
            for row in rows[1:]}
tol = float(sys.argv[3])
try:
    ta, tb = load(sys.argv[1]), load(sys.argv[2])
    if set(ta) != set(tb) or any(set(ta[k]) != set(tb[k]) for k in ta):
        print("DIFFERS (row/column labels do not match)")
        sys.exit(0)
    maxdiff = max(abs(ta[r][c] - tb[r][c]) for r in ta for c in ta[r])
except Exception as err:
    print("DIFFERS (could not compare numerically: %s)" % err)
    sys.exit(0)
if maxdiff <= tol:
    print("identical within floating-point tolerance (max abs diff %.3e)" % maxdiff)
else:
    print("DIFFERS (max abs diff %.3e exceeds tolerance %.0e — inspect before trusting GPU results; see PHASE4_NOTES.md Item 2)" % (maxdiff, tol))
PYEOF
)"
    echo "  $f: $AAI_VERDICT"
else
    echo "  $f: DIFFERS (byte comparison only — python3 unavailable for the numeric tolerance comparison; a ~1 ULP difference is expected from AAI summation order, see PHASE4_NOTES.md Item 2)"
fi

echo
echo "== Summary =="
echo "  CUDA device:        $HAS_GPU"
echo "  GPU probe:          $GPU_PROBE"
echo "  GLIMPS --gpu mode:  $(grep -h 'MMseqs compute mode' "$WORK/gpu.stdout.log" 2>/dev/null || echo 'unknown (run failed?)')"
echo "  Work dir (kept):    $WORK"
if [ "$HAS_GPU" = "1" ]; then
    echo "  => Hardware validation PERFORMED on this machine. Report the"
    echo "     summary lines above back so PHASE4_NOTES.md can be updated."
else
    echo "  => No CUDA device: only the CPU fallback path was exercised."
    echo "     Hardware validation is still pending a CUDA machine."
fi
