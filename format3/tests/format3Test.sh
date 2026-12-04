#!/bin/bash
# HAL format 3 tests: generated alignments only (halRandGen), so they need nothing
# outside this repository and its liftmap / twobit64 submodules (or sibling checkouts).
#
#   - halRandGen alignments (hdf5 and mmap back ends, several seeds) convert, pass
#     halToFormat3's own check against the input, and pass hal3Validate
#   - the same alignment gives byte-identical genome files from either back end
#   - an existing alignment is not overwritten
#   - hal validate catches corruption, missing and orphaned files, a swapped genome
#     file, a wrong parent, and a mis-ordered roster
#   - hal convert --checkOnly catches a genome's DNA replaced by another's
#   - over HTTP (a local range server; skipped when hal was built without libcurl),
#     a pack and a directory give the same output as the local files
#   - blockViz (the browser's C interface) on format 3 gives HDF5's species, chromosomes,
#     DNA and coalescence limits, and its blocks' aligned bases, on threads too
#   - hal depth gives halAlignmentDepth's wigs byte for byte; --copies and --onlyOrthologs
#     match the universal columns and hal2maf --onlyOrthologs
#   - hal liftover --wig gives each target base the maximum of what hal liftover maps
#     there (any pair of genomes, negative scores kept), and halWiggleLiftover's values
#     where that works (a lineage, scores of zero or more)
#   - hal mutations recovers a simulated branch's known mutations exactly (its table,
#     every junction, the parent's copy numbers, the substitutions, the rearrangements and
#     duplications) and the joins a simulated sibling shares with it, and agrees with hal
#     columns and with junctions, blocks, rearrangements and shared joins recomputed
#     from the runs on random simulated siblings and r7
#
# usage: format3Test.sh BINDIR
set -u
BIN=${1:-../bin}
TMP=$(mktemp -d -t format3Test.XXXXXX)
httpServer=
trap '[ -n "$httpServer" ] && kill $httpServer 2>/dev/null; rm -rf "$TMP"' EXIT
fails=0
check() {   # check "what" command...
    local what=$1; shift
    if "$@" >"$TMP/out" 2>&1; then echo "  ok   $what"; else echo "  FAIL $what"; sed 's/^/       /' "$TMP/out" | head -5; fails=$((fails + 1)); fi
}
refuses() {   # refuses "what" command...  (must exit non-zero, and not by crashing)
    local what=$1; shift
    "$@" >"$TMP/out" 2>&1
    local status=$?
    if [ $status -eq 0 ]; then echo "  FAIL $what (was accepted)"; fails=$((fails + 1))
    elif [ $status -ge 128 ]; then echo "  FAIL $what (crashed: exit status $status)"; fails=$((fails + 1))
    else echo "  ok   $what"; fi
}

echo "conversion:"
for seed in 1 7 23; do
    for fmt in hdf5 mmap; do
        "$BIN/halRandGen" --testRand --seed $seed --format $fmt "$TMP/r$seed.$fmt.hal" >/dev/null 2>&1
        check "seed $seed, $fmt: converts and passes the check against HAL" \
            "$BIN/hal" convert "$TMP/r$seed.$fmt.hal" "$TMP/r$seed.$fmt" --threads 3 --check 2000 --directory
        check "seed $seed, $fmt: hal3Validate passes" "$BIN/hal" validate "$TMP/r$seed.$fmt"
    done
    check "seed $seed: hdf5 and mmap inputs give identical genome files" \
        diff -r "$TMP/r$seed.hdf5/genomes" "$TMP/r$seed.mmap/genomes"
done
refuses "an existing alignment is not overwritten" "$BIN/hal" convert "$TMP/r1.hdf5.hal" "$TMP/r1.hdf5" --directory
check "--checkOnly passes on an intact alignment" "$BIN/hal" convert "$TMP/r1.hdf5.hal" "$TMP/r1.hdf5" --checkOnly

echo "hal validate catches:"
A="$TMP/r7.hdf5"
G=($(ls "$A/genomes" | sed -n 's/\.hgn$//p'))       # genome file stems
fresh() { rm -rf "$TMP/t"; cp -r "$A" "$TMP/t"; }
fresh; printf '\x55' | dd of="$TMP/t/genomes/${G[1]}.hgn" bs=1 seek=300 conv=notrunc 2>/dev/null
refuses "a corrupted .hgn" "$BIN/hal" validate "$TMP/t"
fresh; printf '\x55' | dd of="$TMP/t/genomes/${G[1]}.hgn" bs=1 seek=300 conv=notrunc 2>/dev/null
refuses "a corrupted .hgn, even with --noCrc" "$BIN/hal" validate "$TMP/t" --noCrc
fresh; rm "$TMP/t/genomes/${G[2]}.2bit"
refuses "a missing .2bit" "$BIN/hal" validate "$TMP/t"
fresh; cp "$TMP/t/genomes/${G[1]}.hgn" "$TMP/t/genomes/extra.hgn"
refuses "an orphaned genome file" "$BIN/hal" validate "$TMP/t"
fresh; cp "$TMP/t/genomes/${G[1]}.hgn" "$TMP/t/genomes/${G[2]}.hgn"
refuses "one genome's .hgn in place of another's (--noCrc)" "$BIN/hal" validate "$TMP/t" --noCrc
# re-parent the first non-root genome (a child of the root) under the last one listed
fresh; awk -F'\t' 'BEGIN{OFS="\t"} NR==FNR {if ($1=="genome") last=$2; next}
    $1=="genome" && $3!="-" && !done {$3=last; done=1} {print}' "$A/manifest" "$A/manifest" >"$TMP/t/manifest"
refuses "a wrong parent in the roster" "$BIN/hal" validate "$TMP/t"
fresh; awk 'NR==1{print; next} /^genome\t/ && !held {held=$0; next} {print} END{print held}' "$A/manifest" >"$TMP/t/manifest"
refuses "the root not listed first" "$BIN/hal" validate "$TMP/t"

echo "hal validate --genome:"
anc=; for g in "${G[@]}"; do
    [ -n "$("$BIN/hal" stats "$A" --children "$g")" ] && [ -n "$("$BIN/hal" stats "$A" --parent "$g")" ] && { anc=$g; break; }
done
kids=($("$BIN/hal" stats "$A" --children "$anc")); par=$("$BIN/hal" stats "$A" --parent "$anc")
other=; for g in "${G[@]}"; do case " $anc $par ${kids[*]} " in *" $g "*) continue ;; esac; other=$g; break; done
check "passes on an intact alignment (--genome $anc)" "$BIN/hal" validate "$A" --genome "$anc"
fresh; printf '\x55' | dd of="$TMP/t/genomes/$anc.hgn" bs=1 seek=300 conv=notrunc 2>/dev/null
refuses "--genome $anc catches its corrupted .hgn" "$BIN/hal" validate "$TMP/t" --genome "$anc"
check "--genome $other (not $anc, its parent or a child) does not read it" "$BIN/hal" validate "$TMP/t" --genome "$other"
fresh; cp "$TMP/t/genomes/$other.hgn" "$TMP/t/genomes/${kids[0]}.hgn"
refuses "--genome $anc catches a child's genome file that is not for it" "$BIN/hal" validate "$TMP/t" --genome "$anc" --noCrc
refuses "--genome of a genome that is not there" "$BIN/hal" validate "$A" --genome nosuchgenome

echo "hal convert --checkOnly catches:"
fresh; cp "$TMP/t/genomes/${G[1]}.2bit" "$TMP/t/genomes/${G[2]}.2bit"
refuses "one genome's DNA in place of another's" "$BIN/hal" convert "$TMP/r7.hdf5.hal" "$TMP/t" --checkOnly

echo "hal liftover against halLiftover:"
if [ ! -x "$BIN/halLiftover" ] || [ ! -x "$BIN/halStats" ]; then
    echo "  skip (needs halLiftover and halStats: build the liftover and stats modules)"
else
    # With paralogs traversed, the output must be byte-identical to halLiftover's, or --
    # where its line grouping depends on HAL's segmentation, in overlapping paralogs --
    # the same aligned bases, strands and fields.  --noDupes follows HAL's stored
    # canonical-paralog pointers, which format 3 replaces with a rule (the copy with the
    # smallest child coordinate); on Cactus alignments they agree, but halRandGen's
    # pointers are arbitrary, so here --noDupes is only required to pick from the
    # traversed copies, and its agreement with halLiftover is reported.
    cat >"$TMP/cmp.py" <<'PYEOF'
import sys, collections
def bases(path):
    c = collections.Counter()
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        s, e = int(f[1]), int(f[2])
        key = (f[0], f[5] if len(f) > 5 else ".", tuple(f[3:5]))
        if len(f) >= 12:
            sizes = [int(x) for x in f[10].rstrip(",").split(",")]
            starts = [int(x) for x in f[11].rstrip(",").split(",")]
            blocks = [(s + b, s + b + l) for b, l in zip(starts, sizes)]
        else:
            blocks = [(s, e)]
        for bs, be in blocks:
            for p in range(bs, be): c[key + (p,)] += 1
    return c
mode, x, y = sys.argv[1:4]
if mode == "within":        # every base of x is a base of y (as often)
    print("ok" if not (bases(x) - bases(y)) else "OUTSIDE")
elif mode == "setwithin":   # every base of x is a base of y
    print("ok" if set(bases(x)) <= set(bases(y)) else "OUTSIDE")
elif open(x).read() == open(y).read():
    print("bytes")
else:
    print("bases" if bases(x) == bases(y) else "DIFFERENT")
PYEOF
    H="$TMP/r7.hdf5.hal"; A="$TMP/r7.hdf5"
    genomes=($("$BIN/halStats" --genomes "$H"))
    nb=0; nbase=0; ndup=0; ndupAgree=0
    for src in "${genomes[@]:0:4}"; do
        "$BIN/halStats" --sequenceStats "$src" "$H" | awk -F', ' 'NR>1 && $2>0 {print $1"\t"$2}' >"$TMP/seqs"
        # intervals of several widths and strands, as BED6 and as BED12 with two blocks
        awk 'BEGIN{srand(7)} {n[NR]=$1; l[NR]=$2} END{for (i=0;i<40;i++){k=1+int(rand()*NR); w=1+int(rand()*2000); s=int(rand()*l[k]); if(s+w>l[k]) w=l[k]-s; if(w<1) continue;
            st=substr("+-.", 1+int(rand()*3), 1); printf "%s\t%d\t%d\tr%d\t0\t%s\n", n[k], s, s+w, i, st;
            if (w>=4) {h=int(w/2); printf "%s\t%d\t%d\tb%d\t0\t%s\t%d\t%d\t0,0,0\t2\t%d,%d,\t0,%d,\n", n[k], s, s+w, i, st, s, s+w, h-1, w-h, h >"/dev/stderr"}}}' \
            "$TMP/seqs" >"$TMP/in6.bed" 2>"$TMP/in12.bed"
        for tgt in "${genomes[@]}"; do
            [ "$src" = "$tgt" ] && continue
            for bed in in6 in12; do
                "$BIN/halLiftover" "$H" "$src" "$TMP/$bed.bed" "$tgt" "$TMP/hal.bed" 2>/dev/null
                "$BIN/hal" liftover "$A" "$src" "$TMP/$bed.bed" "$tgt" "$TMP/f3.bed" 2>/dev/null
                case $(python3 "$TMP/cmp.py" same "$TMP/hal.bed" "$TMP/f3.bed") in
                    bytes) nb=$((nb + 1)) ;;
                    bases) nbase=$((nbase + 1)) ;;
                    *) echo "  FAIL $src -> $tgt $bed: different aligned bases"; fails=$((fails + 1)) ;;
                esac
                "$BIN/halLiftover" "$H" "$src" "$TMP/$bed.bed" "$tgt" "$TMP/haln.bed" --noDupes 2>/dev/null
                "$BIN/hal" liftover "$A" "$src" "$TMP/$bed.bed" "$tgt" "$TMP/f3n.bed" --noDupes 2>/dev/null
                ndup=$((ndup + 1))
                [ "$(python3 "$TMP/cmp.py" same "$TMP/haln.bed" "$TMP/f3n.bed")" != DIFFERENT ] && ndupAgree=$((ndupAgree + 1))
                if [ "$(python3 "$TMP/cmp.py" within "$TMP/f3n.bed" "$TMP/f3.bed")" != ok ]; then
                    echo "  FAIL $src -> $tgt $bed --noDupes: maps outside the traversed copies"; fails=$((fails + 1))
                fi
            done
        done
    done
    echo "  ok   $((nb + nbase)) runs: $nb byte-identical, $nbase the same aligned bases grouped differently"
    echo "  ok   $ndup --noDupes runs pick from the traversed copies ($ndupAgree agree with halLiftover's pointers)"

    # PSL: byte-identical, or the same aligned base pairs with the same match, mismatch,
    # repeat-match and N totals per query/target sequence pair (the line grouping can
    # differ as for BED).  halRandGen's DNA is the same in every genome, so mismatches
    # are not exercised here (they were checked against halLiftover on evolver).
    cat >"$TMP/pslcmp.py" <<'PYEOF'
import sys, collections
def load(path, named):
    pairs, counts = collections.Counter(), collections.Counter()
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if named: f = f[1:]
        c = list(map(int, f[0:4]))
        qs, ts, qn, qsize, tn, tsize = f[8][0], f[8][1], f[9], int(f[10]), f[13], int(f[14])
        sizes, qst, tst = ([int(x) for x in f[k].rstrip(",").split(",")] for k in (18, 19, 20))
        if sum(sizes) != sum(c): return None
        for k in range(4): counts[(qn, tn, k)] += c[k]
        for sz, q, t in zip(sizes, qst, tst):
            for i in range(sz):
                qp = q + i if qs != "-" else qsize - 1 - (q + i)
                tp = t + i if ts != "-" else tsize - 1 - (t + i)
                pairs[(qn, tn, qp, tp, (qs == "-") != (ts == "-"))] += 1
    return pairs, counts
x, y = sys.argv[1:3]
if open(x).read() == open(y).read(): print("bytes")
else:
    a, b = load(x, len(sys.argv) > 3), load(y, len(sys.argv) > 3)
    print("bases" if a is not None and a == b else "DIFFERENT")
PYEOF
    np=0; npb=0
    for src in "${genomes[@]:0:3}"; do
        "$BIN/halStats" --sequenceStats "$src" "$H" | awk -F', ' 'NR>1 && $2>0 {print $1"\t"$2}' >"$TMP/seqs"
        # random BED6 lines of every strand, BED12 lines, and each sequence whole (as
        # cactus-hal2chains asks)
        awk 'BEGIN{srand(11)} {n[NR]=$1; l[NR]=$2} END{for (i=0;i<30;i++){k=1+int(rand()*NR); w=1+int(rand()*3000); s=int(rand()*l[k]); if(s+w>l[k]) w=l[k]-s; if(w<1) continue;
            printf "%s\t%d\t%d\tr%d\t0\t%s\n", n[k], s, s+w, i, substr("+-.", 1+int(rand()*3), 1);
            if (w>=4) {h=int(w/2); printf "%s\t%d\t%d\tb%d\t0\t%s\t%d\t%d\t0,0,0\t2\t%d,%d,\t0,%d,\n", n[k], s, s+w, i, substr("+-", 1+int(rand()*2), 1), s, s+w, h-1, w-h, h >"/dev/stderr"}}
            for (k=1;k<=NR;k++) printf "%s\t0\t%d\twhole%d\t0\t+\n", n[k], l[k], k}' "$TMP/seqs" >"$TMP/p6.bed" 2>"$TMP/p12.bed"
        for tgt in "${genomes[@]}"; do
            [ "$src" = "$tgt" ] && continue
            for bed in p6 p12; do
                "$BIN/halLiftover" "$H" "$src" "$TMP/$bed.bed" "$tgt" "$TMP/hal.psl" --outPSL 2>/dev/null
                "$BIN/hal" liftover "$A" "$src" "$TMP/$bed.bed" "$tgt" "$TMP/f3.psl" --outPSL 2>/dev/null
                case $(python3 "$TMP/pslcmp.py" "$TMP/hal.psl" "$TMP/f3.psl") in
                    bytes) np=$((np + 1)) ;;
                    bases) npb=$((npb + 1)) ;;
                    *) echo "  FAIL $src -> $tgt $bed --outPSL: different aligned bases or counts"; fails=$((fails + 1)) ;;
                esac
            done
        done
    done
    echo "  ok   --outPSL, $((np + npb)) runs: $np byte-identical, $npb the same base pairs and counts grouped differently"
    "$BIN/halLiftover" "$H" "${genomes[1]}" "$TMP/p6.bed" "${genomes[2]}" "$TMP/hal.psl" --outPSLWithName 2>/dev/null
    "$BIN/hal" liftover "$A" "${genomes[1]}" "$TMP/p6.bed" "${genomes[2]}" "$TMP/f3.psl" --outPSLWithName 2>/dev/null
    check "--outPSLWithName as halLiftover's" sh -c "python3 '$TMP/pslcmp.py' '$TMP/hal.psl' '$TMP/f3.psl' named | grep -qv DIFFERENT"

    # hal paf: over whole sequences (or --bed intervals), the aligned base pairs of
    # hal liftover --outPSL, for every pair of genomes, with and without --noDupes; each
    # branch with hal2paf's pairs and column 10; the same output on any number of threads.
    # pafcmp.py reads PSL or PAF (walking each CIGAR, which must end where the line says),
    # joins each file's blocks where they continue one another, and compares them; with
    # "matches", also column 10 (PSL: matches + repMatches) per sequence pair.
    cat >"$TMP/pafcmp.py" <<'PYEOF'
import sys, re, collections
def blocks(path):
    out, counts = [], collections.Counter()
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if len(f) >= 21 and f[8] in ("++", "+-", "-+", "--"):
            qs, ts, qn, qsize, tn, tsize = f[8][0], f[8][1], f[9], int(f[10]), f[13], int(f[14])
            sizes, qst, tst = ([int(x) for x in f[k].rstrip(",").split(",")] for k in (18, 19, 20))
            strand = "-" if (qs == "-") != (ts == "-") else "+"
            for n, q, t in zip(sizes, qst, tst):
                if qs == "-": q = qsize - q - n
                if ts == "-": t = tsize - t - n
                out.append((qn, tn, strand, q, t, n))
            counts[(qn, tn)] += int(f[0]) + int(f[2])
        else:
            qn, q0, q1, strand, tn, t0, t1 = f[0], int(f[2]), int(f[3]), f[4], f[5], int(f[7]), int(f[8])
            qn, tn = qn.split(".", 1)[-1], tn.split(".", 1)[-1]
            cg = [x for x in f[12:] if x.startswith("cg:Z:")][0][5:]
            t, q = t0, (q0 if strand == "+" else q1)       # the target forward; the query backward on -
            for n, o in re.findall(r"(\d+)([MID])", cg):
                n = int(n)
                if o == "M":
                    out.append((qn, tn, strand, q if strand == "+" else q - n, t, n))
                    t += n
                if o in "MI": q += n if strand == "+" else -n
                if o == "D": t += n
            if t != t1 or q != (q1 if strand == "+" else q0): raise SystemExit("CIGAR does not fit: " + line[:200])
            counts[(qn, tn)] += int(f[9])
    def diag(b): return b[4] - b[3] if b[2] == "+" else b[4] + b[5] - 1 + b[3]
    out.sort(key=lambda b: (b[0], b[1], b[2], diag(b), b[3]))
    joined = []
    for b in out:
        if joined and joined[-1][:3] == b[:3] and diag(joined[-1]) == diag(b) and joined[-1][3] + joined[-1][5] == b[3]:
            p = joined[-1]
            joined[-1] = (p[0], p[1], p[2], p[3], p[4] if b[2] == "+" else b[4], p[5] + b[5])
        else:
            joined.append(b)
    return collections.Counter((b[0], b[1], b[2], diag(b), b[3], b[5]) for b in joined), counts
(a, ca), (b, cb) = blocks(sys.argv[1]), blocks(sys.argv[2])
print("same" if a == b and (len(sys.argv) < 4 or ca == cb) else "DIFFERENT")
PYEOF
    npaf=0
    for src in "${genomes[@]:0:4}"; do
        "$BIN/hal" stats "$A" --chromSizes "$src" | awk '$2>0 {print $1"\t0\t"$2"\tw\t0\t+"}' >"$TMP/whole.bed"
        for tgt in "${genomes[@]}"; do
            [ "$src" = "$tgt" ] && continue
            for nd in "" --noDupes; do
                "$BIN/hal" liftover $nd --outPSL "$A" "$src" "$TMP/whole.bed" "$tgt" "$TMP/l.psl" 2>/dev/null
                "$BIN/hal" paf $nd "$A" "$src" "$tgt" "$TMP/p.paf"
                if [ "$(python3 "$TMP/pafcmp.py" "$TMP/l.psl" "$TMP/p.paf")" = same ]; then npaf=$((npaf + 1))
                else echo "  FAIL hal paf $nd $src -> $tgt: not liftover --outPSL's aligned pairs"; fails=$((fails + 1)); fi
            done
        done
    done
    echo "  ok   hal paf, $npaf runs: liftover --outPSL's aligned base pairs, every CIGAR fitting its line"
    if [ -x "$BIN/hal2paf" ]; then
        "$BIN/hal2paf" "$H" >"$TMP/old.paf"
        nbr=0
        for g in "${genomes[@]}"; do
            p=$("$BIN/halStats" --parent "$g" "$H")
            { [ -z "$p" ] || [ "$p" = NULL ]; } && continue
            grep "^$g\." "$TMP/old.paf" >"$TMP/oldg.paf"
            "$BIN/hal" paf "$A" "$g" "$p" "$TMP/p.paf"
            if [ "$(python3 "$TMP/pafcmp.py" "$TMP/oldg.paf" "$TMP/p.paf" matches)" = same ]; then nbr=$((nbr + 1))
            else echo "  FAIL hal paf $g -> $p: not hal2paf's aligned pairs and matches"; fails=$((fails + 1)); fi
        done
        echo "  ok   hal paf, $nbr branches: hal2paf's aligned base pairs and matches"
    fi
    "$BIN/hal" paf "$A" "${genomes[3]},${genomes[4]}" "${genomes[1]}" "$TMP/t1.paf"
    "$BIN/hal" paf --threads 3 "$A" "${genomes[3]},${genomes[4]}" "${genomes[1]}" "$TMP/t3.paf"
    check "hal paf --threads 3 writes what one thread does" cmp "$TMP/t1.paf" "$TMP/t3.paf"
    "$BIN/hal" stats "$A" --chromSizes "${genomes[3]}" | awk 'BEGIN{srand(5)} $2>0 {for (i=0;i<5;i++){s=int(rand()*$2); w=1+int(rand()*5000);
        if (s+w>$2) w=$2-s; if (w>0) printf "%s\t%d\t%d\tb%d\t0\t+\n", $1, s, s+w, i}}' >"$TMP/pb.bed"
    "$BIN/hal" liftover --outPSL "$A" "${genomes[3]}" "$TMP/pb.bed" "${genomes[1]}" "$TMP/l.psl" 2>/dev/null
    "$BIN/hal" paf --bed "$TMP/pb.bed" "$A" "${genomes[3]}" "${genomes[1]}" "$TMP/p.paf"
    check "hal paf --bed: liftover --outPSL's pairs for the same intervals" \
        sh -c "python3 '$TMP/pafcmp.py' '$TMP/l.psl' '$TMP/p.paf' | grep -qx same"
    refuses "hal paf --bed with two source genomes" \
        "$BIN/hal" paf --bed "$TMP/pb.bed" "$A" "${genomes[3]},${genomes[4]}" "${genomes[1]}"
    refuses "hal paf from a genome to itself" "$BIN/hal" paf "$A" "${genomes[1]}" "${genomes[1]}"

    # --coalescenceLimit.  Up to the limit's child, the paralogs come from each genome's
    # own copies; above the lowest common ancestor's parent they are carried back down
    # through canonical copies, which halRandGen sets arbitrarily (see --noDupes above).
    # So: with the limit at the common ancestor or its parent, as halLiftover; at the
    # root, more than without a limit, within what every copy would give, and the
    # agreement with halLiftover reported.
    ancestors() { local g=$1; while [ -n "$g" ]; do echo "$g"; g=$("$BIN/hal" stats "$A" --parent "$g" 2>/dev/null); done; }
    root=$("$BIN/hal" stats "$A" --root)
    nl=0; nlAgree=0; nlRoot=0
    for src in "${genomes[@]:1:4}"; do
        "$BIN/halStats" --sequenceStats "$src" "$H" | awk -F', ' 'NR>1 && $2>0 {print $1"\t"$2}' >"$TMP/seqs"
        awk 'BEGIN{srand(13)} {n[NR]=$1; l[NR]=$2} END{for (i=0;i<30;i++){k=1+int(rand()*NR); w=1+int(rand()*3000); s=int(rand()*l[k]); if(s+w>l[k]) w=l[k]-s; if(w<1) continue;
            printf "%s\t%d\t%d\tr%d\t0\t%s\n", n[k], s, s+w, i, substr("+-", 1+int(rand()*2), 1)}}' "$TMP/seqs" >"$TMP/c6.bed"
        for tgt in "${genomes[@]}"; do
            [ "$src" = "$tgt" ] && continue
            mrca=$(grep -Fxf <(ancestors "$src") <(ancestors "$tgt") | head -1)
            [ "$mrca" = "$root" ] && continue
            above=$("$BIN/hal" stats "$A" --parent "$mrca")
            for lim in "$mrca" "$above"; do
                "$BIN/halLiftover" "$H" "$src" "$TMP/c6.bed" "$tgt" "$TMP/hal.bed" --coalescenceLimit "$lim" 2>/dev/null
                "$BIN/hal" liftover "$A" "$src" "$TMP/c6.bed" "$tgt" "$TMP/f3.bed" --coalescenceLimit "$lim" 2>/dev/null
                nl=$((nl + 1))
                [ "$(python3 "$TMP/cmp.py" same "$TMP/hal.bed" "$TMP/f3.bed")" = DIFFERENT ] &&
                    { echo "  FAIL $src -> $tgt --coalescenceLimit $lim: different aligned bases"; fails=$((fails + 1)); }
            done
            "$BIN/hal" liftover "$A" "$src" "$TMP/c6.bed" "$tgt" "$TMP/f3.bed" 2>/dev/null
            "$BIN/hal" liftover "$A" "$src" "$TMP/c6.bed" "$tgt" "$TMP/f3r.bed" --coalescenceLimit "$root" 2>/dev/null
            "$BIN/halLiftover" "$H" "$src" "$TMP/c6.bed" "$tgt" "$TMP/hal.bed" --coalescenceLimit "$root" 2>/dev/null
            nlRoot=$((nlRoot + 1))
            [ "$(python3 "$TMP/cmp.py" same "$TMP/hal.bed" "$TMP/f3r.bed")" != DIFFERENT ] && nlAgree=$((nlAgree + 1))
            # every copy of every ancestral base: for each genome from the common ancestor
            # up, lift there, then down with every copy
            : >"$TMP/all.bed"
            for g in $(ancestors "$mrca"); do
                "$BIN/hal" liftover "$A" "$src" "$TMP/c6.bed" "$g" "$TMP/up.bed" 2>/dev/null
                awk -F'\t' 'BEGIN{OFS="\t"} {print $1, $2, $3}' "$TMP/up.bed" >"$TMP/up3.bed"
                if [ "$g" = "$tgt" ]; then cp "$TMP/up3.bed" "$TMP/down.bed"
                else "$BIN/hal" liftover "$A" "$g" "$TMP/up3.bed" "$tgt" "$TMP/down.bed" 2>/dev/null; fi
                cat "$TMP/down.bed" >>"$TMP/all.bed"
            done
            awk -F'\t' 'BEGIN{OFS="\t"} {print $1, $2, $3}' "$TMP/f3r.bed" >"$TMP/f3r3.bed"
            awk -F'\t' 'BEGIN{OFS="\t"} {print $1, $2, $3}' "$TMP/f3.bed" >"$TMP/f33.bed"
            if [ "$(python3 "$TMP/cmp.py" within "$TMP/f33.bed" "$TMP/f3r3.bed")" != ok ] ||
               [ "$(python3 "$TMP/cmp.py" setwithin "$TMP/f3r3.bed" "$TMP/all.bed")" != ok ]; then
                echo "  FAIL $src -> $tgt --coalescenceLimit $root: not between no limit and every copy"; fails=$((fails + 1))
            fi
        done
    done
    echo "  ok   --coalescenceLimit at the common ancestor or its parent as halLiftover, $nl runs"
    echo "  ok   --coalescenceLimit at the root between no limit and every copy, $nlRoot runs ($nlAgree agree with halLiftover's pointers)"
    leaf=$("$BIN/hal" stats "$A" | sed -n '/^GenomeName/,$p' | awk -F', ' '$2==0 {print $1; exit}')
    refuses "--coalescenceLimit below the common ancestor" "$BIN/hal" liftover "$A" "$leaf" "$TMP/c6.bed" "$root" "$TMP/x.bed" --coalescenceLimit "$leaf"
    check "--coalescenceLimit ignored with --noDupes, as halLiftover" \
        "$BIN/hal" liftover "$A" "$leaf" "$TMP/c6.bed" "$root" "$TMP/x.bed" --coalescenceLimit "$leaf" --noDupes
fi

echo "hal convert from format 3 to HAL:"
if [ ! -x "$BIN/halValidate" ] || [ ! -x "$BIN/halLiftover" ] || [ ! -x "$BIN/halStats" ]; then
    echo "  skip (needs halValidate, halLiftover and halStats)"
else
    for seed in 1 7 23; do
        A="$TMP/r$seed.hdf5"
        rm -rf "$TMP/b$seed.hal" "$TMP/b$seed.mmap.hal" "$TMP/b$seed" "$TMP/b$seed.m"
        check "seed $seed: to HAL, checked against the format 3 input, and halValidate passes" \
            sh -c "'$BIN/hal' convert '$A' '$TMP/b$seed.hal' --check 2000 >/dev/null && '$BIN/halValidate' '$TMP/b$seed.hal' >/dev/null"
        "$BIN/hal" convert "$TMP/b$seed.hal" "$TMP/b$seed" --directory >/dev/null 2>&1
        check "seed $seed: ... and back to format 3, every file as the first conversion's" diff -r "$A" "$TMP/b$seed"
        "$BIN/hal" convert "$A" "$TMP/b$seed.mmap.hal" --format mmap >/dev/null 2>&1
        "$BIN/hal" convert "$TMP/b$seed.mmap.hal" "$TMP/b$seed.m" --directory >/dev/null 2>&1
        check "seed $seed: the same through mmap" diff -r "$A/genomes" "$TMP/b$seed.m/genomes"
        check "seed $seed: no more top segments than the HAL it came from" \
            sh -c "test \$('$BIN/halStats' '$TMP/b$seed.hal' | awk -F', ' 'NR > 2 && NF > 4 {t += \$5} END {print t}') -le \$('$BIN/halStats' '$TMP/r$seed.hdf5.hal' | awk -F', ' 'NR > 2 && NF > 4 {t += \$5} END {print t}')"
    done
    # halLiftover on the HAL written back follows canonical pointers made by format 3's rule,
    # so --noDupes must now agree with hal liftover (on halRandGen's own HALs it cannot)
    H="$TMP/b7.hal"; A="$TMP/r7.hdf5"
    genomes=($("$BIN/halStats" --genomes "$H"))
    nl=0; bad=0
    for src in "${genomes[@]:0:4}"; do
        "$BIN/halStats" --sequenceStats "$src" "$H" | awk -F', ' 'NR>1 && $2>0 {print $1"\t"$2}' >"$TMP/seqs"
        awk 'BEGIN{srand(17)} {n[NR]=$1; l[NR]=$2} END{for (i=0;i<30;i++){k=1+int(rand()*NR); w=1+int(rand()*2000); s=int(rand()*l[k]); if(s+w>l[k]) w=l[k]-s; if(w<1) continue;
            printf "%s\t%d\t%d\tr%d\t0\t%s\n", n[k], s, s+w, i, substr("+-", 1+int(rand()*2), 1)}}' "$TMP/seqs" >"$TMP/bk.bed"
        for tgt in "${genomes[@]}"; do
            [ "$src" = "$tgt" ] && continue
            for d in "" --noDupes; do
                "$BIN/halLiftover" "$H" "$src" "$TMP/bk.bed" "$tgt" "$TMP/hal.bed" $d 2>/dev/null
                "$BIN/hal" liftover "$A" "$src" "$TMP/bk.bed" "$tgt" "$TMP/f3.bed" $d 2>/dev/null
                nl=$((nl + 1))
                [ "$(python3 "$TMP/cmp.py" same "$TMP/hal.bed" "$TMP/f3.bed")" = DIFFERENT ] && bad=$((bad + 1))
            done
        done
    done
    check "halLiftover on it, with and without --noDupes, maps the bases hal liftover maps ($nl runs)" test $bad -eq 0
    refuses "--format other than hdf5 or mmap" "$BIN/hal" convert "$A" "$TMP/bx.hal" --format nope
    refuses "an existing HAL is not overwritten" "$BIN/hal" convert "$A" "$TMP/b7.hal"
    # a failure leaves nothing that looks like a HAL file; --noDna both ways
    rm -rf "$TMP/bb" "$TMP/bb.hal" "$TMP/bb.hal.convert-tmp"; cp -r "$A" "$TMP/bb"
    rm "$TMP/bb/genomes/$(ls "$TMP/bb/genomes" | grep '\.2bit$' | tail -1)"
    refuses "a missing .2bit fails the conversion to HAL" "$BIN/hal" convert "$TMP/bb" "$TMP/bb.hal"
    check "... and leaves no output, nor its temporary file" sh -c "test ! -e '$TMP/bb.hal' && test ! -e '$TMP/bb.hal.convert-tmp'"
    rm -rf "$TMP/bn.hal" "$TMP/bn" "$TMP/nd.hal"
    check "--noDna to HAL: no DNA, valid, and back to format 3 with no .2bit" \
        sh -c "'$BIN/hal' convert '$A' '$TMP/bn.hal' --noDna >/dev/null && '$BIN/halValidate' '$TMP/bn.hal' >/dev/null && '$BIN/hal' convert '$TMP/bn.hal' '$TMP/bn' --directory >/dev/null && ! ls '$TMP/bn/genomes' | grep -q '2bit'"
    check "--noDna to format 3: checked (the DNA not), valid, no .2bit" \
        sh -c "'$BIN/hal' convert '$TMP/r7.hdf5.hal' '$TMP/nd.hal' --noDna >/dev/null && '$BIN/hal' validate '$TMP/nd.hal' >/dev/null && ! '$BIN/hal' ls '$TMP/nd.hal' | grep -q '2bit'"
    refuses "--threads is for converting to format 3" "$BIN/hal" convert "$A" "$TMP/bx.hal" --threads 2
fi

echo "hal maf against hal2maf:"
if [ ! -x "$BIN/hal2maf" ] || [ ! -x "$BIN/halStats" ]; then
    echo "  skip (needs hal2maf and halStats: build the maf and stats modules)"
else
    # Blocks are cut differently by design; what must agree is every column holding a
    # reference base: the reference base and every other base in it, with strand and
    # letter.  (--noDupes is left out: halRandGen's canonical-paralog pointers are
    # arbitrary, see the liftover tests.)
    cat >"$TMP/mafcols.py" <<'PYEOF'
import sys
rows = []
out = sys.stdout
def fwd(r, p):
    return p if r[2] == "+" else r[3] - 1 - p
def flush():
    if not rows: return
    anc = rows[0]
    apos, p = [], anc[1]
    for c in anc[4]:
        if c == "-": apos.append(None)
        else: apos.append(fwd(anc, p)); p += 1
    for x in apos:
        if x is not None: out.write("REF\t%s\t%d\n" % (anc[0], x))
    for r in rows[1:]:
        p = r[1]
        for i, c in enumerate(r[4]):
            if c == "-": continue
            if apos[i] is not None:
                out.write("%s\t%d\t%s\t%d\t%s\t%s\n" % (anc[0], apos[i], r[0], fwd(r, p), "+" if r[2] == anc[2] else "-", c))
            p += 1
for line in open(sys.argv[1]):
    if line.startswith("a"):
        flush(); rows = []
    elif line.startswith("s"):
        t = line.split()
        rows.append((t[1], int(t[2]), t[4], int(t[5]), t[6]))
flush()
PYEOF
    nmaf=0
    for seed in 1 7; do
        H="$TMP/r$seed.hdf5.hal"; A="$TMP/r$seed.hdf5"
        genomes=($("$BIN/halStats" --genomes "$H"))
        for ref in "${genomes[0]}" "${genomes[1]}" "${genomes[${#genomes[@]}-1]}"; do
            for opt in "" --onlyOrthologs --noAncestors; do
                if [ "$opt" = --noAncestors ] && [ "$("$BIN/halStats" "$H" | awk -F', ' -v g="$ref" '$1==g {print $2}')" != 0 ]; then
                    # an ancestral reference: both must refuse
                    if "$BIN/hal2maf" "$H" "$TMP/h.maf" --refGenome "$ref" $opt 2>/dev/null ||
                       "$BIN/hal" maf "$A" "$TMP/f.maf" --refGenome "$ref" --uncompressed $opt 2>/dev/null; then
                        echo "  FAIL seed $seed: --noAncestors with ancestral reference $ref was accepted"; fails=$((fails + 1))
                    fi
                    continue
                fi
                "$BIN/hal2maf" "$H" "$TMP/h.maf" --refGenome "$ref" $opt 2>/dev/null
                "$BIN/hal" maf "$A" "$TMP/f.maf" --refGenome "$ref" --uncompressed $opt 2>/dev/null
                python3 "$TMP/mafcols.py" "$TMP/h.maf" | LC_ALL=C sort >"$TMP/h.cols"
                python3 "$TMP/mafcols.py" "$TMP/f.maf" | LC_ALL=C sort >"$TMP/f.cols"
                if cmp -s "$TMP/h.cols" "$TMP/f.cols" && [ -s "$TMP/h.cols" ]; then
                    nmaf=$((nmaf + 1))
                else
                    echo "  FAIL seed $seed ref $ref $opt: columns differ from hal2maf"; fails=$((fails + 1))
                fi
            done
        done
    done
    echo "  ok   $nmaf exports: every reference column identical to hal2maf's, bases included"
    "$BIN/hal" maf "$TMP/r7.hdf5" "$TMP/z.maf.gz" 2>/dev/null
    "$BIN/hal" maf "$TMP/r7.hdf5" "$TMP/z.maf" --uncompressed 2>/dev/null
    check "BGZF output decompresses to the plain output" cmp "$TMP/z.maf" <(gzip -dc "$TMP/z.maf.gz")
    "$BIN/hal" maf "$TMP/r7.hdf5" "$TMP/c.maf" --uncompressed --chunk 777 2>/dev/null
    python3 "$TMP/mafcols.py" "$TMP/z.maf" | LC_ALL=C sort >"$TMP/z.cols"
    python3 "$TMP/mafcols.py" "$TMP/c.maf" | LC_ALL=C sort >"$TMP/c.cols"
    check "a small chunk size changes blocks only, not columns" cmp "$TMP/z.cols" "$TMP/c.cols"
    # a reference two levels below the root, whose chunks can be wholly parentless: the
    # walk must still reach every genome below (the total of aligned bases is the same
    # for any chunk size)
    for deep in $("$BIN/hal" stats "$TMP/r7.hdf5" --genomes); do
        p=$("$BIN/hal" stats "$TMP/r7.hdf5" --parent "$deep")
        [ -n "$p" ] && [ -n "$("$BIN/hal" stats "$TMP/r7.hdf5" --parent "$p")" ] && break
    done
    total() { "$BIN/hal" maf "$TMP/r7.hdf5" stdout --refGenome "$deep" --joinGap 0 --noDna "$@" 2>/dev/null | awk '/^s/ {t+=$4} END {print t}'; }
    check "reference $deep, chunks of 97 bases: the same aligned bases as one chunk" test "$(total)" = "$(total --chunk 97)"
    absbin=$(cd "$BIN" && pwd)
    check "out.maf - is stdout" bash -c "cd '$TMP' && '$absbin/hal' maf '$TMP/r7.hdf5' - --refGenome '$deep' --joinGap 0 --noDna >'$TMP/dash.maf' 2>/dev/null &&
        ! test -e '$TMP/-' && cmp '$TMP/dash.maf' <('$absbin/hal' maf '$TMP/r7.hdf5' stdout --refGenome '$deep' --joinGap 0 --noDna 2>/dev/null)"

    # insertion columns (--joinGap, on by default): valid MAF; no inserted base also in
    # a reference column or twice in one column; every pair of bases sharing an
    # insertion column aligned in HAL (a pair of hal2maf --global)
    cat >"$TMP/check.py" <<'PYEOF'
"""Checks for hal maf output with insertion columns.

check.py validate f.maf     MAF validity and the insertion invariants; prints counts
check.py inspairs f.maf     aligned pairs within columns that hold no reference base
check.py allpairs f.maf     aligned pairs within every column (for hal2maf --global)

A base is name:fwdpos; a pair is "a b rel" with a < b and rel + (same strand) or -.
The anchor (reference) is the first row of each block.
"""
import sys


def blocks(path):
    rows = []
    for line in open(path):
        if line.startswith("a"):
            if rows:
                yield rows
            rows = []
        elif line.startswith("s"):
            t = line.split()
            rows.append((t[1], int(t[2]), int(t[3]), t[4], int(t[5]), t[6]))
    if rows:
        yield rows


def fwd(strand, src, p):
    return p if strand == "+" else src - 1 - p


def columns(rows):
    """For each column, the list of (name, fwdpos, strand) of rows with a base there."""
    ncol = len(rows[0][5])
    cols = [[] for _ in range(ncol)]
    for name, start, size, strand, src, text in rows:
        p = start
        for i, c in enumerate(text):
            if c != "-":
                cols[i].append((name, fwd(strand, src, p), strand))
                p += 1
    return cols


def pairs(col):
    for i in range(len(col)):
        for j in range(i + 1, len(col)):
            a, b = col[i], col[j]
            if (a[0], a[1]) > (b[0], b[1]):
                a, b = b, a
            print(f"{a[0]}:{a[1]}\t{b[0]}:{b[1]}\t{'+' if a[2] == b[2] else '-'}")


mode, path = sys.argv[1], sys.argv[2]
if mode == "validate":
    bad = 0
    nblocks = inscols = insbases = refcols = 0
    inRef, inIns = set(), set()
    insDup = 0
    for rows in blocks(path):
        nblocks += 1
        ncol = len(rows[0][5])
        for name, start, size, strand, src, text in rows:
            if len(text) != ncol:
                bad += 1; print("text length differs", name, start, file=sys.stderr)
            if size != len(text) - text.count("-"):
                bad += 1; print("size != bases", name, start, size, file=sys.stderr)
            if start < 0 or start + size > src:
                bad += 1; print("outside sequence", name, start, size, src, file=sys.stderr)
        anc = rows[0][5]
        for i, col in enumerate(columns(rows)):
            if anc[i] != "-":
                refcols += 1
                for b in col[1:]:
                    inRef.add((b[0], b[1]))
            else:
                inscols += 1
                ks = [(b[0], b[1]) for b in col]
                insbases += len(ks)
                insDup += len(ks) - len(set(ks))       # twice in one column: wrong
                inIns.update(ks)
                if not col:
                    bad += 1; print("empty column", file=sys.stderr)
    both = inRef & inIns
    print(f"blocks {nblocks}, reference columns {refcols}, insertion columns {inscols}, inserted bases {insbases}")
    print(f"inserted bases also in a reference column: {len(both)}; inserted twice in one column: {insDup}; format errors: {bad}")
    sys.exit(1 if (both or insDup or bad) else 0)
elif mode in ("inspairs", "allpairs"):
    for rows in blocks(path):
        anc = rows[0][5]
        for i, col in enumerate(columns(rows)):
            if mode == "allpairs" or anc[i] == "-":
                pairs(col)
PYEOF
    # short segments, so that there are insertions short enough to join
    H="$TMP/short.hal"; A="$TMP/short"
    "$BIN/halRandGen" --testRand --seed 11 --minSegmentLength 5 --maxSegmentLength 40 --minSegments 200 \
        --maxSegments 400 "$H" >/dev/null 2>&1
    "$BIN/hal" convert "$H" "$A" --check 2000 --directory >/dev/null 2>&1
    leaf=$("$BIN/halStats" "$H" | awk -F', ' 'NR>2 && $2==0 {print $1; exit}')
    "$BIN/hal" maf "$A" "$TMP/j.maf" --refGenome "$leaf" --uncompressed 2>/dev/null
    check "joined output: valid MAF, inserted bases in no reference column, none twice in a column" \
        python3 "$TMP/check.py" validate "$TMP/j.maf"
    "$BIN/hal2maf" "$H" "$TMP/g.maf" --global 2>/dev/null
    python3 "$TMP/check.py" allpairs "$TMP/g.maf" | LC_ALL=C sort -u >"$TMP/g.pairs"
    python3 "$TMP/check.py" inspairs "$TMP/j.maf" | LC_ALL=C sort -u >"$TMP/j.pairs"
    check "insertion columns: $(wc -l <"$TMP/j.pairs") aligned pairs, all of them in hal2maf --global" \
        test "$(wc -l <"$TMP/j.pairs")" -gt 100 -a "$(LC_ALL=C comm -23 "$TMP/j.pairs" "$TMP/g.pairs" | wc -l)" -eq 0
    "$BIN/hal" maf "$A" "$TMP/j0.maf" --refGenome "$leaf" --uncompressed --joinGap 0 2>/dev/null
    python3 "$TMP/mafcols.py" "$TMP/j.maf" | LC_ALL=C sort >"$TMP/j.cols"
    python3 "$TMP/mafcols.py" "$TMP/j0.maf" | LC_ALL=C sort >"$TMP/j0.cols"
    check "joining leaves every reference column as it was" cmp "$TMP/j.cols" "$TMP/j0.cols"

    # threads, TAF, row selection -- on the short-segment alignment, which has joins
    same=0
    for ext in maf maf.gz taf taf.gz; do
        "$BIN/hal" maf "$A" "$TMP/t1.$ext" --refGenome "$leaf" --chunk 3000 2>/dev/null
        "$BIN/hal" maf "$A" "$TMP/t3.$ext" --refGenome "$leaf" --chunk 3000 --threads 3 2>/dev/null
        cmp -s "$TMP/t1.$ext" "$TMP/t3.$ext" && [ -s "$TMP/t1.$ext" ] && same=$((same + 1))
    done
    check "--threads 3: the same bytes as 1 thread, for .maf, .maf.gz, .taf and .taf.gz" test $same -eq 4
    check "the name picks the format: .maf.gz is BGZF MAF, .taf.gz BGZF TAF" \
        sh -c "gzip -dc '$TMP/t1.maf.gz' | cmp -s - '$TMP/t1.maf' && gzip -dc '$TMP/t1.taf.gz' | cmp -s - '$TMP/t1.taf' && head -1 '$TMP/t1.taf' | grep -q '^#taf'"
    # TAF read back, as taffy reads it: each ';' line starts a block whose rows are the
    # last block's, each moved past its bases, then changed by the operations in order
    cat >"$TMP/taf2maf.py" <<'PYEOF'
import sys
rle, rows, block = False, [], None
out = sys.stdout
def flush():
    if block is None: return
    out.write("a\n")
    for r, t in zip(rows, block):
        size = len(t) - t.count("-")
        out.write("s\t%s\t%d\t%d\t%s\t%d\t%s\n" % (r[0], r[1], size, r[2], r[3], t))
    out.write("\n")
for n, line in enumerate(open(sys.argv[1])):
    if n == 0:
        rle = "run_length_encode_bases:1" in line.split(); continue
    if line.startswith("#"): continue
    tok = line.split()
    k = tok.index(";") if ";" in tok else len(tok)
    bases = tok[:k]
    col = "".join(bases[i] * int(bases[i + 1]) for i in range(0, len(bases), 2)) if rle else bases[0]
    if k < len(tok):
        flush()
        if block is not None:
            for r, t in zip(rows, block): r[1] += len(t) - t.count("-")
        ops, i = tok[k + 1:], 0
        while i < len(ops):
            o, j = ops[i], int(ops[i + 1])
            if o == "d": del rows[j]; i += 2
            elif o in "is":
                r = [ops[i + 2], int(ops[i + 3]), ops[i + 4], int(ops[i + 5])]
                if o == "i": rows.insert(j, r)
                else: rows[j] = r
                i += 6
            elif o == "g": rows[j][1] += int(ops[i + 2]); i += 3
            else: sys.exit("unknown operation " + o)
        block = ["" for _ in rows]
    if len(col) != len(rows): sys.exit("line %d: %d bases for %d rows" % (n + 1, len(col), len(rows)))
    block = [t + c for t, c in zip(block, col)]
flush()
PYEOF
    "$BIN/hal" maf "$A" "$TMP/tp.taf" --refGenome "$leaf" --chunk 3000 --noRunLength 2>/dev/null
    check "TAF (run-length encoded and not) read back gives the MAF's blocks exactly" \
        sh -c "grep -v -e '^#' -e '^\$' '$TMP/t1.maf' >'$TMP/t1.body' && python3 '$TMP/taf2maf.py' '$TMP/t1.taf' | grep -v '^\$' | cmp -s - '$TMP/t1.body' && python3 '$TMP/taf2maf.py' '$TMP/tp.taf' | grep -v '^\$' | cmp -s - '$TMP/t1.body'"
    if command -v taffy >/dev/null; then
        check "taffy view -m gives the MAF back" sh -c "taffy view -m -i '$TMP/t1.taf' | grep -v -e '^#' -e '^\$' | cmp -s - '$TMP/t1.body'"
    fi
    genomes=($("$BIN/halStats" --genomes "$H"))
    other=${genomes[1]}; [ "$other" = "$leaf" ] && other=${genomes[2]}
    "$BIN/hal" maf "$A" "$TMP/x.maf" --refGenome "$leaf" --excludeGenomes "$other" --joinGap 0 2>/dev/null
    python3 "$TMP/mafcols.py" "$TMP/x.maf" | LC_ALL=C sort >"$TMP/x.cols"
    check "--excludeGenomes $other: the default columns without $other's rows" \
        cmp "$TMP/x.cols" <(awk -F'\t' -v g="$other." 'index($3, g) != 1' "$TMP/j0.cols")
    # a reference with other copies of its bases in the output
    for dup in "${genomes[@]}"; do
        "$BIN/hal" maf "$A" "$TMP/d.maf" --refGenome "$dup" --joinGap 0 2>/dev/null
        python3 "$TMP/mafcols.py" "$TMP/d.maf" | LC_ALL=C sort >"$TMP/d.cols"
        [ "$(awk -F'\t' -v g="$dup." 'index($3, g) == 1' "$TMP/d.cols" | wc -l)" -gt 0 ] && break
    done
    "$BIN/hal" maf "$A" "$TMP/s.maf" --refGenome "$dup" --refSingleCopy --joinGap 0 2>/dev/null
    python3 "$TMP/mafcols.py" "$TMP/s.maf" | LC_ALL=C sort >"$TMP/s.cols"
    check "--refSingleCopy ($dup): the default columns without $(awk -F'\t' -v g="$dup." 'index($3, g) == 1' "$TMP/d.cols" | wc -l) bases of $dup's other rows" \
        sh -c "test \$(awk -F'\t' -v g='$dup.' 'index(\$3, g) == 1' '$TMP/d.cols' | wc -l) -gt 0 && awk -F'\t' -v g='$dup.' 'index(\$3, g) != 1' '$TMP/d.cols' | cmp -s - '$TMP/s.cols'"

    # --global: hal2maf --global's columns -- every column with a leaf base, the same
    # bases in it -- and every leaf base once; hal2maf --global --noAncestors's leaf
    # columns are --universal --leafInsertions's (hal maf --global --noAncestors is refused)
    cat >"$TMP/gcols.py" <<'PYEOF'
import sys, collections, gzip
# Columns of a MAF as sets of (sequence, forward position), counted, restricted to those
# with a base of a leaf; and each genome's bases.  usage: gcols.py a.maf b.maf leaf,leaf,...
def load(path, leaves):
    cols, bases = collections.Counter(), collections.Counter()
    op = gzip.open if path.endswith(".gz") else open
    block = []
    def flush():
        if not block: return
        n = len(block[0][4])
        pos = [r[1] for r in block]
        cells = [[] for _ in range(n)]
        for k, (name, start, strand, size, text) in enumerate(block):
            p = start
            for i, ch in enumerate(text):
                if ch == "-": continue
                cells[i].append((name, p if strand == "+" else size - 1 - p))
                p += 1
            bases[name.split(".")[0]] += p - start
        for c in cells:
            if LEAFONLY: c = [x for x in c if x[0].split(".")[0] in leaves]
            if any(nm.split(".")[0] in leaves for nm, _ in c): cols[frozenset(c)] += 1
        block.clear()
    for line in op(path, "rt"):
        if line.startswith("a"): flush()
        elif line.startswith("s"):
            f = line.split()
            if f[1].startswith("_axis."): continue
            block.append((f[1], int(f[2]), f[4], int(f[5]), f[6]))
    flush()
    return cols, bases
leaves = set(sys.argv[3].split(","))
LEAFONLY = len(sys.argv) > 4
a, b = load(sys.argv[1], leaves), load(sys.argv[2], leaves)
leafBases = lambda x: {g: n for g, n in x[1].items() if g in leaves}
print("same" if a[0] == b[0] and leafBases(a) == leafBases(b) else
      "DIFFERENT (%d / %d columns, %d in common)" % (sum(a[0].values()), sum(b[0].values()), sum((a[0] & b[0]).values())))
PYEOF
    gl=$("$BIN/hal" stats "$A" | sed -n '/^GenomeName/,$p' | awk -F', ' 'NR > 1 && $2 == 0 {print $1}' | paste -sd, -)
    "$BIN/hal2maf" "$H" "$TMP/g.hal.maf" --global 2>/dev/null
    "$BIN/hal" maf "$A" "$TMP/g.maf" --global 2>/dev/null
    check "--global: hal2maf --global's columns with a leaf base, and its leaf bases" \
        sh -c "test \"\$(python3 '$TMP/gcols.py' '$TMP/g.hal.maf' '$TMP/g.maf' '$gl')\" = same"
    "$BIN/hal2maf" "$H" "$TMP/g.hal.maf" --global --noAncestors 2>/dev/null
    "$BIN/hal" maf "$A" "$TMP/g.maf" --universal --leafInsertions 2>/dev/null
    check "--universal --leafInsertions: hal2maf --global --noAncestors's columns of leaf bases" \
        sh -c "test \"\$(python3 '$TMP/gcols.py' '$TMP/g.hal.maf' '$TMP/g.maf' '$gl' leafonly)\" = same"
    refuses "--global --noAncestors is refused" "$BIN/hal" maf "$A" "$TMP/g.maf" --global --noAncestors
    # --minBlockLen: off at 0 (the default); on, more cuts, the same columns (this
    # alignment's blocks are a few columns wide, so a small width cuts)
    "$BIN/hal" maf "$A" "$TMP/m0.maf" --refGenome "$leaf" 2>/dev/null
    "$BIN/hal" maf "$A" "$TMP/mz.maf" --refGenome "$leaf" --minBlockLen 0 2>/dev/null
    "$BIN/hal" maf "$A" "$TMP/m3.maf" --refGenome "$leaf" --minBlockLen 3 --threads 3 2>/dev/null
    check "--minBlockLen 0 is the default; 3 cuts more blocks of the same columns" \
        sh -c "cmp -s '$TMP/m0.maf' '$TMP/mz.maf' && test \$(grep -c '^a' '$TMP/m3.maf') -gt \$(grep -c '^a' '$TMP/m0.maf') && test \"\$(python3 '$TMP/gcols.py' '$TMP/m0.maf' '$TMP/m3.maf' '$gl')\" = same"
fi

echo "hal maf --universal:"
# the universal checker: reads a universal MAF on its own and checks every base is in
# one row at most, row 0 is + and is the backbone's (or an extra sequence), and each
# genome holds exactly the bases due: the backbone all; an ancestor its top intervals
# (all with --allAncestorRows); a leaf all but its top intervals (all with
# --leafInsertions).  Top intervals: the gaps between the runs of hal stats --runs.
#   unicheck.py check MAF GENOMES.tsv MODE      GENOMES.tsv: genome, kind, sizes file, runs file
#   unicheck.py tops SIZES RUNS                 the top intervals as BED
#   unicheck.py cols MAF...                     every column, as its sorted bases
cat >"$TMP/unicheck.py" <<'PYEOF'
import sys, collections
def intervals(sizes, runs):
    L = {}
    for l in open(sizes):
        n, v = l.split()[:2]; L[n] = int(v)
    cov = collections.defaultdict(list)
    for l in open(runs):
        f = l.split("\t")
        if len(f) >= 3: cov[f[0]].append((int(f[1]), int(f[2])))
    tops = {}
    for n, ln in L.items():
        p, g = 0, []
        for a, b in sorted(cov[n]):
            if a > p: g.append((p, a))
            p = max(p, b)
        if p < ln: g.append((p, ln))
        tops[n] = g
    return L, tops
def rows(path):
    """(block number, row number, name, fwd positions) of every row"""
    blk, k, n = -1, 0, 0
    for line in open(path):
        if line.startswith("a"): blk += 1; k = 0
        elif line.startswith("s"):
            _, name, start, size, strand, slen, text = line.split()
            start, size, slen = int(start), int(size), int(slen)
            pos, out = start, []
            for c in text:
                if c == "-": out.append(None); continue
                out.append(pos if strand == "+" else slen - 1 - pos); pos += 1
            if pos - start != size: sys.exit("%s: size %d but %d bases" % (name, size, pos - start))
            yield blk, k, name, strand, out
            k += 1
if sys.argv[1] == "tops":
    L, tops = intervals(sys.argv[2], sys.argv[3])
    for n in L:
        for a, b in tops[n]: print("%s\t%d\t%d" % (n, a, b))
elif sys.argv[1] == "cols":
    cols = collections.defaultdict(set)
    for path in sys.argv[2:]:
        for blk, k, name, strand, out in rows(path):
            for i, p in enumerate(out):
                if p is not None: cols[(path, blk, i)].add((name, p))
    for c in sorted(tuple(sorted(v)) for v in cols.values()): print(c)
else:
    maf, genomes, mode = sys.argv[2], sys.argv[3], sys.argv[4].split(",")
    kind, want, byname = {}, {}, {}
    backbone = None
    for l in open(genomes):
        g, k, sizes, runs = l.split()
        kind[g] = k
        L, tops = intervals(sizes, runs)
        for n in L: byname[g + "." + n] = (g, n, L[n])
        if k == "backbone": backbone = g
        allb = {n: [(0, L[n])] for n in L}
        if k == "backbone" or (k == "leaf" and "leaves" in mode) or (k == "anc" and "allanc" in mode): want[g] = allb
        elif k == "anc": want[g] = tops
        elif k == "excluded": want[g] = {n: [] for n in L}
        else:
            w = {}
            for n in L:
                p, g2 = 0, []
                for a, b in tops[n]:
                    if a > p: g2.append((p, a))
                    p = b
                if p < L[n]: g2.append((p, L[n]))
                w[n] = g2
            want[g] = w
    seen = collections.defaultdict(set)
    bad = []
    for blk, k, name, strand, out in rows(maf):
        g, n, ln = byname[name]
        if k == 0 and (strand != "+" or (g != backbone and kind[g] == "leaf" and "leaves" not in mode)):
            bad.append("block %d: row 0 %s %s" % (blk, name, strand))
        for p in out:
            if p is None: continue
            if (n, p) in seen[g]: bad.append("%s %d twice" % (name, p))
            seen[g].add((n, p))
    for g, w in want.items():
        exp = set((n, p) for n, iv in w.items() for a, b in iv for p in range(a, b))
        if exp != seen[g]:
            bad.append("%s: %d bases, %d due (%d missing, %d extra)" % (g, len(seen[g]), len(exp), len(exp - seen[g]), len(seen[g] - exp)))
    if bad: sys.exit("\n".join(bad[:5]))
PYEOF
"$BIN/halRandGen" --testRand --seed 11 --minSegmentLength 5 --maxSegmentLength 40 --minSegments 1000 --maxSegments 2000 \
    --maxBranchLength 3 "$TMP/u11.hal" >/dev/null 2>&1
"$BIN/hal" convert "$TMP/u11.hal" "$TMP/u11" --directory >/dev/null 2>&1
for A in "$TMP/r7.hdf5" "$TMP/u11"; do
    a=$(basename "$A")
    root=$("$BIN/hal" stats "$A" --root)
    : >"$TMP/$a.genomes"
    for g in $("$BIN/hal" stats "$A" --genomes); do
        "$BIN/hal" stats "$A" --chromSizes "$g" >"$TMP/$a.$g.sizes"
        "$BIN/hal" stats "$A" --runs "$g" >"$TMP/$a.$g.runs"
        k=anc; [ -z "$("$BIN/hal" stats "$A" --children "$g")" ] && k=leaf; [ "$g" = "$root" ] && k=backbone
        echo "$g $k $TMP/$a.$g.sizes $TMP/$a.$g.runs" >>"$TMP/$a.genomes"
    done
    # (--noDupes changes which bases are tops -- the copy rule's -- so it is checked
    # where every genome is due all its bases)
    for mode in "" --leafInsertions --allAncestorRows "--leafInsertions --allAncestorRows" "--leafInsertions --allAncestorRows --noDupes"; do
        m=$(echo "$mode" | sed 's/--leafInsertions/leaves/; s/--allAncestorRows/allanc/; s/--noDupes/nodupes/; s/ /,/g')
        "$BIN/hal" maf "$A" "$TMP/u.maf" --universal $mode --noDna --chunk 97 --threads 3 2>"$TMP/u.err"
        check "$a ${mode:-default}: every base due in one row, no other, row 0 the backbone's on +" \
            sh -c "grep -q 'every base once: checked' '$TMP/u.err' && python3 '$TMP/unicheck.py' check '$TMP/u.maf' '$TMP/$a.genomes' '$m'"
    done
    # the columns are the reference columns of the root's bases and of each ancestor's
    # top intervals, with that ancestor as the reference: hal maf's own, independently
    "$BIN/hal" maf "$A" "$TMP/u.maf" --universal --allAncestorRows --noDna 2>/dev/null
    refs=("$TMP/o.$root.maf")
    "$BIN/hal" maf "$A" "$TMP/o.$root.maf" --joinGap 0 --noDna 2>/dev/null
    while read -r g k sizes runs; do
        [ "$k" = anc ] || continue
        python3 "$TMP/unicheck.py" tops "$sizes" "$runs" >"$TMP/o.$g.bed"
        [ -s "$TMP/o.$g.bed" ] || continue
        "$BIN/hal" maf "$A" "$TMP/o.$g.maf" --refGenome "$g" --rootGenome "$g" --refTargets "$TMP/o.$g.bed" --joinGap 0 --noDna 2>/dev/null
        refs+=("$TMP/o.$g.maf")
    done <"$TMP/$a.genomes"
    check "$a: the columns are the reference columns of the root and of each ancestor's top intervals (${#refs[@]} exports)" \
        cmp <(python3 "$TMP/unicheck.py" cols "$TMP/u.maf") <(python3 "$TMP/unicheck.py" cols "${refs[@]}")
done
A="$TMP/u11"
for ext in maf maf.gz taf taf.gz; do
    "$BIN/hal" maf "$A" "$TMP/u1.$ext" --universal --leafInsertions --chunk 500 --universalBed "$TMP/u1.$ext.bed" 2>/dev/null
    "$BIN/hal" maf "$A" "$TMP/u3.$ext" --universal --leafInsertions --chunk 500 --threads 3 --universalBed "$TMP/u3.$ext.bed" 2>/dev/null
done
check "--threads 3: the same bytes as 1 thread (.maf, .maf.gz, .taf, .taf.gz, --universalBed)" \
    sh -c "for e in maf maf.gz taf taf.gz; do cmp -s '$TMP/u1.'\$e '$TMP/u3.'\$e && cmp -s '$TMP/u1.'\$e.bed '$TMP/u3.'\$e.bed && [ -s '$TMP/u1.'\$e ] || exit 1; done"
HAL3_SORT_BUCKET_MIN=1 "$BIN/hal" maf "$A" "$TMP/ub.maf" --universal --leafInsertions --chunk 500 --threads 3 --universalBed "$TMP/ub.maf.bed" 2>/dev/null
check "--threads 3, every genome's placements sorted in buckets (HAL3_SORT_BUCKET_MIN=1): the same bytes as 1 thread" \
    sh -c "cmp -s '$TMP/u1.maf' '$TMP/ub.maf' && cmp -s '$TMP/u1.maf.bed' '$TMP/ub.maf.bed'"
"$BIN/hal" maf "$A" "$TMP/u97.maf" --universal --leafInsertions --chunk 97 --universalBed "$TMP/u97.bed" 2>/dev/null
check "--chunk 97: the same columns, in the same order (the axis), as --chunk 500" \
    bash -c "cmp -s '$TMP/u97.bed' '$TMP/u1.maf.bed' && cmp -s <(python3 '$TMP/unicheck.py' cols '$TMP/u97.maf') <(python3 '$TMP/unicheck.py' cols '$TMP/u1.maf')"
check "headers: the universal tags and the tree" \
    sh -c "head -2 '$TMP/u1.maf' | grep -q '^##maf .*universal=flank1 leafInsertions=1 ancestorRows=own noDupes=0 chunk=500' && head -2 '$TMP/u1.maf' | grep -q '^# hal (' && head -2 '$TMP/u1.taf' | grep -q '^#taf .*universal:flank1' && head -2 '$TMP/u1.taf' | grep -q '^# hal ('"
check "TAF read back gives the MAF's blocks exactly" \
    sh -c "grep -v -e '^#' -e '^\$' '$TMP/u1.maf' >'$TMP/u1.body' && python3 '$TMP/taf2maf.py' '$TMP/u1.taf' | grep -v '^\$' | cmp -s - '$TMP/u1.body'"
if command -v taffy >/dev/null; then
    check "taffy view -m gives the MAF back" sh -c "taffy view -m -i '$TMP/u1.taf' | grep -v -e '^#' -e '^\$' | cmp -s - '$TMP/u1.body'"
fi
seq1=$("$BIN/hal" stats "$A" --sequences "$("$BIN/hal" stats "$A" --root)" | cut -d, -f2)
"$BIN/hal" maf "$A" "$TMP/us.maf" --universal --leafInsertions --chunk 500 --refSequence "$seq1" 2>/dev/null
check "--refSequence $seq1: its section of the whole export" \
    sh -c "awk -v s='$("$BIN/hal" stats "$A" --root).$seq1' '/^a/ {b = \$0 \"\\n\"; f = 1; next} /^s/ {if (f) k = \$2 == s; f = 0; b = b \$0 \"\\n\"; next} /^\$/ {if (k && b != \"\") printf \"%s\", b; b = \"\"; k = 0}' '$TMP/u1.maf' >'$TMP/us.a' && grep -v -e '^#' -e '^\$' '$TMP/us.maf' | cmp -s - '$TMP/us.a' && test -s '$TMP/us.a'"
anc=$(awk '$2 == "anc" {print $1; exit}' "$TMP/u11.genomes")
refuses "--universal with --joinGap 5" "$BIN/hal" maf "$A" "$TMP/x.maf" --universal --joinGap 5
refuses "--universal with --refGenome $anc (not the root)" "$BIN/hal" maf "$A" "$TMP/x.maf" --universal --refGenome "$anc"
refuses "--universal with --targetGenomes" "$BIN/hal" maf "$A" "$TMP/x.maf" --universal --targetGenomes "$anc"
refuses "--universal excluding an ancestor" "$BIN/hal" maf "$A" "$TMP/x.maf" --universal --excludeGenomes "$anc"

echo "hal maf --universal --axisRow, and hal wig:"
# axis.py sizes MAF          each axis sequence's columns, from its rows (as --axisSizes)
# axis.py same WHOLE PART    PART's columns are WHOLE's at the same axis coordinates
# axis.py wig MAF            a wig on the axis whose score is each column's own coordinate
# axis.py due MAF GENOME     what hal wig owes GENOME for that wig: sequence, position, score
# axis.py got WIG            a wig as sequence, position, score
cat >"$TMP/axis.py" <<'PYEOF'
import sys
def blocks(path):
    rows = []
    for line in open(path):
        if line.startswith('a'):
            if rows: yield rows
            rows = []
        elif line.startswith('s'):
            f = line.split()
            rows.append((f[1], int(f[2]), int(f[3]), f[4], int(f[5]), f[6]))
    if rows: yield rows
def columns(path):
    m = {}
    for rows in blocks(path):
        ax = rows[0]
        assert ax[0].startswith('_axis.') and ax[3] == '+' and ax[5] == 'N' * len(ax[5]), ax[0]
        for k in range(len(ax[5])):
            m[(ax[0], ax[1] + k)] = tuple(sorted((r[0], r[1] + len(r[5][:k].replace('-', '')), r[3])
                                                 for r in rows[1:] if r[5][k] != '-'))
    return m
cmd = sys.argv[1]
if cmd == 'sizes':
    n = {}
    for rows in blocks(sys.argv[2]):
        n[rows[0][0]] = rows[0][4]
    for k in sorted(n): print('%s\t%d' % (k, n[k]))
elif cmd == 'same':
    w, p = columns(sys.argv[2]), columns(sys.argv[3])
    print('ok' if p and all(w.get(k) == v for k, v in p.items()) else 'DIFFERENT')
elif cmd == 'wig':
    for rows in blocks(sys.argv[2]):
        ax = rows[0]
        print('fixedStep chrom=%s start=%d step=1' % (ax[0], ax[1] + 1))
        for k in range(len(ax[5])): print(ax[1] + k)
elif cmd == 'due':
    g = sys.argv[3] + '.'
    for rows in blocks(sys.argv[2]):
        ax = rows[0]
        for name, start, size, strand, srcsize, text in rows[1:]:
            if not name.startswith(g): continue
            pos = start
            for k, ch in enumerate(text):
                if ch == '-': continue
                fwd = pos if strand == '+' else srcsize - 1 - pos
                print('%s\t%d\t%d' % (name[len(g):], fwd, ax[1] + k))
                pos += 1
elif cmd == 'got':
    chrom = pos = None
    for line in open(sys.argv[2]):
        if line.startswith('fixedStep'):
            f = dict(kv.split('=') for kv in line.split()[1:])
            chrom, pos = f['chrom'], int(f['start']) - 1
        elif line.strip():
            print('%s\t%d\t%s' % (chrom, pos, line.strip()))
            pos += 1
PYEOF
root=$("$BIN/hal" stats "$A" --root)
len1=$(awk -v s="$seq1" '$1 == s {print $2}' "$TMP/u11.$root.sizes")
for mode in "" --noDupes --leafInsertions; do
    "$BIN/hal" maf "$A" "$TMP/ax.maf" --universal $mode --chunk 97 --threads 3 --axisRow --axisSizes "$TMP/ax.sizes" 2>"$TMP/ax.err"
    check "${mode:-default}: row 0 the axis, every base once, --axisSizes its sequences' columns (all of them)" \
        bash -c "grep -q 'every base once: checked' '$TMP/ax.err' && python3 '$TMP/axis.py' sizes '$TMP/ax.maf' | cmp -s - <(sort '$TMP/ax.sizes') && test \$(awk '{t += \$2} END {print t}' '$TMP/ax.sizes') = \$(sed -n 's/.*universal: \([0-9]*\) columns.*/\1/p' '$TMP/ax.err')"
    "$BIN/hal" maf "$A" "$TMP/axw.maf" --universal $mode --chunk 97 --axisRow --refSequence "$seq1" --start $((len1 / 3)) --length $((len1 / 3)) 2>/dev/null
    check "${mode:-default}: a window of $seq1 has the whole export's columns at the same axis coordinates" \
        sh -c "test \"\$(python3 '$TMP/axis.py' same '$TMP/ax.maf' '$TMP/axw.maf')\" = ok"
    python3 "$TMP/axis.py" wig "$TMP/ax.maf" >"$TMP/ax.wig"
    bad=
    while read -r g k sizes runs; do
        [ "$k" = leaf ] || continue
        "$BIN/hal" wig "$A" "$TMP/ax.wig" "$g" "$TMP/hw.$g.wig" $mode --decimals 0 2>/dev/null || { bad="$bad $g(failed)"; continue; }
        cmp -s <(python3 "$TMP/axis.py" due "$TMP/ax.maf" "$g" | LC_ALL=C sort) <(python3 "$TMP/axis.py" got "$TMP/hw.$g.wig" | LC_ALL=C sort) ||
            bad="$bad $g"
    done <"$TMP/u11.genomes"
    check "${mode:-default}: hal wig gives each leaf base its column's score, and no other base one" test -z "$bad"
    # the wig in three pieces along the axis (as phyloU's windows), one gzipped
    n=$(grep -c '^fixedStep' "$TMP/ax.wig")
    rm -f "$TMP"/axp.*
    awk -v n="$n" -v d="$TMP" '/^fixedStep/ {k++} {print > (d "/axp." int(3 * (k - 1) / n) ".wig")}' "$TMP/ax.wig"
    gzip -f "$TMP/axp.1.wig"
    leaves=$(awk '$2 == "leaf" {print $1}' "$TMP/u11.genomes" | paste -sd, -)
    rm -rf "$TMP/hwd"
    "$BIN/hal" wig "$A" "$TMP/axp.2.wig,$TMP/axp.0.wig,$TMP/axp.1.wig.gz" "$leaves" "$TMP/hwd" $mode --decimals 0 --threads 3 \
        --axisSizes "$TMP/hw.sizes" 2>/dev/null
    bad=
    for g in ${leaves//,/ }; do cmp -s "$TMP/hw.$g.wig" "$TMP/hwd/$g.wig" || bad="$bad $g"; done
    check "${mode:-default}: every leaf at once into a directory, from the wig in three pieces (one gzipped) on 3 threads, as one at a time" \
        test -z "$bad" -a -n "$leaves"
    check "${mode:-default}: hal wig --axisSizes is hal maf --axisSizes" cmp -s <(sort "$TMP/hw.sizes") <(sort "$TMP/ax.sizes")
    g=${leaves%%,*}
    check "${mode:-default}: hal wig refuses two wigs that score the same columns" \
        sh -c "! '$BIN/hal' wig '$A' '$TMP/ax.wig,$TMP/axp.0.wig' '$g' '$TMP/x.out' $mode 2>'$TMP/x.err' && grep -q 'its own stretch' '$TMP/x.err'"
done
# (the last mode's wig, --leafInsertions)
gzip -c "$TMP/ax.wig" >"$TMP/x.gz"
head -c $(($(wc -c <"$TMP/x.gz") / 2)) "$TMP/x.gz" >"$TMP/x.wig.gz"
check "hal wig refuses a gzipped wig cut short" \
    sh -c "! '$BIN/hal' wig '$A' '$TMP/x.wig.gz' '$g' '$TMP/x.out' --leafInsertions 2>'$TMP/x.err' && grep -q 'cannot read' '$TMP/x.err'"
{ cat "$TMP/ax.wig"; sed 's/^[0-9].*/nan/' "$TMP/ax.wig"; } >"$TMP/x.wig"
rm -f "$TMP/x.out"
check "hal wig: a later nan takes a column's score away (the last value given wins)" \
    sh -c "'$BIN/hal' wig '$A' '$TMP/x.wig' '$g' '$TMP/x.out' --leafInsertions 2>/dev/null && test -f '$TMP/x.out' && ! grep -qv '^fixedStep' '$TMP/x.out'"
# each column's score as a plain decimal of up to 15 digits (hal wig's own parser) and in exponent form (strtod)
awk -v f="$TMP/fast.wig" -v e="$TMP/slow.wig" '/^fixedStep/ {print > f; print > e; next}
    {c = $1; m = (c * 2654435761) % 999999999999937; k = c % 16; s = c % 3 == 0 ? "-" : c % 3 == 1 ? "+" : ""
     d = sprintf("%.0f", m); while (length(d) <= k) d = "0" d
     print s substr(d, 1, length(d) - k) (k ? "." substr(d, length(d) - k + 1) : "") > f
     print s sprintf("%.0f", m) "e-" k > e}' "$TMP/ax.wig"
rm -rf "$TMP/hwf" "$TMP/hws"
"$BIN/hal" wig "$A" "$TMP/fast.wig" "$leaves" "$TMP/hwf" --leafInsertions --decimals 9 --threads 2 2>/dev/null
"$BIN/hal" wig "$A" "$TMP/slow.wig" "$leaves" "$TMP/hws" --leafInsertions --decimals 9 --threads 2 2>/dev/null
check "hal wig reads plain decimals as strtod reads the same numbers in exponent form" \
    sh -c "diff -r '$TMP/hwf' '$TMP/hws' >/dev/null && test \$(cat '$TMP'/hwf/*.wig | grep -vc '^fixedStep') -gt 100"
rm -rf "$TMP/hwz1" "$TMP/hwz3"
"$BIN/hal" wig "$A" "$TMP/fast.wig" "$leaves" "$TMP/hwz1" --leafInsertions --decimals 9 --bgzip 2>/dev/null
"$BIN/hal" wig "$A" "$TMP/fast.wig" "$leaves" "$TMP/hwz3" --leafInsertions --decimals 9 --bgzip --threads 3 2>/dev/null
bad=; for g in ${leaves//,/ }; do cmp -s <(gzip -dc "$TMP/hwz1/$g.wig.gz") "$TMP/hwf/$g.wig" || bad="$bad $g"; done
check "hal wig --bgzip: GENOME.wig.gz, which gzip reads as the plain output" test -z "$bad" -a -n "$leaves"
check "... byte-identical on 1 and 3 threads" diff -r "$TMP/hwz1" "$TMP/hwz3"
g=${leaves%%,*}
"$BIN/hal" wig "$A" "$TMP/fast.wig" "$g" "$TMP/one.wig.gz" --leafInsertions --decimals 9 2>/dev/null
check "... and an output named .gz is the same BGZF, ending in its EOF block" \
    sh -c "cmp -s '$TMP/one.wig.gz' '$TMP/hwz1/$g.wig.gz' && tail -c 28 '$TMP/one.wig.gz' | od -An -tx1 | tr -d ' \n' | grep -qx '1f8b08040000000000ff0600424302001b0003000000000000000000'"
refuses "--axisRow without --universal" "$BIN/hal" maf "$A" "$TMP/x.maf" --axisRow
refuses "hal wig with a sequence not on the axis" sh -c "printf 'fixedStep chrom=_axis.nope start=1 step=1\n1\n' >'$TMP/x.wig' && '$BIN/hal' wig '$A' '$TMP/x.wig' '$anc' '$TMP/x.out'"

echo "hal columns (universal columns as trees of bases):"
# cols.py maf MAF           each column's bases, the axis row left out: name|position|strand|base
# cols.py dump TXT          the same from hal columns
# cols.py tree TXT NEWICK   each column one tree: one top, first; each parent before its child, of the parent genome
# cols.py bed TXT DIR       per genome, DIR/G.bed: each base with a parent; DIR/G.want: that parent
# cols.py lifted DIR G      G's bases lifted to its parent (DIR/G.lifted) land on their parents only
# cols.py nanc TXT GENOMES  the dump with ancestors' bases N (GENOMES: name kind ... lines)
cat >"$TMP/cols.py" <<'PYEOF'
import sys
from collections import defaultdict
def maf_cols(path):
    out, rows = {}, []
    def flush():
        ax = rows[0]
        for k in range(len(ax[5])):
            col = []
            for name, start, size, strand, srclen, text in rows[1:]:
                if text[k] == '-': continue
                p = start + len(text[:k].replace('-', ''))
                col.append((name, p if strand == '+' else srclen - 1 - p, strand, text[k]))
            out[(ax[0], ax[1] + k)] = sorted(col)
    for line in open(path):
        if line.startswith('a'):
            if rows: flush()
            rows = []
        elif line.startswith('s'):
            f = line.split()
            rows.append((f[1], int(f[2]), int(f[3]), f[4], int(f[5]), f[6]))
    if rows: flush()
    return out
def dump(path):
    for line in open(path):
        f = line.rstrip('\n').split('\t')
        yield f[0], int(f[1]), [e.split('|') for e in f[2:]]
def parents(newick):
    parent, kids, i, n = {}, [[]], 0, len(newick)
    while i < n:
        c = newick[i]
        if c == '(':
            kids.append([]); i += 1
        elif c in ',;':
            i += 1
        elif c == ')':
            i += 1; j = i
            while j < n and newick[j] not in ',();:': j += 1
            for k in kids.pop(): parent[k] = newick[i:j]
            kids[-1].append(newick[i:j]); i = j
        elif c == ':':
            j = i + 1
            while j < n and newick[j] not in ',();': j += 1
            i = j
        else:
            j = i
            while j < n and newick[j] not in ',();:': j += 1
            kids[-1].append(newick[i:j]); i = j
    return parent
cmd = sys.argv[1]
if cmd == 'maf':
    for k, v in sorted(maf_cols(sys.argv[2]).items()):
        print('%s\t%d\t%s' % (k[0], k[1], ' '.join('%s|%d|%s|%s' % x for x in v)))
elif cmd == 'dump':
    for ax, pos, es in sorted(dump(sys.argv[2]), key=lambda x: (x[0], x[1])):
        print('%s\t%d\t%s' % (ax, pos, ' '.join('|'.join(e[:4]) for e in sorted(es, key=lambda e: (e[0], int(e[1]), e[2], e[3])))))
elif cmd == 'tree':
    par, bad = parents(sys.argv[3].strip()), []
    for ax, pos, es in dump(sys.argv[2]):
        if [i for i, e in enumerate(es) if e[4] == '-'] != [0]: bad.append('%s %d: not one top, first' % (ax, pos))
        for i, e in enumerate(es[1:], 1):
            p = int(e[4]) if e[4] != '-' else -1
            if not 0 <= p < i or par.get(e[0].split('.')[0]) != es[p][0].split('.')[0]:
                bad.append('%s %d: entry %d (%s) has parent %d' % (ax, pos, i, e[0], p))
    if bad: sys.exit('\n'.join(bad[:5]))
elif cmd == 'bed':
    outs, n = {}, 0
    for ax, pos, es in dump(sys.argv[2]):
        for e in es:
            if e[4] == '-': continue
            g, seq = e[0].split('.', 1)
            pseq = es[int(e[4])][0].split('.', 1)[1]
            if g not in outs: outs[g] = (open('%s/%s.bed' % (sys.argv[3], g), 'w'), open('%s/%s.want' % (sys.argv[3], g), 'w'))
            outs[g][0].write('%s\t%s\t%d\tb%d\n' % (seq, e[1], int(e[1]) + 1, n))
            outs[g][1].write('b%d\t%s\t%s\n' % (n, pseq, es[int(e[4])][1]))
            n += 1
    print(' '.join(sorted(outs)))
elif cmd == 'lifted':
    d, g = sys.argv[2:4]
    got = defaultdict(set)
    for line in open('%s/%s.lifted' % (d, g)):
        f = line.split()
        for p in range(int(f[1]), int(f[2])): got[f[3]].add((f[0], p))
    want = [l.split() for l in open('%s/%s.want' % (d, g))]
    bad = [w for w in want if got[w[0]] != {(w[1], int(w[2]))}]
    if bad or not want: sys.exit('%d of %d bases lifted elsewhere than their parent' % (len(bad), len(want)))
elif cmd == 'parts':   # cut where a base has two copies of a genome below it: parts of 2+ leaves, as SS tuple counts
    par = parents(sys.argv[3].strip())
    kids_, rows_ = {}, []
    for g, p in par.items(): kids_.setdefault(p, []).append(g)
    root_ = [g for g in set(par.values()) if g not in par][0]
    def pre_(g):
        out = [g]
        for c in order_[g]: out += pre_(c)
        return out
    # the tree's own child order, from the newick
    order_, stk, nw = {}, [[]], sys.argv[3].strip()
    i = 0
    while i < len(nw):
        ch = nw[i]
        if ch == '(':
            stk.append([]); i += 1
        elif ch in ',;': i += 1
        elif ch == ')':
            i += 1; j = i
            while j < len(nw) and nw[j] not in ',();:': j += 1
            order_[nw[i:j]] = stk.pop(); stk[-1].append(nw[i:j]); i = j
        elif ch == ':':
            j = i + 1
            while j < len(nw) and nw[j] not in ',();': j += 1
            i = j
        else:
            j = i
            while j < len(nw) and nw[j] not in ',();:': j += 1
            order_[nw[i:j]] = []; stk[-1].append(nw[i:j]); i = j
    lv = [g for g in pre_(stk[0][0]) if not order_[g]]
    row_ = {g: i for i, g in enumerate(lv)}
    tc = defaultdict(int)
    for ax, pos, es in dump(sys.argv[2]):
        gen = [e[0].split('.')[0] for e in es]
        pr = [-1 if e[4] == '-' else int(e[4]) for e in es]
        kc = defaultdict(int)
        for i in range(len(es)):
            if pr[i] >= 0: kc[(pr[i], gen[i])] += 1
        rt = []
        for i in range(len(es)): rt.append(i if pr[i] < 0 or kc[(pr[i], gen[i])] > 1 else rt[pr[i]])
        parts = defaultdict(list)
        for i, e in enumerate(es):
            if gen[i] in row_ and e[3].upper() in 'ACGT': parts[rt[i]].append((row_[gen[i]], e[3].upper()))
        for m in parts.values():
            if len(m) < 2: continue
            t = ['*'] * len(lv)
            for x, b in m: t[x] = b
            tc[''.join(t)] += 1
    for t in sorted(tc): print('%s\t%d' % (t, tc[t]))
elif cmd == 'nanc':
    leaves = set(l.split()[0] for l in open(sys.argv[3]) if l.split()[1] == 'leaf')
    for line in open(sys.argv[2]):
        f = line.rstrip('\n').split('\t')
        for i in range(2, len(f)):
            e = f[i].split('|')
            if e[0].split('.')[0] not in leaves: e[3] = 'N'
            f[i] = '|'.join(e)
        print('\t'.join(f))
PYEOF
A="$TMP/u11"
"$BIN/hal" columns "$A" "$TMP/c1.txt" --chunk 97 2>/dev/null
"$BIN/hal" maf "$A" "$TMP/cm.maf" --universal --allAncestorRows --axisRow --chunk 97 2>/dev/null
check "the columns are hal maf --universal --allAncestorRows's, base for base" \
    bash -c "python3 '$TMP/cols.py' dump '$TMP/c1.txt' >'$TMP/c1.cols' && python3 '$TMP/cols.py' maf '$TMP/cm.maf' | cmp -s - '$TMP/c1.cols' && test -s '$TMP/c1.cols'"
check "each column is one tree: one top, first; each parent before its child, of the parent genome" \
    python3 "$TMP/cols.py" tree "$TMP/c1.txt" "$(sed -n '2s/^# hal //p' "$TMP/cm.maf")"
mkdir -p "$TMP/clift"
bad=
for g in $(python3 "$TMP/cols.py" bed "$TMP/c1.txt" "$TMP/clift"); do
    p=$("$BIN/hal" stats "$A" --parent "$g")
    { "$BIN/hal" liftover "$A" "$g" "$TMP/clift/$g.bed" "$p" "$TMP/clift/$g.lifted" && python3 "$TMP/cols.py" lifted "$TMP/clift" "$g"; } >/dev/null 2>&1 ||
        bad="$bad $g"
done
check "each base's parent is where hal liftover maps the base in its parent genome" test -z "$bad"
"$BIN/hal" columns "$A" "$TMP/c3.txt" --chunk 97 --threads 3 2>/dev/null
check "--threads 3: the same bytes" cmp "$TMP/c1.txt" "$TMP/c3.txt"
# chunks smaller than a placed interval: some start inside one, the walk passing through
# genomes with no base in the chunk
"$BIN/hal" columns "$A" "$TMP/c5.txt" --chunk 5 2>/dev/null
check "--chunk 5 (chunks inside placed intervals): the same columns, one tree each" \
    bash -c "python3 '$TMP/cols.py' dump '$TMP/c5.txt' | cmp -s - '$TMP/c1.cols' && python3 '$TMP/cols.py' tree '$TMP/c5.txt' \"\$(sed -n '2s/^# hal //p' '$TMP/cm.maf')\""
"$BIN/hal" columns "$A" "$TMP/cw.txt" --chunk 97 --refSequence "$seq1" --start $((len1 / 3)) --length $((len1 / 3)) 2>/dev/null
"$BIN/hal" maf "$A" "$TMP/cwm.maf" --universal --allAncestorRows --axisRow --chunk 97 --refSequence "$seq1" --start $((len1 / 3)) \
    --length $((len1 / 3)) 2>/dev/null
check "a window of $seq1: the window export's columns, and the whole one's at the same axis coordinates" \
    bash -c "python3 '$TMP/cols.py' dump '$TMP/cw.txt' >'$TMP/cw.cols' && python3 '$TMP/cols.py' maf '$TMP/cwm.maf' | cmp -s - '$TMP/cw.cols' && test -s '$TMP/cw.cols' && test -z \"\$(LC_ALL=C comm -23 <(LC_ALL=C sort '$TMP/cw.cols') <(LC_ALL=C sort '$TMP/c1.cols'))\""
leaf=$(awk '$2 == "leaf" {print $1; exit}' "$TMP/u11.genomes")
for opts in "--rootGenome $anc" "--excludeGenomes $leaf"; do
    "$BIN/hal" columns "$A" "$TMP/co.txt" $opts 2>/dev/null
    "$BIN/hal" maf "$A" "$TMP/com.maf" --universal --allAncestorRows --axisRow $opts 2>/dev/null
    check "$opts: hal maf's columns" bash -c "python3 '$TMP/cols.py' maf '$TMP/com.maf' | cmp -s - <(python3 '$TMP/cols.py' dump '$TMP/co.txt') && test -s '$TMP/co.txt'"
done
"$BIN/hal" columns "$A" "$TMP/cn.txt" --chunk 97 --noAncestorBases 2>/dev/null
check "--noAncestorBases: ancestors' bases N, all else the same" \
    bash -c "python3 '$TMP/cols.py' nanc '$TMP/c1.txt' '$TMP/u11.genomes' | cmp -s - '$TMP/cn.txt'"
"$BIN/hal" columns "$A" "$TMP/cs.ss" --ss --chunk 97 --threads 3 2>/dev/null
check "--ss: each column cut where a base has two copies of a genome below it, parts of two leaves or more, as SS" \
    bash -c "awk 'NR > 8 && NF == 3 {print \$2 \"\t\" \$3}' '$TMP/cs.ss' | LC_ALL=C sort | cmp -s - <(python3 '$TMP/cols.py' parts '$TMP/c1.txt' \"\$(sed -n '2s/^# hal //p' '$TMP/cm.maf')\" | LC_ALL=C sort) && test -s '$TMP/cs.ss'"
"$BIN/hal" columns "$A" "$TMP/cs5.ss" --ss --chunk 97 --sampleChunks 5 --sample 40 2>/dev/null
check "--ss --sampleChunks 5 --sample 40: 40 sites" grep -q 'LENGTH = 40$' "$TMP/cs5.ss"
refuses "hal columns excluding an ancestor" "$BIN/hal" columns "$A" "$TMP/x.txt" --excludeGenomes "$anc"
refuses "hal columns --start without --refSequence" "$BIN/hal" columns "$A" "$TMP/x.txt" --start 5

echo "hal 4d (fourfold degenerate sites in universal columns):"
# gen_ann.py SEED SEQ LENGTH OUT.gff3 OUT.gtf   random CDS on both strands: multi-exon, isoforms, frame shifts, bad phases
# fourd_oracle.py HAL BIN OUTDIR G=ANN ...      hal 4d's sites and SS tuples from hal maf reference columns, independently
#                                               (FOURD_DUPES=split (default), mask or drop: --dupes;
#                                               FOURD_PARTS=largest (default) or all: --parts)
cat >"$TMP/gen_ann.py" <<'PYEOF'
"""gen_ann.py SEED SEQ LENGTH OUT.gff3 OUT.gtf: random multi-exon transcripts on both strands,
an isoform sharing exons, two with wrong phases, two overlapping others in another frame."""
import random, sys
seed, seq, L, gff, gtf = int(sys.argv[1]), sys.argv[2], int(sys.argv[3]), sys.argv[4], sys.argv[5]
rng = random.Random(seed)
txs = []   # (id, strand, [(start0, end0, phase)])
def make(tid, strand, exons, phase0=0):
    # exons in transcription order; phases from the cumulative length
    segs, cum = [], 0
    for s, e in exons:
        segs.append((s, e, (phase0 - cum) % 3))
        cum += e - s
    txs.append((tid, strand, segs))
pos = 100
n = 0
while pos < L - 3000 and n < 60:
    strand = rng.choice('+-')
    exons = []
    p = pos
    for k in range(rng.randint(1, 4)):
        ln = rng.randint(20, 300); exons.append((p, p + ln)); p += ln + rng.randint(15, 200)
    if strand == '-': exons = exons[::-1]
    make('tx%d' % n, strand, exons, rng.randint(0, 2) if rng.random() < 0.2 else 0)
    if rng.random() < 0.3 and len(exons) > 2:   # an isoform skipping an exon (same frame only if the skipped length is a multiple of 3)
        make('tx%d.iso' % n, strand, [exons[0]] + exons[2:])
    if rng.random() < 0.1:   # another frame over the same exons
        make('tx%d.shift' % n, strand, exons, (txs[-1][2][0][2] + 1) % 3)
    if rng.random() < 0.08:   # a wrong phase on a later exon
        tid, st, segs = txs[-1]
        if len(segs) > 1:
            segs = segs[:1] + [(segs[1][0], segs[1][1], (segs[1][2] + 1) % 3)] + segs[2:]
            txs.append((tid + '.bad', st, segs))
    pos = p + rng.randint(50, 600)
    n += 1
with open(gff, 'w') as f, open(gtf, 'w') as g:
    f.write('##gff-version 3\n')
    for tid, strand, segs in txs:
        for s, e, ph in sorted(segs):
            f.write('%s\tsim\tCDS\t%d\t%d\t.\t%s\t%d\tID=cds-%s;Parent=rna-%s\n' % (seq, s + 1, e, strand, ph, tid, tid))
            g.write('%s\tsim\tCDS\t%d\t%d\t.\t%s\t%d\tgene_id "g%s"; transcript_id "%s";\n' % (seq, s + 1, e, strand, ph, tid, tid))
print(len(txs), 'transcripts')
PYEOF
cat >"$TMP/fourd_oracle.py" <<'PYEOF'
"""fourd_oracle.py HAL BIN OUTDIR GENOME=ANNOTATION ...: hal 4d's sites and SS tuples (FOURD_DUPES=mask|drop|split), computed
independently from hal maf reference columns (duplicates kept, ancestors in), hal fasta and the
tree.  Writes OUTDIR/sites.tsv (sorted) and OUTDIR/tuples.tsv (tuple, count; sorted)."""
import collections, gzip, os, subprocess, sys
aln, B, out = sys.argv[1], sys.argv[2], sys.argv[3]
hal = os.path.join(B, 'hal')
def run(*a): return subprocess.run([hal] + list(a), check=True, capture_output=True, text=True).stdout
# tree: preorder, depth, leaves
nw = run('stats', aln, '--tree').strip()
kids, par = collections.defaultdict(list), {}
stack, i, n, lastname = [[]], 0, len(nw), None
order_children = collections.defaultdict(list)
def parse(s):
    i = 0
    stack = [[]]
    while i < len(s):
        c = s[i]
        if c == '(':
            stack.append([]); i += 1
        elif c in ',;': i += 1
        elif c == ')':
            i += 1; j = i
            while j < len(s) and s[j] not in ',();:': j += 1
            name = s[i:j]; ch = stack.pop()
            for k in ch: par[k] = name
            order_children[name] = ch; stack[-1].append(name); i = j
        elif c == ':':
            j = i + 1
            while j < len(s) and s[j] not in ',();': j += 1
            i = j
        else:
            j = i
            while j < len(s) and s[j] not in ',();:': j += 1
            stack[-1].append(s[i:j]); order_children[s[i:j]] = []; i = j
    return stack[0][0]
root = parse(nw)
pre, depth = [], {}
def walk(g, d):
    pre.append(g); depth[g] = d
    for c in order_children[g]: walk(c, d + 1)
walk(root, 0)
leaves = [g for g in pre if not order_children[g]]
def below(g):
    return [g] if not order_children[g] else [x for c in order_children[g] for x in below(c)]
row = {g: i for i, g in enumerate(leaves)}
comp = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}
def up(c):
    c = c.upper(); return c if c in 'ACGT' else 'N'
def cmp(c): return comp.get(c, 'N')
def opener(p): return gzip.open(p, 'rt') if p.endswith('.gz') else open(p)
def fnv(s):
    h = 1469598103934665603
    for b in s.encode():
        h ^= b; h = (h * 1099511628211) & 0xFFFFFFFFFFFFFFFF
    return h
def attr(a, key):
    out = []
    for f in a.split(';'):
        f = f.strip()
        if f.startswith(key + '='): out += [x for x in f[len(key) + 1:].split(',') if x]
        elif f.startswith(key + ' ') and '"' in f: out.append(f.split('"')[1])
    return out
sites, roles, tested = {}, collections.defaultdict(set), {}
for ai, arg in enumerate(sys.argv[4:]):
    G, path = arg.split('=', 1)
    fa, name = {}, None
    for l in run('fasta', aln, G).split('\n'):
        if l.startswith('>'): name = l[1:].split()[0]; fa[name] = []
        elif l: fa[name].append(l)
    fa = {k: ''.join(v) for k, v in fa.items()}
    tx = collections.defaultdict(list)
    for l in opener(path):
        f = l.rstrip('\n').split('\t')
        if l.startswith('#') or len(f) < 9 or f[2] != 'CDS': continue
        ids = attr(f[8], 'Parent') or attr(f[8], 'transcript_id') or attr(f[8], 'ID')
        for t in ids: tx[t].append((f[0], int(f[3]) - 1, int(f[4]), f[6], 0 if f[7] == '.' else int(f[7])))
    codons = set()
    for t, segs in tx.items():
        if any(s[0] not in fa for s in segs) or len(set((s[0], s[3]) for s in segs)) > 1: continue
        minus = segs[0][3] == '-'
        segs = sorted(segs, key=lambda s: -s[2] if minus else s[1])
        posl, ok = [], True
        for k, (sq, a, b, st, ph) in enumerate(segs):
            if k and ph != (segs[0][4] - len(posl)) % 3: ok = False
            if k and (b > segs[k - 1][1] if minus else a < segs[k - 1][2]): ok = False
            posl += list(range(b - 1, a - 1, -1)) if minus else list(range(a, b))
        if not ok: continue
        for t0 in range(segs[0][4], len(posl) - 2, 3):
            codons.add((segs[0][0], posl[t0], posl[t0 + 1], posl[t0 + 2], minus))
    role = collections.defaultdict(set)
    for c in codons:
        for k in range(3): role[(c[0], c[1 + k])].add((k, c[4]))
    codons = sorted(c for c in codons if all(len(role[(c[0], c[1 + k])]) == 1 for k in range(3)))   # hal 4d's order
    cand = []
    for c in codons:
        b = [up(fa[c[0]][c[1 + k]]) for k in range(3)]
        if c[4]: b = [cmp(x) for x in b]
        if 'N' in b: continue
        if not ((b[0] in 'AT' and b[1] == 'C') or (b[0] in 'CG' and b[1] != 'A')): continue
        cand.append(c)
    if not codons: continue
    # a later annotation's codon whose site (its third position's column) is held counts, untested;
    # one whose site's column was tested (and not kept) is not tested again
    largest = os.environ.get('FOURD_PARTS', 'largest') == 'largest'
    held = lambda key: largest and key in sites and sites[key]['ai'] < ai
    tried = lambda key: largest and key in tested and tested[key] < ai
    if os.environ.get('FOURD_DUPES', 'split') == 'split':
        if 'dump' not in globals():
            dpath = os.path.join(out, 'columns.txt')
            run('columns', aln, dpath, '--leafInsertions')
            dump, where = [], {}
            for l in open(dpath):
                f = l.rstrip('\n').split('\t')
                es = [e.split('|') for e in f[2:]]
                for i, e in enumerate(es): where[(e[0], int(e[1]))] = (len(dump), i)
                dump.append(es)
        def topof(sq, p):   # a base's column's top, and the codon's strand there is flipped
            ci = where[(G + '.' + sq, p)]
            t = dump[ci[0]][0]
            return (t[0].split('.', 1)[0], t[0].split('.', 1)[1], int(t[1])), t[2] != dump[ci[0]][ci[1]][2]
        for c in codons:   # every codon gives its columns roles
            for k in range(3):
                t, flip = topof(c[0], c[1 + k])
                roles[t].add((k, c[4] != flip))
        for c in cand:
            if not (c[2] - c[1] == c[3] - c[2] and abs(c[2] - c[1]) == 1): continue
            t2 = topof(c[0], c[3])[0]
            if held(t2):
                sites[t2]['anns'].add(ai); continue
            if tried(t2): continue
            tested.setdefault(t2, ai)
            ci = [where[(G + '.' + c[0], c[1 + k])] for k in range(3)]
            cols3 = [dump[x[0]] for x in ci]
            sa = [cols3[k][ci[k][1]][2] for k in range(3)]   # the anchor's strand on the axis, each column
            tops = [(cols3[k][0][0].split('.', 1)[0], cols3[k][0][0].split('.', 1)[1], int(cols3[k][0][1])) for k in range(3)]
            es = cols3[2]
            gen = [e[0].split('.', 1)[0] for e in es]
            par = [-1 if e[4] == '-' else int(e[4]) for e in es]
            kids = collections.Counter((par[i], gen[i]) for i in range(len(es)) if par[i] >= 0)
            root = []
            for i in range(len(es)):
                root.append(i if par[i] < 0 or kids[(par[i], gen[i])] > 1 else root[par[i]])
            o = (lambda x: cmp(x)) if c[4] else (lambda x: x)
            def anchor_base(e, k):   # a base of column k in the anchor's orientation
                b = up(e[3]); return cmp(b) if sa[k] == '-' else b
            look = [dict(((e[0], int(e[1]), e[2]), e) for e in cols3[k]) for k in range(2)]
            parts = collections.defaultdict(list)
            for i in range(len(es)):
                if gen[i] in row: parts[root[i]].append(i)
            passing = []
            for r, mem in parts.items():
                if len(mem) < 2: continue
                p0 = p1 = None; bad = None
                for i in mem:
                    e = es[i]
                    rel = -1 if e[2] != sa[2] else 1
                    ys = []
                    for k in range(2):
                        # the same copy's neighbouring base, its strand on the axis: the same relative to the anchor's
                        want_strand = e[2] if sa[k] == sa[2] else ('+' if e[2] == '-' else '-')
                        y = look[k].get((e[0], int(e[1]) + (c[1 + k] - c[3]) * rel, want_strand))
                        ys.append(y)
                    if ys[0] is None or ys[1] is None: bad = 'gap'; break
                    b0, b1 = o(anchor_base(ys[0], 0)), o(anchor_base(ys[1], 1))
                    if b0 != 'N':
                        if p0 is None: p0 = b0
                        elif b0 != p0: bad = 'differs'
                    if b1 != 'N':
                        if p1 is None: p1 = b1
                        elif b1 != p1: bad = 'differs'
                if bad: continue
                if p0 is None or p1 is None or not ((p0 in 'AT' and p1 == 'C') or (p0 in 'CG' and p1 != 'A')): continue
                rt = es[r]
                key = (rt[0].split('.', 1)[0], rt[0].split('.', 1)[1], int(rt[1]))
                passing.append((key, mem))
            if os.environ.get('FOURD_PARTS', 'largest') == 'largest' and passing:
                best = max(passing, key=lambda x: (len(x[1]), -fnv(x[0][0] + '\0' + x[0][1] + '\0' + str(x[0][2]))))
                passing = [(tops[2], best[1])]
            for key, mem in passing:
                mins = [c[4] != (cols3[k][0][2] != sa[k]) for k in range(3)]
                tup = ['*'] * len(leaves)
                for i in mem: tup[row[gen[i]]] = o(anchor_base(es[i], 2))
                dup = sum(1 for g, v in collections.Counter(g for g in gen if g in row).items() if v > 1)   # leaves with two copies in the column
                s_ = sites.setdefault(key, {'minus': mins[2], 'anns': set(), 'first': G, 'ai': ai, 'tuple': ''.join(tup), 'col': tops[2],
                                            'codon': (G + '.' + c[0], c[3], dup)})
                s_['anns'].add(ai)
        continue
    with open(os.path.join(out, 'targets.bed'), 'w') as f:
        for sq in sorted(set(c[0] for c in codons)):
            ps = sorted(set(p for c in codons if c[0] == sq for p in c[1:4]))
            s = ps[0]; e = s + 1
            for p in ps[1:]:
                if p == e: e += 1
                else: f.write('%s\t%d\t%d\n' % (sq, s, e)); s = p; e = p + 1
            f.write('%s\t%d\t%d\n' % (sq, s, e))
    mpath = os.path.join(out, 'ref.maf')
    run('maf', aln, mpath, '--refGenome', G, '--refTargets', os.path.join(out, 'targets.bed'), '--joinGap', '0')
    cols = {}
    rows = []
    def flush():
        r0 = rows[0]
        k = 0
        for j in range(len(r0[5])):
            if r0[5][j] == '-': continue
            rp = r0[1] + k; k += 1
            ent = []
            for name, st, sz, strand, srclen, text in rows:
                if text[j] == '-': continue
                g, sq = name.split('.', 1)
                p = st + len(text[:j].replace('-', ''))
                ent.append((g, sq, p if strand == '+' else srclen - 1 - p, up(text[j]), strand))
            cols[(r0[0].split('.', 1)[1], rp)] = ent
    for l in open(mpath):
        if l.startswith('a'):
            if rows: flush()
            rows = []
        elif l.startswith('s'):
            f = l.split(); rows.append((f[1], int(f[2]), int(f[3]), f[4], int(f[5]), f[6]))
    if rows: flush()
    def topof(sq, p):   # a base's column's top, and the codon's strand there is flipped
        t = min(cols[(sq, p)], key=lambda e: depth[e[0]])
        return t[:3], t[4] == '-'
    for c in codons:   # every codon gives its columns roles
        for k in range(3):
            t, flip = topof(c[0], c[1 + k])
            roles[t].add((k, c[4] != flip))
    for c in cand:
        t2 = topof(c[0], c[3])[0]
        if held(t2):
            sites[t2]['anns'].add(ai); continue
        if tried(t2): continue
        cs = [cols[(c[0], c[1 + k])] for k in range(3)]
        cs_all = cs
        cnt = [collections.Counter(e[0] for e in col) for col in cs]
        dups = set(g for ct in cnt for g, v in ct.items() if v > 1)
        if dups and os.environ.get('FOURD_DUPES', 'split') == 'drop':
            tested.setdefault(t2, ai); continue
        masked = set(x for d in dups for x in below(d))
        if G in masked: continue   # the annotated genome's own copies: not the column's
        tested.setdefault(t2, ai)
        cs = [[e for e in col if e[0] not in masked] for col in cs]
        ls = [sorted(e[0] for e in col if e[0] in row) for col in cs]
        if not (ls[0] == ls[1] == ls[2]): continue
        o = (lambda x: cmp(x)) if c[4] else (lambda x: x)
        a0, a1 = o(up(fa[c[0]][c[1]])), o(up(fa[c[0]][c[2]]))
        if any(o(e[3]) not in ('N', a0) for e in cs[0] if e[0] in row) or any(o(e[3]) not in ('N', a1) for e in cs[1] if e[0] in row): continue
        topes = [min(col, key=lambda e: depth[e[0]]) for col in cs_all]
        keys = [t[:3] for t in topes]
        mins = [c[4] != (t[4] == '-') for t in topes]   # the codon's strand against each column's top
        tup = ['*'] * len(leaves)
        for e in cs[2]:
            if e[0] in row: tup[row[e[0]]] = o(e[3])
        dup = sum(1 for g, v in collections.Counter(e[0] for e in cs_all[2] if e[0] in row).items() if v > 1)   # leaves with two copies
        s = sites.setdefault(keys[2], {'minus': mins[2], 'anns': set(), 'first': G, 'ai': ai, 'tuple': ''.join(tup), 'codon': (G + '.' + c[0], c[3], dup)})
        s['anns'].add(ai)
with open(os.path.join(out, 'sites.tsv'), 'w') as f, open(os.path.join(out, 'details.tsv'), 'w') as d:
    for k in sorted(sites, key=lambda k: (pre.index(k[0]), k[1], k[2])):
        s = sites[k]
        st = 'kept' if roles[s.get('col', k)] == {(2, s['minus'])} else 'conflict'
        line = '%s.%s\t%d\t%s\t%d\t%s\t%s' % (k[0], k[1], k[2], '-' if s['minus'] else '+', len(s['anns']), s['first'], st)
        f.write(line + '\n')
        d.write(line + '\t%s\t%d\t%d\t%s\n' % (s['codon'] + (s['tuple'],)))
tc = collections.Counter(s['tuple'] for k, s in sites.items() if roles[s.get('col', k)] == {(2, s['minus'])})
with open(os.path.join(out, 'tuples.tsv'), 'w') as f:
    for t, c in sorted(tc.items()): f.write('%s\t%d\n' % (t, c))
print('oracle: %d sites, %d kept' % (len(sites), sum(tc.values())))
PYEOF
A="$TMP/u11"
l10=$(awk 'NR == 1 {print $2}' "$TMP/u11.Genome_10.sizes" 2>/dev/null)
python3 "$TMP/gen_ann.py" 3 Genome_10_seq "${l10:-50730}" "$TMP/g10.gff3" "$TMP/g10.gtf" >/dev/null
python3 "$TMP/gen_ann.py" 4 Genome_16_seq 39525 "$TMP/g16.gff3" "$TMP/g16.gtf" >/dev/null
gzip -kf "$TMP/g16.gff3"
awk -F'\t' 'BEGIN {OFS = "\t"} /^#/ {print; next} {$8 = ($8 + 1) % 3; gsub(/rna-/, "rna-s", $9); print}' "$TMP/g10.gff3" >"$TMP/g10s.gff3"
mkdir -p "$TMP/o4d"
anns="Genome_10=$TMP/g10.gff3 Genome_10=$TMP/g10s.gff3 Genome_16=$TMP/g16.gff3.gz"
python3 "$TMP/fourd_oracle.py" "$A" "$BIN" "$TMP/o4d" $anns >/dev/null
"$BIN/hal" 4d "$A" "$TMP/h4.ss" $anns --sites "$TMP/h4.sites" --threads 3 2>/dev/null
check "--dupes split: sites (a column's largest single-copy part; strand, annotations, the first, kept or a role conflict) as an independent computation (hal columns' trees)" \
    bash -c "grep -v '^#' '$TMP/h4.sites' | LC_ALL=C sort | cmp -s - <(LC_ALL=C sort '$TMP/o4d/sites.tsv') && grep -q conflict '$TMP/h4.sites' && grep -q kept '$TMP/h4.sites'"
"$BIN/hal" 4d "$A" "$TMP/h4d.ss" $anns --sites "$TMP/h4d.sites" --siteDetails --threads 2 2>/dev/null
check "--siteDetails: the same sites, with each one's codon, leaves with two copies and bases as the independent computation" \
    bash -c "cut -f1-6 '$TMP/h4d.sites' | cmp -s - '$TMP/h4.sites' && grep -v '^#' '$TMP/h4d.sites' | LC_ALL=C sort | cmp -s - <(LC_ALL=C sort '$TMP/o4d/details.tsv') && awk -F'\\t' 'NR > 1 && \$9 > 0' '$TMP/h4d.sites' | grep -q ."
check "the SS: its tuples and counts as the independent computation" \
    bash -c "awk 'NR > 8 && NF == 3 {print \$2 \"\t\" \$3}' '$TMP/h4.ss' | LC_ALL=C sort | cmp -s - <(LC_ALL=C sort '$TMP/o4d/tuples.tsv')"
"$BIN/hal" 4d "$A" "$TMP/h4g.ss" Genome_10=$TMP/g10.gtf Genome_10=$TMP/g10s.gff3 Genome_16=$TMP/g16.gtf --threads 1 2>/dev/null
check "GTF for GFF3, 1 thread for 3: the same SS" cmp "$TMP/h4.ss" "$TMP/h4g.ss"
mkdir -p "$TMP/o4dall"
FOURD_PARTS=all python3 "$TMP/fourd_oracle.py" "$A" "$BIN" "$TMP/o4dall" $anns >/dev/null
"$BIN/hal" 4d "$A" "$TMP/h4all.ss" $anns --parts all --sites "$TMP/h4all.sites" 2>/dev/null
check "--parts all: every single-copy part that passes a site (by its root), as the independent computation" \
    bash -c "grep -v '^#' '$TMP/h4all.sites' | LC_ALL=C sort | cmp -s - <(LC_ALL=C sort '$TMP/o4dall/sites.tsv') && awk 'NR > 8 && NF == 3 {print \$2 \"\t\" \$3}' '$TMP/h4all.ss' | LC_ALL=C sort | cmp -s - <(LC_ALL=C sort '$TMP/o4dall/tuples.tsv') && ! cmp -s '$TMP/h4.ss' '$TMP/h4all.ss'"
for mode in mask drop; do
    mkdir -p "$TMP/o4d$mode"
    FOURD_DUPES=$mode python3 "$TMP/fourd_oracle.py" "$A" "$BIN" "$TMP/o4d$mode" $anns >/dev/null
    "$BIN/hal" 4d "$A" "$TMP/h4$mode.ss" $anns --dupes $mode --sites "$TMP/h4$mode.sites" 2>/dev/null
    check "--dupes $mode: sites and tuples as the independent computation (hal maf's reference columns)" \
        bash -c "grep -v '^#' '$TMP/h4$mode.sites' | LC_ALL=C sort | cmp -s - <(LC_ALL=C sort '$TMP/o4d$mode/sites.tsv') && awk 'NR > 8 && NF == 3 {print \$2 \"\t\" \$3}' '$TMP/h4$mode.ss' | LC_ALL=C sort | cmp -s - <(LC_ALL=C sort '$TMP/o4d$mode/tuples.tsv') && ! cmp -s '$TMP/h4.ss' '$TMP/h4$mode.ss'"
done
# the first annotation again, last: its codons' sites are held, or failed before
sanns="Genome_10=$TMP/g10.gff3 Genome_16=$TMP/g16.gff3.gz Genome_10=$TMP/g10.gtf"
"$BIN/hal" 4d "$A" "$TMP/sall.ss" $sanns --sites "$TMP/sall.sites" --stats "$TMP/sall.stats" 2>/dev/null
"$BIN/hal" 4d "$A" "$TMP/s20.ss" $sanns --sample 20 --sites "$TMP/s20.sites" --threads 3 2>"$TMP/s20.err"
"$BIN/hal" 4d "$A" "$TMP/s60.ss" $sanns --sample 60 --sites "$TMP/s60.sites" 2>/dev/null
"$BIN/hal" 4d "$A" "$TMP/s500.ss" $sanns --sample 500 --sites "$TMP/s500.sites" --threads 2 2>"$TMP/s500.err"
cat >"$TMP/sample.py" <<'PYEOF'
# --sample N: columns tested in hash order until N sites in no conflict: the sites are those of
# the run without it up to some hash, alike (strand, annotations, the first; a conflict there one
# here); the N lowest not in conflict kept, the rest unsampled
import sys
def fnv(s):
    h = 1469598103934665603
    for b in s.encode(): h ^= b; h = (h * 1099511628211) & 0xFFFFFFFFFFFFFFFF
    return h
def rows(p): return [l.rstrip('\n').split('\t') for l in open(p) if not l.startswith('#')]
H = lambda f: fnv(f[0].split('.', 1)[0] + '\0' + f[0].split('.', 1)[1] + '\0' + f[1])
full = sorted(rows(sys.argv[1]), key=H)
assert any(int(f[3]) > 1 for f in full), 'a site two annotations chose'
clean = [f for f in full if f[5] == 'kept']
for k in range(2, len(sys.argv), 2):
    n, got = int(sys.argv[k]), sorted(rows(sys.argv[k + 1]), key=H)
    assert [f[:5] for f in got] == [f[:5] for f in full[:len(got)]], '%d: the sites, a prefix by hash' % n
    assert all((g[5] == 'conflict') == (f[5] == 'conflict') for f, g in zip(full, got)), '%d: conflicts' % n
    assert [f[:5] for f in got if f[5] == 'kept'] == [f[:5] for f in clean[:n]], '%d: those kept' % n
    ss = sys.argv[k + 1][:-len('sites')] + 'ss'
    assert 'LENGTH = %d\n' % min(n, len(clean)) in open(ss).read(), '%d: the SS' % n
st = [l.rstrip('\n').split('\t') for l in open(sys.argv[1][:-len('sites')] + 'stats')]
assert st[3][st[0].index('kept')] == '0' and int(st[3][st[0].index('alreadyHeld')]) > 0, 'the repeat'
assert int(st[3][st[0].index('alreadyTested')]) > 0 and st[3][st[0].index('parts')] == '0', 'the repeat tests nothing'
PYEOF
check "--sample 20, 60 and 500: the sites that hash lowest without --sample; the repeated annotation tests nothing again; a warning when there are fewer than N" \
    bash -c "python3 '$TMP/sample.py' '$TMP/sall.sites' 20 '$TMP/s20.sites' 60 '$TMP/s60.sites' 500 '$TMP/s500.sites' && ! grep -q warning '$TMP/s20.err' && grep -q 'warning: [0-9]* sites, not 500' '$TMP/s500.err'"
refuses "hal 4d with an ancestor's annotation" "$BIN/hal" 4d "$A" "$TMP/x.ss" "Genome_1=$TMP/g10.gff3"
# a genePred (or anything else that is not GFF3 or GTF) has no CDS records: refused, not an empty SS
printf 'tx1\tGenome_10_seq\t+\t0\t300\t0\t300\t1\t0,\t300,\n' >"$TMP/g10.gp"
refuses "hal 4d with a genePred: no CDS records" "$BIN/hal" 4d "$A" "$TMP/x.ss" "Genome_10=$TMP/g10.gp"

echo "hal fasta against hal2fasta:"
if [ ! -x "$BIN/hal2fasta" ] || [ ! -x "$BIN/halStats" ]; then
    echo "  skip (needs hal2fasta and halStats: build the fasta and stats modules)"
else
    H="$TMP/r7.hdf5.hal"; A="$TMP/r7.hdf5"
    genomes=($("$BIN/halStats" --genomes "$H"))
    g="${genomes[2]}"
    seq=$("$BIN/halStats" --sequenceStats "$g" "$H" | awk -F', ' 'NR==2 {print $1}')
    same() {   # same "what" options...
        local what=$1; shift
        "$BIN/hal2fasta" "$H" "$@" >"$TMP/h.fa" 2>/dev/null
        "$BIN/hal" fasta "$A" "$@" >"$TMP/f.fa" 2>/dev/null
        check "$what" cmp "$TMP/h.fa" "$TMP/f.fa"
    }
    same "a whole genome" "$g"
    same "a range of one sequence" "$g" --sequence "$seq" --start 17 --length 1234
    same "a genome range across sequences, --lineWidth 17" "$g" --start 100 --length 250000 --lineWidth 17
    same "a subtree, --ucscSequenceNames --upper" "${genomes[0]}" --subtree --ucscSequenceNames --upper
fi

echo "hal stats against halStats:"
if [ ! -x "$BIN/halStats" ]; then
    echo "  skip (needs halStats: build the stats module)"
else
    H="$TMP/r7.hdf5.hal"; A="$TMP/r7.hdf5"
    genomes=($("$BIN/halStats" --genomes "$H"))
    g="${genomes[${#genomes[@]}-1]}"; a="${genomes[1]}"
    nsame=0
    for opt in "--genomes" "--tree" "--root" "--branches" "--assembly" "--metaData" "--chromSizes $g" \
               "--sequences $a" "--bedSequences $a" "--children $a" "--parent $g" "--branchLength $g" \
               "--span $g,${genomes[2]}" "--spanRoot $g,${genomes[2]}" "--baseComp $g,1000" "--genomeMetaData $g"; do
        if [ "$("$BIN/halStats" "$H" $opt 2>&1)" = "$("$BIN/hal" stats "$A" $opt 2>&1)" ]; then
            nsame=$((nsame + 1))
        else
            echo "  FAIL hal stats $opt differs from halStats"; fails=$((fails + 1))
        fi
    done
    echo "  ok   $nsame options give halStats' output"
    check "--sequenceStats: names and lengths as halStats" \
        cmp <("$BIN/halStats" "$H" --sequenceStats "$g" | cut -d, -f1-2) <("$BIN/hal" stats "$A" --sequenceStats "$g" | cut -d, -f1-2)
    # --coverage, --allCoverage, --percentID: the same rows as halStats (which lists them
    # in memory order), on 3 threads.  halRandGen's DNA is the same in every genome, so
    # --percentID's identities only come into it on real data (checked on evolver).
    sorted() { { IFS= read -r h; echo "$h"; sort; }; }
    nsame=0
    for opt in "--coverage $g" "--coverage $a" "--coverage ${genomes[0]}" "--allCoverage" "--percentID $g" "--percentID $a"; do
        if cmp -s <("$BIN/halStats" "$H" $opt 2>&1 | sorted) <("$BIN/hal" stats "$A" $opt --threads 3 2>&1 | sorted); then
            nsame=$((nsame + 1))
        else
            echo "  FAIL hal stats $opt differs from halStats"; fails=$((fails + 1))
        fi
    done
    echo "  ok   $nsame of --coverage (a leaf, an ancestor, the root), --allCoverage and --percentID give halStats' rows"
    check "--coverage $g is hal coverage --columns, and the same on 1 thread" \
        cmp <("$BIN/hal" stats "$A" --coverage "$g") <("$BIN/hal" coverage "$A" "$g" --columns | awk -F', ' 'NR == 1 {print; next} $2 > 0')
fi

echo "hal coverage against hal2maf --onlyOrthologs:"
if [ ! -x "$BIN/hal2maf" ] || [ ! -x "$BIN/halStats" ]; then
    echo "  skip (needs hal2maf and halStats)"
else
    # exact coverage is the depth of each leaf's bases in hal2maf --onlyOrthologs columns
    # (liftover with paralogs); the reference covers itself once
    cat >"$TMP/covexp.py" <<'PYEOF'
import sys, collections
ref, leaves = sys.argv[1], sys.argv[2].split(",")
depth, refpos = collections.Counter(), set()
for l in sys.stdin:
    f = l.rstrip("\n").split("\t")
    if f[0] == "REF":
        refpos.add((f[1], f[2])); continue
    g = f[2].split(".")[0]
    if g in leaves: depth[(f[0], f[1], g)] += 1
hist = {g: collections.Counter() for g in leaves}
for (s, p, g), d in depth.items():
    for k in range(1, d + 1): hist[g][k] += 1
if ref in leaves: hist[ref] = collections.Counter({1: len(refpos)})
m = max([max(h) for h in hist.values() if h] or [0])
print("Genome" + "".join(", sitesCovered%dTimes" % k for k in range(1, m + 1)))
for g in leaves: print(g + "".join(", %d" % hist[g][k] for k in range(1, m + 1)))
PYEOF
    H="$TMP/r7.hdf5.hal"; A="$TMP/r7.hdf5"
    leaves=$("$BIN/halStats" "$H" | awk -F', ' 'NR>2 && NF>2 && $2==0 {print $1}')
    order=$("$BIN/hal" coverage "$A" "$("$BIN/halStats" "$H" --root)" | awk -F', ' 'NR>1 {print $1}' | paste -sd,)
    for ref in $(echo "$leaves" | head -1) $("$BIN/halStats" "$H" --root); do
        "$BIN/hal2maf" "$H" "$TMP/oo.maf" --refGenome "$ref" --onlyOrthologs 2>/dev/null
        python3 "$TMP/mafcols.py" "$TMP/oo.maf" | python3 "$TMP/covexp.py" "$ref" "$order" >"$TMP/cov.exp"
        check "exact coverage of $ref: hal2maf --onlyOrthologs column depths" cmp "$TMP/cov.exp" <("$BIN/hal" coverage "$A" "$ref")
    done
    ref=$(echo "$leaves" | head -1)
    check "--numSamples 5000: no leaf covers more than 5000 samples" \
        test "$("$BIN/hal" coverage "$A" "$ref" --numSamples 5000 --seed 3 | awk -F', ' 'NR>1 && $2>5000' | wc -l)" -eq 0
    check "--threads 3: the same tables, exact and sampled, by sequence" \
        sh -c "for o in '' '--numSamples 5000 --seed 3' '--bySequence'; do '$BIN/hal' coverage '$A' '$ref' \$o >'$TMP/c1.txt' && '$BIN/hal' coverage '$A' '$ref' \$o --threads 3 --chunk 3000 | cmp -s - '$TMP/c1.txt' || exit 1; done"
fi

echo "hal depth against halAlignmentDepth:"
if [ ! -x "$BIN/halAlignmentDepth" ] || [ ! -x "$BIN/halStats" ] || [ ! -x "$BIN/hal2maf" ]; then
    echo "  skip (needs halAlignmentDepth, halStats and hal2maf: build the alignmentDepth, stats and maf modules)"
else
    # The wig must be byte-identical to halAlignmentDepth's, by default and with
    # --countDupes and the options (halRandGen genomes have one sequence each: genome
    # ranges across sequences were checked on evolver by hand).  --step is left with a
    # range it does not divide, where halAlignmentDepth prints one value past the end.
    nsame=0; ncase=0
    dcase() {   # dcase H A GENOME [options]
        local h=$1 a=$2 g=$3; shift 3
        ncase=$((ncase + 1))
        "$BIN/halAlignmentDepth" "$h" "$g" "$@" >"$TMP/dep.old" 2>/dev/null
        if "$BIN/hal" depth "$a" "$g" "$@" >"$TMP/dep.new" 2>"$TMP/dep.err" && cmp -s "$TMP/dep.old" "$TMP/dep.new" && [ -s "$TMP/dep.new" ]; then
            nsame=$((nsame + 1))
        else
            echo "  FAIL hal depth $g $*: differs from halAlignmentDepth"; fails=$((fails + 1))
        fi
    }
    for seed in 1 7 23; do
        H="$TMP/r$seed.hdf5.hal"; A="$TMP/r$seed.hdf5"
        root=$("$BIN/halStats" --root "$H")
        dleaf=$("$BIN/halStats" "$H" | awk -F', ' 'NR>2 && NF>2 && $2==0 {print $1; exit}')
        dmid=$("$BIN/halStats" "$H" | awk -F', ' -v r="$root" 'NR>2 && NF>2 && $2 ~ /^[0-9]+$/ && $2>0 && $1!=r {print $1; exit}')
        for g in "$dleaf" "$dmid" "$root"; do
            dcase "$H" "$A" "$g"
            dcase "$H" "$A" "$g" --countDupes
        done
    done
    H="$TMP/r7.hdf5.hal"; A="$TMP/r7.hdf5"
    root=$("$BIN/halStats" --root "$H")
    dleaf=$("$BIN/halStats" "$H" | awk -F', ' 'NR>2 && NF>2 && $2==0 {print $1; exit}')
    dmid=$("$BIN/halStats" "$H" | awk -F', ' -v r="$root" 'NR>2 && NF>2 && $2 ~ /^[0-9]+$/ && $2>0 && $1!=r {print $1; exit}')
    dgenomes=($("$BIN/halStats" --genomes "$H"))
    for o in "" --countDupes; do
        dcase "$H" "$A" "$dleaf" --noAncestors $o
        dcase "$H" "$A" "$dleaf" --targetGenomes "${dgenomes[2]},${dgenomes[5]}" $o
        dcase "$H" "$A" "$dleaf" --rootGenome "${dgenomes[1]}" $o
    done
    dcase "$H" "$A" "$dleaf" --start 1000 --length 5000
    dcase "$H" "$A" "$dleaf" --step 7 --length 7001
    [ $nsame -eq $ncase ] && echo "  ok   $ncase wigs byte-identical to halAlignmentDepth's (leaf, internal genome, root; --countDupes, --noAncestors, --targetGenomes, --rootGenome, ranges, --step)"

    "$BIN/hal" depth "$A" "$dleaf" >"$TMP/dep1.wig"
    check "--threads 3 with small chunks: the same wig" \
        bash -c "'$BIN/hal' depth '$A' '$dleaf' --threads 3 --chunk 3000 | cmp -s - '$TMP/dep1.wig'"
    check "--bedGraph is the wig's runs" bash -c "'$BIN/hal' depth '$A' '$dleaf' --bedGraph --threads 3 --chunk 3000 |
        awk '{for (i = \$2; i < \$3; i++) print \$4}' | cmp -s - <(grep -v '^fixedStep' '$TMP/dep1.wig')"
    "$BIN/hal" depth "$A" "$dleaf" --threads 3 --outWiggle "$TMP/dep1.wig.gz"
    check "a .gz output is the wig, BGZF" bash -c "gzip -dc '$TMP/dep1.wig.gz' | cmp -s - '$TMP/dep1.wig'"

    # the new modes, against what they mean: --copies is the number of the reference's own
    # bases in the base's universal column (hal columns); --onlyOrthologs the genomes
    # (and bases) in the base's hal2maf --onlyOrthologs column
    cat >"$TMP/depcheck.py" <<'PYEOF'
import sys, collections
def wig(path):
    out, seq, pos = {}, None, 0
    for line in open(path):
        if line.startswith("fixedStep"):
            d = dict(kv.split("=") for kv in line.split()[1:]); seq, pos = d["chrom"], int(d["start"]) - 1
        else:
            out[(seq, pos)] = int(line); pos += 1
    return out
mode, ref = sys.argv[1], sys.argv[2]
want = {}
if mode == "copies":         # argv[3]: hal columns output
    for line in open(sys.argv[3]):
        es = [e.split("|") for e in line.rstrip("\n").split("\t")[2:]]
        mine = [e for e in es if e[0].split(".", 1)[0] == ref]
        for e in mine: want[(e[0].split(".", 1)[1], int(e[1]))] = len(mine)
    got = wig(sys.argv[4])
else:                        # argv[3]: mafcols.py lines of hal2maf --onlyOrthologs
    genomes, bases, anchors = collections.defaultdict(set), collections.Counter(), set()
    for line in open(sys.argv[3]):
        f = line.rstrip("\n").split("\t")
        if f[0] == "REF":
            anchors.add((f[1], int(f[2]))); continue
        k = (f[0], int(f[1])); g = f[2].split(".", 1)[0]
        bases[k] += 1
        if g != ref: genomes[k].add(g)
    for k in anchors: want[k] = len(genomes[k]) if mode == "genomes" else bases[k]
    got = {(s.split(".", 1)[-1] if s.startswith(ref + ".") else s, p): v for (s, p), v in wig(sys.argv[4]).items()}
    want = {(s.split(".", 1)[-1] if s.startswith(ref + ".") else s, p): v for (s, p), v in want.items()}
print("ok" if want and got == want else "DIFFERENT %d %d %d" % (len(want), len(got), sum(1 for k in got if want.get(k) == got[k])))
PYEOF
    "$BIN/hal" columns "$A" "$TMP/dep.cols" --leafInsertions --noAncestorBases >/dev/null 2>&1
    for g in "$dleaf" "$dmid"; do
        "$BIN/hal" depth "$A" "$g" --copies >"$TMP/dep.cp"
        check "--copies on $g: the reference's own bases in each base's universal column" \
            test "$(python3 "$TMP/depcheck.py" copies "$g" "$TMP/dep.cols" "$TMP/dep.cp")" = ok
    done
    "$BIN/hal2maf" "$H" "$TMP/dep.maf" --refGenome "$dleaf" --onlyOrthologs 2>/dev/null
    python3 "$TMP/mafcols.py" "$TMP/dep.maf" >"$TMP/dep.mafcols"
    "$BIN/hal" depth "$A" "$dleaf" --onlyOrthologs >"$TMP/dep.or"
    "$BIN/hal" depth "$A" "$dleaf" --onlyOrthologs --countDupes >"$TMP/dep.ord"
    check "--onlyOrthologs: the genomes in each base's hal2maf --onlyOrthologs column" \
        test "$(python3 "$TMP/depcheck.py" genomes "$dleaf" "$TMP/dep.mafcols" "$TMP/dep.or")" = ok
    check "--onlyOrthologs --countDupes: the bases in it" \
        test "$(python3 "$TMP/depcheck.py" bases "$dleaf" "$TMP/dep.mafcols" "$TMP/dep.ord")" = ok
    refuses "--copies with --countDupes" "$BIN/hal" depth "$A" "$dleaf" --copies --countDupes
    refuses "--targetGenomes with --rootGenome" "$BIN/hal" depth "$A" "$dleaf" --targetGenomes "${dgenomes[2]}" --rootGenome "${dgenomes[1]}"
    refuses "--bedGraph with --step 2" "$BIN/hal" depth "$A" "$dleaf" --bedGraph --step 2
    refuses "--noAncestors on an ancestor" "$BIN/hal" depth "$A" "$dmid" --noAncestors
    refuses "a range past the end" "$BIN/hal" depth "$A" "$dleaf" --start 1 --length 100000000
fi

echo "hal liftover --wig (halWiggleLiftover's job):"
if [ ! -x "$BIN/halWiggleLiftover" ] || [ ! -x "$BIN/halStats" ]; then
    echo "  skip (needs halWiggleLiftover and halStats: build the liftover and stats modules)"
else
    # The oracle, for any pair: hal liftover of each scored base as a one-base BED line
    # (its score the name), then the maximum per target base.  halWiggleLiftover itself
    # only between an ancestor and a descendant, with scores of zero or more: it fails
    # between genomes not on one lineage and turns negative scores into 0.
    cat >"$TMP/wlmk.py" <<'PYEOF'
import sys, random
seq, length, seed, neg = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4] == "1"
rnd, pos, vals = random.Random(seed), 0, {}
while pos < length:
    pos += rnd.randint(0, 3000)
    n = rnd.randint(1, 5000)
    for p in range(pos, min(pos + n, length)): vals[p] = round(rnd.uniform(-5 if neg else 0, 5), 3)
    pos += n
prev, wig, bed, var = None, open(sys.argv[5] + ".wig", "w"), open(sys.argv[5] + ".bed", "w"), open(sys.argv[5] + ".var.wig", "w")
var.write("variableStep chrom=%s\n" % seq)
ps = sorted(vals)
i = 0
while i < len(ps):
    p = ps[i]
    if prev is None or p != prev + 1: wig.write("fixedStep chrom=%s start=%d step=1\n" % (seq, p + 1))
    wig.write("%g\n" % vals[p]); bed.write("%s\t%d\t%d\t%g\n" % (seq, p, p + 1, vals[p])); prev = p
    # the variableStep copy: two equal neighbours as one line with span 2
    if i + 1 < len(ps) and ps[i + 1] == p + 1 and vals[ps[i + 1]] == vals[p]:
        var.write("variableStep chrom=%s span=2\n%d\t%g\nvariableStep chrom=%s span=1\n" % (seq, p + 1, vals[p], seq))
        prev = p + 1; wig.write("%g\n" % vals[p]); bed.write("%s\t%d\t%d\t%g\n" % (seq, p + 1, p + 2, vals[p])); i += 2
    else:
        var.write("%d\t%g\n" % (p + 1, vals[p])); i += 1
PYEOF
    cat >"$TMP/wlcmp.py" <<'PYEOF'
import sys
def wig(path):
    out, seq, pos = {}, None, 0
    for line in open(path):
        f = line.split()
        if not f: continue
        if f[0] == "fixedStep":
            d = dict(kv.split("=") for kv in f[1:]); seq, pos = d["chrom"], int(d["start"]) - 1
        else:
            out[(seq, pos)] = float(f[0]); pos += 1
    return out
mode, x, y = sys.argv[1:4]
if mode == "bed":     # x: lifted one-base BED lines; y: the wig
    a = {}
    for l in open(x):
        f = l.split("\t"); v = float(f[3])
        for p in range(int(f[1]), int(f[2])):
            if (f[0], p) not in a or v > a[(f[0], p)]: a[(f[0], p)] = v
else:                 # two wigs
    a = wig(x)
b = wig(y)
ok = a and set(a) == set(b) and all(abs(a[k] - b[k]) <= 1e-4 for k in a)
print("ok" if ok else "DIFFERENT %d %d" % (len(a), len(b)))
PYEOF
    H="$TMP/r7.hdf5.hal"; A="$TMP/r7.hdf5"
    wlroot=$("$BIN/halStats" --root "$H")
    wlleaves=($("$BIN/halStats" "$H" | awk -F', ' 'NR>2 && NF>2 && $2==0 {print $1}'))
    wlsrc=${wlleaves[0]}
    wlparent=$("$BIN/halStats" --parent "$wlsrc" "$H")
    wlseq=$("$BIN/halStats" --sequenceStats "$wlsrc" "$H" | awk -F', ' 'NR==2 {print $1}')
    wllen=$("$BIN/halStats" --sequenceStats "$wlsrc" "$H" | awk -F', ' 'NR==2 {print $2}')
    python3 "$TMP/wlmk.py" "$wlseq" "$wllen" 5 1 "$TMP/wl"
    wlok=0; wln=0
    for wltgt in "$wlparent" "$wlroot" "${wlleaves[1]}" "${wlleaves[${#wlleaves[@]}-1]}" "$wlsrc"; do
        for wlnd in "" --noDupes; do
            wln=$((wln + 1))
            "$BIN/hal" liftover "$A" "$wlsrc" "$TMP/wl.bed" "$wltgt" "$TMP/wl.lifted" $wlnd 2>/dev/null
            "$BIN/hal" liftover --wig "$A" "$wlsrc" "$TMP/wl.wig" "$wltgt" "$TMP/wl.out" $wlnd 2>/dev/null
            if [ "$(python3 "$TMP/wlcmp.py" bed "$TMP/wl.lifted" "$TMP/wl.out")" = ok ]; then wlok=$((wlok + 1));
            else echo "  FAIL $wlsrc to $wltgt $wlnd: not the maximum of the scores hal liftover maps"; fails=$((fails + 1)); fi
        done
    done
    [ $wlok -eq $wln ] && echo "  ok   $wln lifts (parent, root, two leaves, itself; with and without --noDupes): the maximum of what hal liftover maps, negative scores kept"
    # halWiggleLiftover on a lineage, scores of zero or more
    python3 "$TMP/wlmk.py" "$wlseq" "$wllen" 6 0 "$TMP/wp"
    wlpseq=$("$BIN/halStats" --sequenceStats "$wlparent" "$H" | awk -F', ' 'NR==2 {print $1}')
    wlplen=$("$BIN/halStats" --sequenceStats "$wlparent" "$H" | awk -F', ' 'NR==2 {print $2}')
    python3 "$TMP/wlmk.py" "$wlpseq" "$wlplen" 7 0 "$TMP/wq"
    wlok=0
    while read -r wlfrom wlin wlto; do
        "$BIN/halWiggleLiftover" "$H" "$wlfrom" "$wlin" "$wlto" "$TMP/wl.old" 2>/dev/null
        "$BIN/hal" liftover --wig "$A" "$wlfrom" "$wlin" "$wlto" "$TMP/wl.new" 2>/dev/null
        [ "$(python3 "$TMP/wlcmp.py" wig "$TMP/wl.old" "$TMP/wl.new")" = ok ] && wlok=$((wlok + 1))
    done <<EOF
$wlsrc $TMP/wp.wig $wlparent
$wlsrc $TMP/wp.wig $wlroot
$wlparent $TMP/wq.wig $wlsrc
EOF
    check "halWiggleLiftover's values on a lineage (up, to the root, down)" test $wlok -eq 3
    "$BIN/hal" liftover --wig "$A" "$wlsrc" "$TMP/wl.wig" "${wlleaves[1]}" "$TMP/wl.f" 2>/dev/null
    check "variableStep (with span) gives what fixedStep gives" \
        bash -c "'$BIN/hal' liftover --wig '$A' '$wlsrc' '$TMP/wl.var.wig' '${wlleaves[1]}' - 2>/dev/null | cmp -s - '$TMP/wl.f' && grep -q 'span=2' '$TMP/wl.var.wig'"
    check "--threads 3: the same bytes" \
        bash -c "'$BIN/hal' liftover --wig '$A' '$wlsrc' '$TMP/wl.wig' '${wlleaves[1]}' - --threads 3 2>/dev/null | cmp -s - '$TMP/wl.f'"
    check "several targets: a directory of the same wigs; .gz is BGZF" \
        bash -c "'$BIN/hal' liftover --wig '$A' '$wlsrc' '$TMP/wl.wig' '${wlleaves[1]},$wlroot' '$TMP/wldir' --bgzip 2>/dev/null &&
                 gzip -dc '$TMP/wldir/${wlleaves[1]}.wig.gz' | cmp -s - '$TMP/wl.f' && test -s '$TMP/wldir/$wlroot.wig.gz'"
    check "stdin in, stdout out" bash -c "'$BIN/hal' liftover --wig '$A' '$wlsrc' stdin '${wlleaves[1]}' stdout <'$TMP/wl.wig' 2>/dev/null | cmp -s - '$TMP/wl.f'"
    refuses "--wig with --outPSL" "$BIN/hal" liftover --wig --outPSL "$A" "$wlsrc" "$TMP/wl.wig" "$wlroot" "$TMP/x.out"
    refuses "--threads without --wig" "$BIN/hal" liftover --threads 2 "$A" "$wlsrc" "$TMP/wl.bed" "$wlroot" "$TMP/x.out"
    refuses "a wig naming another genome's sequence" "$BIN/hal" liftover --wig "$A" "$wlparent" "$TMP/wl.wig" "$wlroot" "$TMP/x.out"
fi

echo "single file (pack):"
H="$TMP/r7.hdf5.hal"; D="$TMP/r7.hdf5"; P="$TMP/r7.pack.hal"
check "hal convert writes a single file by default, which validates" \
    sh -c "'$BIN/hal' convert '$H' '$P' --threads 3 --check 1000 >/dev/null 2>&1 && test -f '$P' && ! test -e '$P.convert-tmp' && '$BIN/hal' validate '$P'"
check "hal convert --checkOnly checks a single file" "$BIN/hal" convert "$H" "$P" --checkOnly --check 1000
"$BIN/hal" unpack "$P" "$TMP/r7.unpacked" >/dev/null 2>&1
check "unpacking the single-file conversion gives the directory conversion" diff -r "$D" "$TMP/r7.unpacked"
"$BIN/hal" pack "$D" "$TMP/r7.packed.hal" >/dev/null 2>&1
check "packing the directory gives the same file as converting to one" cmp "$P" "$TMP/r7.packed.hal"
if [ -x "$BIN/halStats" ]; then
    genomes=($("$BIN/halStats" --genomes "$H"))
    leaf=$("$BIN/halStats" "$H" | awk -F', ' 'NR>2 && NF>2 && $2==0 {print $1; exit}')
    seq=$("$BIN/halStats" --sequenceStats "$leaf" "$H" | awk -F', ' 'NR==2 {print $1}')
    printf "%s\t100\t5000\tx\t0\t+\n" "$seq" >"$TMP/p.bed"
    nsame=0
    for cmd in "stats ALN" "stats ALN --sequenceStats $leaf" "maf ALN stdout --refGenome $leaf" \
               "liftover ALN $leaf $TMP/p.bed ${genomes[1]} stdout" "fasta ALN $leaf" "coverage ALN $leaf" "validate ALN --noCrc"; do
        a=$("$BIN/hal" ${cmd//ALN/$D} 2>/dev/null | sed "s|$D|ALN|g"); b=$("$BIN/hal" ${cmd//ALN/$P} 2>/dev/null | sed "s|$P|ALN|g")
        if [ "$a" = "$b" ] && [ -n "$a" ]; then nsame=$((nsame + 1)); else echo "  FAIL hal ${cmd%% *}: single file and directory differ"; fails=$((fails + 1)); fi
    done
    echo "  ok   $nsame commands: the same output from the single file as from the directory"
fi
if [ -x "$BIN/hal3PackTest" ]; then
    cp "$P" "$TMP/crash.hal"
    check "commit protocol: abandoned update, damaged slot, torn index, interrupted create, two writers" \
        "$BIN/hal3PackTest" "$TMP/crash.hal"
fi

echo "over HTTP (a local server answering range requests):"
if [ -x "$BIN/halStats" ] && command -v python3 >/dev/null 2>&1; then
    # serves $TMP; logs the bytes of each range request
    python3 - "$TMP" "$TMP/http.port" "$TMP/http.log" >/dev/null 2>&1 <<'EOF' &
import http.server, os, sys
root, portfile, log = sys.argv[1:4]
class H(http.server.SimpleHTTPRequestHandler):
    def __init__(self, *a, **k): super().__init__(*a, directory=root, **k)
    def log_message(self, *a): pass
    def do_GET(self):
        rng, path = self.headers.get('Range'), self.translate_path(self.path)
        if not rng or not os.path.isfile(path):
            return super().do_GET()
        size = os.path.getsize(path)
        lo, hi = rng.split('=')[1].split('-')
        lo, hi = int(lo), min(int(hi) if hi else size - 1, size - 1)
        with open(path, 'rb') as f:
            f.seek(lo); body = f.read(hi - lo + 1)
        with open(log, 'a') as f:
            f.write('%d\n' % len(body))
        self.send_response(206)
        self.send_header('Content-Range', 'bytes %d-%d/%d' % (lo, hi, size))
        self.send_header('Content-Length', str(len(body)))
        self.end_headers()
        self.wfile.write(body)
srv = http.server.ThreadingHTTPServer(('127.0.0.1', 0), H)
with open(portfile + '.tmp', 'w') as f:
    f.write(str(srv.server_address[1]))
os.rename(portfile + '.tmp', portfile)
srv.serve_forever()
EOF
    httpServer=$!
    for i in $(seq 100); do [ -s "$TMP/http.port" ] && break; sleep 0.1; done
    U="http://127.0.0.1:$(cat "$TMP/http.port" 2>/dev/null)"
    if ! [ -s "$TMP/http.port" ]; then
        echo "  FAIL the range server did not start"; fails=$((fails + 1))
    elif "$BIN/hal" stats "$U/${P##*/}" 2>&1 | grep -q "without HTTP support"; then
        echo "  skip (hal built without HTTP support)"
    else
        cmds=("stats ALN" "stats ALN --sequenceStats $leaf" "maf ALN stdout --refGenome $leaf --threads 2"
              "liftover ALN $leaf $TMP/p.bed ${genomes[1]} stdout" "fasta ALN $leaf" "coverage ALN $leaf" "validate ALN")
        for src in "$P" "$D"; do
            url="$U/${src#$TMP/}"
            kind=$([ -d "$src" ] && echo directory || echo pack)
            : >"$TMP/http.log"
            nsame=0
            for cmd in "${cmds[@]}"; do
                a=$("$BIN/hal" ${cmd//ALN/$src} 2>/dev/null | sed "s|$src|ALN|g"); b=$("$BIN/hal" ${cmd//ALN/$url} 2>/dev/null | sed "s|$url|ALN|g")
                if [ "$a" = "$b" ] && [ -n "$a" ]; then nsame=$((nsame + 1)); else echo "  FAIL hal ${cmd%% *} on the $kind: over HTTP and local differ"; fails=$((fails + 1)); fi
            done
            [ $nsame -eq ${#cmds[@]} ] && echo "  ok   $nsame commands on the $kind: the same output over HTTP as local" \
                "($(wc -l <"$TMP/http.log") range requests, $(awk '{s += $1} END {print s + 0}' "$TMP/http.log") bytes)"
        done
        refuses "a URL with nothing behind it is refused" "$BIN/hal" stats "$U/nope.hal"
    fi
    kill $httpServer 2>/dev/null; wait $httpServer 2>/dev/null; httpServer=
else
    echo "  skip (needs halStats and python3)"
fi

echo "blockViz (the browser's C interface) on format 3, against HDF5:"
if [ ! -x "$BIN/blockVizTest" ] || [ ! -x "$BIN/blockVizMaf" ] || [ ! -x "$BIN/halStats" ]; then
    echo "  skip (needs blockVizTest, blockVizMaf and halStats: build the blockViz and stats modules)"
else
    # Blocks are compared as aligned base pairs (with their bases, and the target bases in
    # target dupe lists), not by block boundaries, which follow HAL's segments.  Exact
    # where no canonical paralog is chosen.  Mapping down without dupes, and a
    # self-alignment's paralogs (reached through the root), follow HAL's stored canonical
    # pointers, arbitrary in halRandGen alignments (see hal liftover above): reported.
    # Map-back adjacencies are not yet on format 3, so both sides run without them.
    cat >"$TMP/bvcmp.py" <<'PYEOF'
import sys
def load(path, rev):
    pairs, bases, dupes = set(), set(), set()
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if f[0] == "block":
            q, ts, qs, n, st, tseq, qseq = f[1], int(f[2]), int(f[3]), int(f[4]), f[5], f[6], f[7]
            for i in range(n):
                # with the target reversed, '-' pairs the bases in the same direction
                qp = qs + i if (st == "+") != rev else qs + n - 1 - i
                pairs.add((ts + i, q, qp, st))
                if tseq: bases.add((ts + i, qp, tseq[i], qseq[i]))
        elif f[0] == "dupe":
            dupes.update(range(int(f[3]), int(f[3]) + int(f[4])))
    return pairs, bases, dupes
mode, x, y = sys.argv[1:4]
rev = len(sys.argv) > 4
a, b = load(x, rev), load(y, rev)
if mode == "same":
    print("same" if a == b and a[0] else "DIFFERENT")
else:
    print("%d of %d pairs as HDF5's" % (len(a[0] & b[0]), len(a[0])))
PYEOF
    bv() {   # bv OUT ALIGNMENT QUERY TARGET SEQUENCE START END [options]
        local out=$1; shift
        "$BIN/blockVizTest" "$@" --dump --noMapBack --numThreads 0 >"$out" 2>/dev/null
    }
    for bvseed in 1 7 23; do
        bvH="$TMP/r$bvseed.hdf5.hal"; bvF="$TMP/r$bvseed.hdf5"
        bvroot=$("$BIN/halStats" --root "$bvH")
        bvleaves=($("$BIN/halStats" "$bvH" | awk -F', ' 'NR>2 && NF>2 && $2==0 {print $1}'))
        bvl1=${bvleaves[0]}; bvl2=${bvleaves[${#bvleaves[@]}-1]}
        bvs1=$("$BIN/halStats" --sequenceStats "$bvl1" "$bvH" | awk -F', ' 'NR==2 {print $1}')
        bvsr=$("$BIN/halStats" --sequenceStats "$bvroot" "$bvH" | awk -F', ' 'NR==2 {print $1}')
        "$BIN/blockVizTest" "$bvH" "$bvl2" "$bvl1" "$bvs1" 100 400 --info >"$TMP/bvi.h" 2>/dev/null
        "$BIN/blockVizTest" "$bvF" "$bvl2" "$bvl1" "$bvs1" 100 400 --info >"$TMP/bvi.f" 2>/dev/null
        check "seed $bvseed: species, chromosomes, coalescence limits, metadata and DNA as HDF5's" \
            bash -c "grep -q '^dna' '$TMP/bvi.f' && cmp '$TMP/bvi.h' '$TMP/bvi.f'"
        bvnsame=0; bvncase=0
        while IFS='|' read -r bvq bvt bvseq bvrange bvopts; do
            [ -z "$bvq" ] && continue
            bvncase=$((bvncase + 1))
            bv "$TMP/bv.h" "$bvH" $bvq $bvt $bvseq $bvrange $bvopts; bv "$TMP/bv.f" "$bvF" $bvq $bvt $bvseq $bvrange $bvopts
            bvr=$(python3 "$TMP/bvcmp.py" same "$TMP/bv.h" "$TMP/bv.f" $(case "$bvopts" in *tReversed*) echo rev;; esac))
            if [ "$bvr" = same ]; then bvnsame=$((bvnsame + 1)); else echo "  FAIL seed $bvseed: $bvq on $bvt $bvrange $bvopts: $bvr"; fails=$((fails + 1)); fi
        done <<EOF
$bvl2|$bvl1|$bvs1|0 0|--dupMode query --doSeq
$bvl2|$bvl1|$bvs1|0 0|--dupMode target
$bvl2|$bvl1|$bvs1|1000 6000|--dupMode target --doSeq
$bvroot|$bvl1|$bvs1|0 0|--dupMode none --doSeq
$bvroot|$bvl1|$bvs1|0 0|--dupMode none --tReversed
$bvroot|$bvl1|$bvs1|0 0|--dupMode target
$bvl1|$bvroot|$bvsr|0 0|--dupMode target
$bvl1|$bvl1|$bvs1|0 0|--dupMode none --doSeq
EOF
        [ $bvnsame -eq $bvncase ] && echo "  ok   seed $bvseed: $bvncase block queries give HDF5's aligned bases, sequence and target dupes"
        bvreport=""
        for bvc in "$bvl2 $bvl1 $bvs1 0 0 --dupMode none" "$bvl1 $bvl1 $bvs1 0 0 --dupMode target" "$bvl2 $bvl1 $bvs1 0 0 --dupMode target --coalescenceLimit $bvroot"; do
            bv "$TMP/bv.h" "$bvH" $bvc; bv "$TMP/bv.f" "$bvF" $bvc
            bvreport="$bvreport; ${bvc#* * * 0 0 }: $(python3 "$TMP/bvcmp.py" report "$TMP/bv.f" "$TMP/bv.h")"
        done
        echo "       (canonical paralogs, reported${bvreport})"
    done
    check "threads: 8 threads on one format 3 handle get the serial blocks" \
        "$BIN/blockVizTest" "$bvF" "$bvl2" "$bvl1" "$bvs1" 0 0 --dupMode target --doSeq --noMapBack --numThreads 8
    check "halGetMaf on format 3 says it is not yet available" \
        bash -c "'$BIN/blockVizMaf' '$bvF' '$bvl2' '$bvl1' '$bvs1' 0 1000 2>&1 | grep -q 'not yet available for a HAL format 3'"
    refuses "a missing genome is refused" "$BIN/blockVizTest" "$bvF" nope "$bvl1" "$bvs1" 0 1000 --numThreads 0
    # halRandGen genomes have no metadata: give one some
    "$BIN/hal" update "$bvF" "$TMP/bvmeta.hal" --genomeMeta "$bvl1:browser=yes" --genomeMeta "$bvl1:assembly=x y" >/dev/null 2>&1
    check "genome metadata, sorted by key" bash -c "'$BIN/blockVizTest' '$TMP/bvmeta.hal' '$bvl2' '$bvl1' '$bvs1' 0 10 --info 2>/dev/null | grep '^meta' | diff - <(printf 'meta\tassembly\tx y\nmeta\tbrowser\tyes\n')"
fi

echo "hal update:"
P="$TMP/r7.pack.hal"
root=$("$BIN/hal" stats "$P" --root)
kids=($("$BIN/hal" stats "$P" --children "$root"))
mid="${kids[0]}"
for c in "${kids[@]}"; do [ -n "$("$BIN/hal" stats "$P" --children "$c")" ] && { mid=$c; break; }; done
grand=($("$BIN/hal" stats "$P" --children "$mid"))
prunes=""; for c in "${grand[@]}"; do prunes="$prunes --prune $c"; done
"$BIN/hal" update "$P" "$TMP/u.top.hal" $prunes >/dev/null 2>&1
"$BIN/hal" update "$P" "$TMP/u.sub.hal" --extract "$mid" >/dev/null 2>&1
"$BIN/hal" update "$TMP/u.top.hal" "$TMP/u.joined.hal" --graft "$TMP/u.sub.hal" >/dev/null 2>&1
rm -rf "$TMP/u1" "$TMP/u2"; "$BIN/hal" unpack "$P" "$TMP/u1" >/dev/null 2>&1; "$BIN/hal" unpack "$TMP/u.joined.hal" "$TMP/u2" >/dev/null 2>&1
check "split at $mid (prune below it / extract it) and graft back: every file as it was" diff -r "$TMP/u1" "$TMP/u2"
check "the extracted subtree validates" "$BIN/hal" validate "$TMP/u.sub.hal"
leaves=($("$BIN/hal" stats "$P" --genomes))
l1=""; l2=""
for g in "${leaves[@]}"; do
    if [ -z "$("$BIN/hal" stats "$P" --children "$g")" ]; then [ -z "$l1" ] && l1=$g || l2=$g; fi
done
check "--keep $l1,$l2: the spanning tree, valid" \
    sh -c "'$BIN/hal' update '$P' '$TMP/u.keep.hal' --keep $l1,$l2 >/dev/null 2>&1 && '$BIN/hal' validate '$TMP/u.keep.hal'"
cp "$P" "$TMP/u.ip.hal"
"$BIN/hal" update --inPlace "$TMP/u.ip.hal" --remove "$l2" --rename "$mid=RenamedAnc" >/dev/null 2>&1
"$BIN/hal" update "$P" "$TMP/u.new.hal" --remove "$l2" --rename "$mid=RenamedAnc" >/dev/null 2>&1
rm -rf "$TMP/u1" "$TMP/u2"; "$BIN/hal" unpack "$TMP/u.ip.hal" "$TMP/u1" >/dev/null 2>&1; "$BIN/hal" unpack "$TMP/u.new.hal" "$TMP/u2" >/dev/null 2>&1
check "--inPlace (remove + rename, one transaction) gives what a new file gets, and validates" \
    sh -c "diff -r '$TMP/u1' '$TMP/u2' && '$BIN/hal' validate '$TMP/u.ip.hal'"
check "the input is untouched by an update to a new file" cmp "$P" "$TMP/r7.packed.hal"
# a cycle of renames in place: each member must end up under its new name, not a name
# another genome has taken already
cp "$P" "$TMP/u.swap.hal"; rm -rf "$TMP/u1" "$TMP/u2"; cp -r "$D" "$TMP/u2"
swap="--rename $l1=T --rename $l2=$l1 --rename T=$l2"
"$BIN/hal" update --inPlace "$TMP/u.swap.hal" $swap >/dev/null 2>&1
"$BIN/hal" update --inPlace "$TMP/u2" $swap >/dev/null 2>&1
"$BIN/hal" unpack "$TMP/u.swap.hal" "$TMP/u1" >/dev/null 2>&1
check "--inPlace swap of two names: valid, and the single file equals the directory (whose copies take new names)" \
    sh -c "'$BIN/hal' validate '$TMP/u.swap.hal' && '$BIN/hal' validate '$TMP/u2' >/dev/null && sed 's/~[0-9]*\\././g' '$TMP/u2/manifest' | cmp -s - '$TMP/u1/manifest'"
refuses "removing an ancestor but not its children is refused" "$BIN/hal" update "$P" "$TMP/u.bad.hal" --remove "$mid"
check "... and writes nothing" test ! -e "$TMP/u.bad.hal"
refuses "grafting genomes that are already there is refused" "$BIN/hal" update "$P" "$TMP/u.bad.hal" --graft "$TMP/u.sub.hal"
refuses "replacing a genome with another alignment's root is refused" "$BIN/hal" update "$P" "$TMP/u.bad.hal" --replace "$TMP/u.sub.hal:$mid"
# --removeDupes: of the branch above a genome with duplications, only the canonical copy
# of each parent base stays aligned -- exactly the bases liftover --noDupes reaches from
# the parent's whole sequences on the input; afterwards liftover reaches the same with
# and without --noDupes; every other genome's files are untouched.  (halRandGen's stored
# canonical pointers are arbitrary, so halRemoveDupes is no oracle here; it was compared
# on evolver.)
cat >"$TMP/posset.py" <<'PYEOF'
import sys
def bases(path):
    s = set()
    for line in open(path):
        f = line.split("\t")
        for p in range(int(f[1]), int(f[2])): s.add((f[0], p))
    return s
print("same" if bases(sys.argv[1]) == bases(sys.argv[2]) else "DIFFERENT")
PYEOF
dup=""
for g in "${leaves[@]}"; do
    p=$("$BIN/hal" stats "$P" --parent "$g")
    [ -z "$p" ] && continue
    "$BIN/hal" stats "$P" --bedSequences "$p" | cut -f1-3 >"$TMP/u.pseq.bed"
    "$BIN/hal" liftover "$P" "$p" "$TMP/u.pseq.bed" "$g" "$TMP/u.all.bed" 2>/dev/null
    "$BIN/hal" liftover "$P" "$p" "$TMP/u.pseq.bed" "$g" "$TMP/u.canon.bed" --noDupes 2>/dev/null
    if [ "$(awk '{n+=$3-$2} END{print n+0}' "$TMP/u.all.bed")" != "$(awk '{n+=$3-$2} END{print n+0}' "$TMP/u.canon.bed")" ]; then dup=$g; break; fi
done
if [ -z "$dup" ]; then
    echo "  FAIL no genome with duplications to test --removeDupes on"; fails=$((fails + 1))
else
    "$BIN/hal" update "$P" "$TMP/u.rd.hal" --removeDupes "$dup" >/dev/null 2>&1
    check "--removeDupes $dup: valid" "$BIN/hal" validate "$TMP/u.rd.hal"
    "$BIN/hal" stats "$TMP/u.rd.hal" --runs "$dup" | cut -f1-3 >"$TMP/u.kept.bed"
    check "... the bases still aligned are those liftover --noDupes reaches from $p" \
        sh -c "test \"\$(python3 '$TMP/posset.py' '$TMP/u.kept.bed' '$TMP/u.canon.bed')\" = same"
    "$BIN/hal" liftover "$TMP/u.rd.hal" "$p" "$TMP/u.pseq.bed" "$dup" "$TMP/u.all2.bed" 2>/dev/null
    "$BIN/hal" liftover "$TMP/u.rd.hal" "$p" "$TMP/u.pseq.bed" "$dup" "$TMP/u.canon2.bed" --noDupes 2>/dev/null
    check "... and afterwards liftover from $p reaches them with and without --noDupes" \
        sh -c "test \"\$(python3 '$TMP/posset.py' '$TMP/u.all2.bed' '$TMP/u.canon.bed')\" = same && test \"\$(python3 '$TMP/posset.py' '$TMP/u.canon2.bed' '$TMP/u.canon.bed')\" = same"
    rm -rf "$TMP/u1" "$TMP/u2"; "$BIN/hal" unpack "$P" "$TMP/u1" >/dev/null 2>&1; "$BIN/hal" unpack "$TMP/u.rd.hal" "$TMP/u2" >/dev/null 2>&1
    check "... every other file as it was" diff -r -x manifest -x "$dup.hgn" "$TMP/u1" "$TMP/u2"
    cp "$P" "$TMP/u.rdip.hal"
    "$BIN/hal" update --inPlace "$TMP/u.rdip.hal" --removeDupes "$dup" >/dev/null 2>&1
    rm -rf "$TMP/u1"; "$BIN/hal" unpack "$TMP/u.rdip.hal" "$TMP/u1" >/dev/null 2>&1
    check "... --inPlace gives what a new file gets" diff -r "$TMP/u1" "$TMP/u2"
fi
refuses "--removeDupes of the root is refused" "$BIN/hal" update "$P" "$TMP/u.bad.hal" --removeDupes "$root"
# metadata, against halSetMetadata on the HAL before conversion
if [ -x "$BIN/halSetMetadata" ]; then
    cp "$TMP/r7.hdf5.hal" "$TMP/u.meta.hdf5.hal"
    "$BIN/halSetMetadata" "$TMP/u.meta.hdf5.hal" aKey "a value" >/dev/null 2>&1
    "$BIN/halSetMetadata" "$TMP/u.meta.hdf5.hal" gKey "g value" --genome "$l1" >/dev/null 2>&1
    rm -rf "$TMP/u.meta3"; "$BIN/hal" convert "$TMP/u.meta.hdf5.hal" "$TMP/u.meta3" --directory >/dev/null 2>&1
    "$BIN/hal" update "$P" "$TMP/u.meta.hal" --meta "aKey=a value" --genomeMeta "$l1:gKey=g value" >/dev/null 2>&1
    check "--meta and --genomeMeta as halSetMetadata (and --genome) before conversion" \
        bash -c "'$BIN/hal' validate '$TMP/u.meta.hal' >/dev/null && cmp -s <('$BIN/hal' stats '$TMP/u.meta.hal' --metaData) <('$BIN/hal' stats '$TMP/u.meta3' --metaData) && cmp -s <('$BIN/hal' stats '$TMP/u.meta.hal' --genomeMetaData '$l1') <('$BIN/hal' stats '$TMP/u.meta3' --genomeMetaData '$l1')"
    rm -rf "$TMP/u1" "$TMP/u2"; "$BIN/hal" unpack "$P" "$TMP/u1" >/dev/null 2>&1; "$BIN/hal" unpack "$TMP/u.meta.hal" "$TMP/u2" >/dev/null 2>&1
    check "... every other file as it was" diff -r -x manifest -x "$l1.hgn" "$TMP/u1" "$TMP/u2"
fi
cp "$P" "$TMP/u.meta2.hal"
"$BIN/hal" update --inPlace "$TMP/u.meta2.hal" --meta $'tabbed=a\tb\\c' --genomeMeta "$l1:k=v" >/dev/null 2>&1
"$BIN/hal" stats "$TMP/u.meta2.hal" --metaData >"$TMP/u.meta2.txt" 2>/dev/null
check "--meta: a value with a tab and a backslash, in place, read back as it was" \
    sh -c "'$BIN/hal' validate '$TMP/u.meta2.hal' >/dev/null && python3 -c 'import sys; sys.exit(0 if \"tabbed\\ta\\tb\\\\c\" in open(sys.argv[1]).read().split(\"\\n\") else 1)' '$TMP/u.meta2.txt'"
"$BIN/hal" update --inPlace "$TMP/u.meta2.hal" --unsetMeta tabbed --unsetGenomeMeta "$l1:k" >/dev/null 2>&1
rm -rf "$TMP/u1" "$TMP/u2"; "$BIN/hal" unpack "$P" "$TMP/u1" >/dev/null 2>&1; "$BIN/hal" unpack "$TMP/u.meta2.hal" "$TMP/u2" >/dev/null 2>&1
check "--unsetMeta and --unsetGenomeMeta give back the alignment as it was" diff -r "$TMP/u1" "$TMP/u2"
refuses "--unsetMeta of a key the alignment does not have" "$BIN/hal" update "$P" "$TMP/u.bad.hal" --unsetMeta nosuchkey
refuses "--unsetGenomeMeta of a key the genome does not have" "$BIN/hal" update "$P" "$TMP/u.bad.hal" --unsetGenomeMeta "$l1:nosuchkey"
# --renameSequences, against halRenameSequences before conversion: the genome's file, its
# children's and its .2bit carry the new names, and nothing else changes
rq=$("$BIN/hal" stats "$P" --sequences "$mid" | cut -d, -f1)
printf '%s\trenamed.%s\n' "$rq" "$rq" >"$TMP/u.ren.tsv"
if [ -x "$BIN/halRenameSequences" ]; then
    cp "$TMP/r7.hdf5.hal" "$TMP/u.ren.hdf5.hal"
    "$BIN/halRenameSequences" "$TMP/u.ren.hdf5.hal" "$mid" "$TMP/u.ren.tsv" >/dev/null 2>&1
    rm -rf "$TMP/u.ren3"; "$BIN/hal" convert "$TMP/u.ren.hdf5.hal" "$TMP/u.ren3" --directory >/dev/null 2>&1
    "$BIN/hal" update "$P" "$TMP/u.ren.hal" --renameSequences "$mid:$TMP/u.ren.tsv" >/dev/null 2>&1
    rm -rf "$TMP/u1"; "$BIN/hal" unpack "$TMP/u.ren.hal" "$TMP/u1" >/dev/null 2>&1
    check "--renameSequences ($mid's $rq): every file as halRenameSequences and conversion give" \
        sh -c "'$BIN/hal' validate '$TMP/u.ren.hal' >/dev/null && diff -r '$TMP/u1/genomes' '$TMP/u.ren3/genomes'"
fi
"$BIN/hal" update "$P" "$TMP/u.ren.hal" --renameSequence "$mid:$rq=renamed.$rq" >/dev/null 2>&1
cp "$TMP/u.ren.hal" "$TMP/u.ren2.hal"
"$BIN/hal" update --inPlace "$TMP/u.ren2.hal" --renameSequence "$mid:renamed.$rq=$rq" >/dev/null 2>&1
rm -rf "$TMP/u1" "$TMP/u2"; "$BIN/hal" unpack "$P" "$TMP/u1" >/dev/null 2>&1; "$BIN/hal" unpack "$TMP/u.ren2.hal" "$TMP/u2" >/dev/null 2>&1
check "--renameSequence and back, in place: every file as it was" diff -r "$TMP/u1" "$TMP/u2"
refuses "--renameSequence of a sequence the genome does not have" "$BIN/hal" update "$P" "$TMP/u.bad.hal" --renameSequence "$mid:nosuchseq=x"
refuses "a new sequence name with a space is refused" "$BIN/hal" update "$P" "$TMP/u.bad.hal" --renameSequence "$mid:$rq=a b"
printf '%s\tcrlf.%s\r\n' "$rq" "$rq" >"$TMP/u.crlf.tsv"
"$BIN/hal" update "$P" "$TMP/u.crlf.hal" --renameSequences "$mid:$TMP/u.crlf.tsv" >/dev/null 2>&1
check "--renameSequences reads a CRLF file (the new name without the CR)" \
    sh -c "'$BIN/hal' stats '$TMP/u.crlf.hal' --sequences '$mid' | tr ',' '\n' | grep -qx 'crlf.$rq'"
# --inPlace on a directory commits by renaming the manifest: the files it rewrites go to
# names the old manifest does not use (G~2.hgn), so a failure at any step before leaves
# the directory as it was, and a later update clears what an interrupted one left
rm -rf "$TMP/u3" "$TMP/u3.orig" "$TMP/u3.update-tmp" "$TMP/u4"; cp -r "$D" "$TMP/u3.orig"; cp -r "$D" "$TMP/u3"
ren="$mid:$rq=renamed.$rq"
mkdir "$TMP/u3/manifest.partial"
refuses "--inPlace on a directory whose manifest cannot be written" "$BIN/hal" update --inPlace "$TMP/u3" --renameSequence "$ren"
rmdir "$TMP/u3/manifest.partial"
check "... leaves it as it was, and nothing behind" sh -c "diff -r '$TMP/u3' '$TMP/u3.orig' && test ! -e '$TMP/u3.update-tmp'"
if strace -f -o /dev/null true 2>/dev/null; then
    bad=""; okAt=0
    for n in $(seq 1 40); do
        rm -rf "$TMP/u3"; cp -r "$TMP/u3.orig" "$TMP/u3"
        if strace -f -o /dev/null -e trace=rename,renameat,renameat2 -e inject=rename,renameat,renameat2:error=EIO:when=$n \
            "$BIN/hal" update --inPlace "$TMP/u3" --renameSequence "$ren" >/dev/null 2>&1; then okAt=$n; break; fi
        { diff -r "$TMP/u3" "$TMP/u3.orig" >/dev/null && test ! -e "$TMP/u3.update-tmp"; } || bad="$bad $n"
    done
    check "... and so does a failure of any one of its $((okAt - 1)) renames (strace)" test -z "$bad" -a "$okAt" -gt 1
else
    echo "  (no strace: failing each rename is not tested)"
fi
rm -rf "$TMP/u3"; cp -r "$TMP/u3.orig" "$TMP/u3"
echo junk >"$TMP/u3/genomes/$mid~3.hgn"   # as an interrupted update can leave
"$BIN/hal" update --inPlace "$TMP/u3" --renameSequence "$ren" >/dev/null 2>&1
"$BIN/hal" unpack "$TMP/u.ren.hal" "$TMP/u4" >/dev/null 2>&1
check "... once done: valid, nothing left over, rewritten files under new names, else the new file's manifest" \
    bash -c "'$BIN/hal' validate '$TMP/u3' >/dev/null && ls '$TMP/u3/genomes' | grep -q '~2\\.' && ! ls '$TMP/u3/genomes' | grep -q '~3\\.' && sed 's/~[0-9]*\\././g' '$TMP/u3/manifest' | cmp -s - '$TMP/u4/manifest'"
"$BIN/hal" update --inPlace "$TMP/u3" --renameSequence "$mid:renamed.$rq=$rq" >/dev/null 2>&1
check "... and renamed back, every file as it was, under its own name" diff -r "$TMP/u3" "$TMP/u3.orig"

echo "ancestral likelihoods:"
# Independent check: in a hal maf column where every genome has at most one row, the
# column's tree is the genome tree, so Felsenstein's pruning over the leaf rows gives
# the reference's exact subtree likelihoods, and an up-and-down pass every ancestor
# row's exact posterior.  hal stores values rounded to 0.1 decade and builds each level
# from its children's stored values, so it must agree closely (KL), and its most
# probable base must be the exact one wherever that leads by more than 1.35x.
cat >"$TMP/felsenstein.py" <<'PYEOF'
import math, re, sys
mode, newick, maf = sys.argv[1], sys.argv[2], sys.argv[3]
tables = dict(zip(sys.argv[4::2], sys.argv[5::2]))     # genome -> hal fasta --likelihoods table
def parse(s):                                           # Newick -> children, branch lengths, root
    kids, parent, blen, stack, cur, pending = {}, {}, {}, [], None, []
    for t in re.findall(r"[(),;]|:[^,();]+|[^:,();]+", s):
        if t == "(": stack.append([])
        elif t == ")": pending = stack.pop()
        elif t in ",;": pass
        elif t.startswith(":"): blen[cur] = float(t[1:])
        else:
            cur = t; kids[cur] = pending
            for c in pending: parent[c] = cur
            pending = []
            if stack: stack[-1].append(cur)
    return kids, blen, [g for g in kids if g not in parent][0]
kids, blen, root = parse(open(newick).read().strip())
IDX = {"A": 0, "C": 1, "G": 2, "T": 3}
def norm(v):
    s = sum(v); return [x / s for x in v] if s > 0 else [0.25] * 4
def load(path):
    t = {}
    for line in open(path):
        if line.startswith("#"): continue
        f = line.split("\t"); t[(f[0], int(f[1]))] = [float(x) for x in f[3:7]]
    return t
ours = {g: load(p) for g, p in tables.items()}
def comp(v): return [v[3], v[2], v[1], v[0]]
def msg(c, col, L):          # product over c's copies of sum_b P(b | a) L_copy(b), over a
    e = math.exp(-4 * blen[c] / 3); same, other = 0.25 + 0.75 * e, 0.25 - 0.25 * e
    if kids[c]:
        l = L[c]; s = sum(l); return [other * s + (same - other) * l[a] for a in range(4)]
    v = [1.0] * 4
    for row in col.get(c, []):                          # every copy of a leaf: evidence
        if row[0] in IDX:
            x = IDX[row[0]]; v = [v[a] * (same if a == x else other) for a in range(4)]
    return v
def up(g, col, L):
    v = [1.0] * 4
    for c in kids[g]:
        if kids[c]: up(c, col, L)
        m = msg(c, col, L); v = [v[a] * m[a] for a in range(4)]
    L[g] = norm(v)
def down(g, U, L, out, col):
    out[g] = norm([L[g][a] * U[a] for a in range(4)])
    for c in kids[g]:
        if not kids[c]: continue
        rest = list(U)
        for s in kids[g]:
            if s != c: m = msg(s, col, L); rest = [rest[a] * m[a] for a in range(4)]
        e = math.exp(-4 * blen[c] / 3); same, other = 0.25 + 0.75 * e, 0.25 - 0.25 * e
        down(c, norm([sum(rest[a] * (same if a == b else other) for a in range(4)) for b in range(4)]), L, out, col)
kl, n, flips, clear = 0.0, 0, 0, 0
def compare(exact, mine):
    global kl, n, flips, clear
    mine = norm(mine)
    kl += sum(e * (math.log2(max(e, 1e-300)) - math.log2(max(m, 1e-12))) for e, m in zip(exact, mine)); n += 1
    se = sorted(exact)
    if max(range(4), key=lambda a: exact[a]) != max(range(4), key=lambda a: mine[a]) and se[3] > se[2]:
        flips += 1
        if se[3] > 1.35 * se[2]: clear += 1
def columns(block):          # per column, genome -> its rows' (base, seq, strand, forward pos)
    for i in range(len(block[0][5])):
        col, bad = {}, False
        for name, start, size, strand, srclen, text, g, pos in block:
            if text[i] == "-": continue
            col.setdefault(g, []).append((text[i].upper(), name.split(".", 1)[1], strand, pos[i]))
            if kids.get(g) and len(col[g]) > 1: bad = True; break   # an ancestor twice: no tree
        if not bad: yield col
def flush(block):
    if not block: return
    for r in block:
        name, start, size, strand, srclen, text = r[:6]; pos, p = [], start
        for ch in text:
            pos.append(p if strand == "+" else srclen - 1 - p)
            if ch != "-": p += 1
        r.extend([name.split(".", 1)[0], pos])
    for col in columns(block):
        L = {}
        if mode == "subtree":
            g = block[0][6]; b, seq, strand, p = col[g][0]
            up(g, col, L)
            compare(L[g], ours[g][(seq, p)])
        elif root in col:
            up(root, col, L); out = {}
            down(root, [0.25] * 4, L, out, col)
            for g, rows in col.items():
                if g not in ours: continue
                b, seq, strand, p = rows[0]; mine = ours[g][(seq, p)]
                compare(out[g], mine if strand == "+" else comp(mine))
block = []
for line in open(maf):
    if line.startswith("a"): flush(block); block = []
    elif line.startswith("s"):
        f = line.split(); block.append([f[1], int(f[2]), int(f[3]), f[4], int(f[5]), f[6]])
flush(block)
print(f"{n} vectors: mean KL {kl / max(n, 1):.2e} bits, top base differs at {flips}, with a lead over 1.35x at {clear}")
sys.exit(0 if n > 200 and kl / n < 1e-2 and clear == 0 else 1)
PYEOF
# halRandGen's branches all have length 0, which would make every base certain: give
# them lengths from 0.01 to 0.3 first
bl=""; i=0
for g in $("$BIN/hal" stats "$TMP/r7.pack.hal" --genomes); do
    [ "$g" = "$("$BIN/hal" stats "$TMP/r7.pack.hal" --root)" ] && continue
    bl="$bl --branchLength $g=$(awk -v i=$i 'BEGIN {printf "%.3f", 0.01 + (i * 37 % 30) / 100}')"; i=$((i + 1))
done
"$BIN/hal" update "$TMP/r7.pack.hal" "$TMP/lb.hal" $bl >/dev/null 2>&1
P="$TMP/lb.hal"
"$BIN/hal" likelihoods "$P" "$TMP/l1.hal" >/dev/null 2>&1
"$BIN/hal" likelihoods "$P" "$TMP/l3.hal" --threads 3 >/dev/null 2>&1
check "hal likelihoods: a valid alignment, the same for any number of threads" \
    sh -c "'$BIN/hal' validate '$TMP/l1.hal' && cmp '$TMP/l1.hal' '$TMP/l3.hal'"
"$BIN/hal" stats "$P" --tree >"$TMP/tree.nwk"
ancs=$(for g in $("$BIN/hal" stats "$P" --genomes); do [ -n "$("$BIN/hal" stats "$P" --children "$g")" ] && echo "$g"; done)
tabs=""; for g in $ancs; do "$BIN/hal" fasta "$TMP/l1.hal" "$g" --likelihoods >"$TMP/$g.lik"; tabs="$tabs $g $TMP/$g.lik"; done
nanc=0
for g in $ancs; do
    "$BIN/hal" maf "$P" "$TMP/a.maf" --refGenome "$g" --rootGenome "$g" --joinGap 0 2>/dev/null
    python3 "$TMP/felsenstein.py" subtree "$TMP/tree.nwk" "$TMP/a.maf" $tabs >"$TMP/f.out" && nanc=$((nanc + 1)) || { echo "  FAIL $g: $(cat "$TMP/f.out")"; fails=$((fails + 1)); }
done
echo "  ok   subtree likelihoods of $nanc ancestors agree with Felsenstein's pruning over hal maf columns"
"$BIN/hal" posteriors "$TMP/l1.hal" "$TMP/p1.hal" >/dev/null 2>&1
check "hal posteriors: a valid alignment" "$BIN/hal" validate "$TMP/p1.hal"
tabs=""; for g in $ancs; do "$BIN/hal" fasta "$TMP/p1.hal" "$g" --likelihoods >"$TMP/$g.post"; tabs="$tabs $g $TMP/$g.post"; done
"$BIN/hal" maf "$P" "$TMP/r.maf" --joinGap 0 2>/dev/null
check "posteriors agree with an up-and-down pass over the root's hal maf columns: $(python3 "$TMP/felsenstein.py" posterior "$TMP/tree.nwk" "$TMP/r.maf" $tabs)" \
    python3 "$TMP/felsenstein.py" posterior "$TMP/tree.nwk" "$TMP/r.maf" $tabs
check "each ancestral base is its posterior's most probable (the table's base column)" \
    sh -c "cat $(for g in $ancs; do printf "'%s' " "$TMP/$g.post"; done) | awk -F'\t' '!/^#/ {m=\$4; b=\"A\"; if (\$5>m) {m=\$5; b=\"C\"} if (\$6>m) {m=\$6; b=\"G\"} if (\$7>m) {m=\$7; b=\"T\"} if (toupper(\$3) != b && m > 0.26) {v=0; for (i=4;i<=7;i++) if (\$i==m) v++; if (v==1) bad++}} END {exit bad>0}'"
refuses "hal posteriors needs subtree likelihoods first" "$BIN/hal" posteriors "$P" "$TMP/p.bad.hal"
refuses "... and posteriors are not subtree likelihoods" "$BIN/hal" posteriors "$TMP/p1.hal" "$TMP/p.bad.hal"
# the likelihoods go with their genomes: split, graft back, every file as it was
"$BIN/hal" update "$TMP/l1.hal" "$TMP/lt.hal" $prunes >/dev/null 2>&1
"$BIN/hal" update "$TMP/l1.hal" "$TMP/ls.hal" --extract "$mid" >/dev/null 2>&1
"$BIN/hal" update "$TMP/lt.hal" "$TMP/lj.hal" --graft "$TMP/ls.hal" >/dev/null 2>&1
rm -rf "$TMP/u1" "$TMP/u2"; "$BIN/hal" unpack "$TMP/l1.hal" "$TMP/u1" >/dev/null 2>&1; "$BIN/hal" unpack "$TMP/lj.hal" "$TMP/u2" >/dev/null 2>&1
check "split and graft back with likelihoods: every file as it was" diff -r "$TMP/u1" "$TMP/u2"
check "pruning below an ancestor notes that its subtree likelihoods are out of date" \
    sh -c "'$BIN/hal' update '$TMP/l1.hal' '$TMP/ln.hal' $prunes 2>&1 | grep -q 'subtree likelihoods of $mid are out of date'"
cp "$TMP/l1.hal" "$TMP/lr.hal"
check "renaming in place renames the likelihoods too (no copy)" \
    sh -c "'$BIN/hal' update --inPlace '$TMP/lr.hal' --rename $mid=RenamedAnc >/dev/null 2>&1 && '$BIN/hal' validate '$TMP/lr.hal' >/dev/null && '$BIN/hal' ls '$TMP/lr.hal' | grep -q 'RenamedAnc.hlk'"
rq=$("$BIN/hal" stats "$TMP/l1.hal" --sequences "$mid" | cut -d, -f1)
"$BIN/hal" update "$TMP/l1.hal" "$TMP/lq.hal" --renameSequence "$mid:$rq=renamed.$rq" >/dev/null 2>&1
"$BIN/hal" update "$TMP/lq.hal" "$TMP/lq2.hal" --renameSequence "$mid:renamed.$rq=$rq" >/dev/null 2>&1
rm -rf "$TMP/u1" "$TMP/u2"; "$BIN/hal" unpack "$TMP/l1.hal" "$TMP/u1" >/dev/null 2>&1; "$BIN/hal" unpack "$TMP/lq2.hal" "$TMP/u2" >/dev/null 2>&1
check "renaming $mid's sequence renames it in its likelihoods (valid), and back gives every file as it was" \
    sh -c "'$BIN/hal' validate '$TMP/lq.hal' >/dev/null && '$BIN/hal' fasta '$TMP/lq.hal' '$mid' --likelihoods | grep -q '^renamed\\.' && diff -r '$TMP/u1' '$TMP/u2'"
rm -rf "$TMP/ld"; "$BIN/hal" unpack "$TMP/l1.hal" "$TMP/ld" >/dev/null 2>&1
lik=$(ls "$TMP/ld/genomes/"*.hlk | head -1)
printf '\x55' | dd of="$lik" bs=1 seek=200 conv=notrunc 2>/dev/null
refuses "hal validate catches a damaged likelihood file (even with --noCrc)" "$BIN/hal" validate "$TMP/ld" --noCrc
rm "$lik"
refuses "... and a missing one" "$BIN/hal" validate "$TMP/ld"

echo "the public API (inc/hal3/):"
# a program that includes only hal3/hal3.h, built with no liftmap, twobit64 or HAL
# header on the include path (so the public headers expose none) and linked without
# libHal or HDF5
ROOT=$(cd "$BIN/.." && pwd)
cat >"$TMP/api.cpp" <<'CPPEOF'
#include "hal3/hal3.h"
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
using namespace hal3::api;
int run(char **argv) {
    auto aln = Alignment::open(argv[1]);
    std::string what = argv[2];
    if (what == "genomes") {   /* name, parent, length, sequences; every sequence's table entry */
        for (const Genome *g : aln->genomes()) {
            printf("%s\t%s\t%lld\t%lld\n", g->name().c_str(), g->parent() ? g->parent()->name().c_str() : "-",
                   (long long)g->length(), (long long)g->numSequences());
            int64_t at = 0;
            for (uint32_t i = 0; i < (uint32_t)g->numSequences(); i++) {
                if (g->sequenceStart(i) != at || g->findSequence(g->sequenceName(i)) != (int64_t)i) return 1;
                if (g->sequenceLength(i) > 0 && (g->sequenceAt(at) != i || g->sequenceAt(at + g->sequenceLength(i) - 1) != i)) return 1;
                at += g->sequenceLength(i);
            }
            if (at != g->length()) return 1;
        }
        return aln->root() == aln->genomes()[0] && aln->genome("no such genome") == nullptr ? 0 : 1;
    }
    const Genome *src = aln->genome(argv[3]), *tgt = aln->genome(argv[4]);
    if (what == "lift") {      /* BED on stdin, one interval per line, lifted: BED3 of the pieces (argv[6]: a coalescence limit) */
        Lifter lifter(aln);
        std::vector<LiftPiece> pieces;
        const Genome *limit = argv[6] ? aln->genome(argv[6]) : nullptr;
        char name[1024];
        long long s, e;
        while (scanf("%1023s %lld %lld%*[^\n]", name, &s, &e) == 3) {
            lifter.lift(src, (uint32_t)src->findSequence(name), s, e, tgt, strcmp(argv[5], "1") == 0, pieces, limit);
            for (const LiftPiece &p : pieces)
                printf("%s\t%lld\t%lld\n", tgt->sequenceName(p.tgtSeq).c_str(), (long long)p.tgtStart, (long long)(p.tgtStart + p.length));
        }
        return 0;
    }
    if (what == "dna") {       /* bases [argv[5], argv[6]) of sequence argv[4] of src, as hal fasta --upper */
        DnaReader dna(aln);
        std::string b;
        uint32_t q = (uint32_t)src->findSequence(argv[4]);
        dna.fetch(src, q, atoll(argv[5]), atoll(argv[6]), b, true);
        printf(">%s\n", argv[4]);
        for (size_t i = 0; i < b.size(); i += 80) printf("%s\n", b.substr(i, 80).c_str());
        return 0;
    }
    if (what == "runs") {      /* the branch above src, as hal stats --runs */
        BranchReader br(aln);
        br.scan(src, [&](const Run &r) {
            printf("%s\t%lld\t%lld\t%s:%lld\t0\t%c\n", src->sequenceName(r.childSeq).c_str(), (long long)r.childStart,
                   (long long)(r.childStart + r.length), src->parent()->sequenceName(r.parentSeq).c_str(),
                   (long long)r.parentStart, r.reversed ? '-' : '+');
        });
        return 0;
    }
    if (what == "branchcheck") {   /* byParent (all copies, canonical) and parentOf against the scan */
        BranchReader br(aln);
        std::vector<Run> all;
        br.scan(src, [&](const Run &r) { all.push_back(r); });
        const Genome *par = src->parent();
        srand(3);
        for (int t = 0; t < 200; t++) {
            uint32_t q = (uint32_t)(rand() % par->numSequences());
            int64_t len = par->sequenceLength(q);
            if (len < 2) continue;
            int64_t lo = rand() % len, hi = std::min(len, lo + 1 + rand() % 500);
            /* every copy of every parent base in [lo, hi), from the scan: base -> child coordinates */
            std::map<int64_t, std::vector<std::pair<int64_t, int64_t>>> want;   /* parent pos -> (genome coord, child pos) */
            for (const Run &r : all) {
                if (r.parentSeq != q) continue;
                for (int64_t i = 0; i < r.length; i++) {
                    int64_t pp = r.parentStart + i;
                    if (pp < lo || pp >= hi) continue;
                    int64_t cp = r.reversed ? r.childStart + r.length - 1 - i : r.childStart + i;
                    want[pp].push_back({src->sequenceStart(r.childSeq) + cp, cp});
                }
            }
            for (int d = 1; d >= 0; d--) {
                std::vector<Run> got;
                br.byParent(src, q, lo, hi, d == 1, got);
                std::map<int64_t, std::vector<int64_t>> have;   /* parent pos -> genome coords */
                for (const Run &r : got)
                    for (int64_t i = 0; i < r.length; i++) {
                        int64_t pp = r.parentStart + i, cp = r.reversed ? r.childStart + r.length - 1 - i : r.childStart + i;
                        if (pp < lo || pp >= hi) return 1;
                        have[pp].push_back(src->sequenceStart(r.childSeq) + cp);
                    }
                if (have.size() != want.size()) return 1;
                for (auto &w : want) {
                    std::vector<int64_t> h = have[w.first], x;
                    for (auto &c : w.second) x.push_back(c.first);
                    std::sort(h.begin(), h.end());
                    std::sort(x.begin(), x.end());
                    if (d == 1 ? h != x : (h.size() != 1 || h[0] != x[0])) return 1;   /* canonical: the smallest */
                }
            }
        }
        for (int t = 0; t < 200 && !all.empty(); t++) {   /* parentOf: a base inside a run, and one outside every run */
            const Run &r = all[rand() % all.size()];
            int64_t i = rand() % r.length, pp;
            uint32_t ps;
            bool rv;
            if (!br.parentOf(src, r.childSeq, r.childStart + i, ps, pp, rv) || ps != r.parentSeq || rv != r.reversed ||
                pp != (r.reversed ? r.parentStart + r.length - 1 - i : r.parentStart + i))
                return 1;
        }
        return 0;
    }
    if (what == "walk") {      /* bases of every printed genome for [s, e) of sequence argv[4] of src */
        ReferenceWalk walk(aln, src);
        std::map<const Genome *, std::vector<LiftPiece>> pieces;
        walk.lift((uint32_t)src->findSequence(argv[4]), {{atoll(argv[5]), atoll(argv[6])}}, pieces);
        long long n = 0;
        for (auto &gp : pieces)
            for (const LiftPiece &p : gp.second) n += p.length;
        printf("%lld\n", n);
        return 0;
    }
    return 2;
}
int main(int, char **argv) {
    try {
        return run(argv);
    } catch (Error &e) {
        fprintf(stderr, "error (kind %d): %s\n", (int)e.kind(), e.what());
    } catch (std::exception &e) {
        fprintf(stderr, "error: %s\n", e.what());
    }
    return 1;
}
CPPEOF
# liftmap and twobit64 as the build found them: the submodules, or sibling checkouts
LM="$ROOT/submodules/liftmap"; [ -f "$LM/libliftmap.a" ] || LM="$ROOT/../liftmap"
TB="$ROOT/submodules/twobit64"; [ -f "$TB/libtwobit64.a" ] || TB="$ROOT/../twobit64"
curl=$(nm "$LM/libliftmap.a" 2>/dev/null | grep -q ' U curl_easy_init' && echo -lcurl)
check "a program using only hal3/hal3.h builds, without liftmap, twobit64 or HAL headers or libHal" \
    ${CXX:-g++} -std=c++11 -O1 -I"$ROOT/format3/inc" "$TMP/api.cpp" -o "$TMP/api" \
    "$ROOT/lib/libHal3.a" "$TB/libtwobit64.a" "$LM/libliftmap.a" -lz -lpthread $curl
A="$TMP/r7.hdf5"
check "genomes, tree, lengths and sequence tables as hal stats" \
    sh -c "'$TMP/api' '$A' genomes >'$TMP/api.g' && '$BIN/hal' stats '$A' | sed -n '/^GenomeName/,\$p' | tail -n +2 | awk -F', ' 'NF > 1 {print \$1\"\t\"\$3\"\t\"\$4}' >'$TMP/api.s' && cut -f1,3,4 '$TMP/api.g' | cmp -s - '$TMP/api.s'"
cat >"$TMP/bases.py" <<'PYEOF'
import sys, collections
def bases(path):
    c = collections.Counter()
    for line in open(path):
        f = line.split()
        for p in range(int(f[1]), int(f[2])): c[(f[0], p)] += 1
    return c
print("same" if bases(sys.argv[1]) == bases(sys.argv[2]) else "DIFFERENT")
PYEOF
genomes=($("$BIN/hal" stats "$A" --genomes))
nl=0; bad=0
for src in "${genomes[@]:1:3}"; do
    "$BIN/hal" stats "$A" --chromSizes "$src" | awk 'BEGIN{srand(5)} $2>100 {for (i=0;i<5;i++){s=int(rand()*($2-100)); printf "%s\t%d\t%d\n", $1, s, s+1+int(rand()*99)}}' >"$TMP/api.bed"
    for tgt in "${genomes[@]}"; do
        [ "$src" = "$tgt" ] && continue
        for d in 1 0; do
            "$TMP/api" "$A" lift "$src" "$tgt" $d <"$TMP/api.bed" >"$TMP/api.out"
            "$BIN/hal" liftover "$A" "$src" "$TMP/api.bed" "$tgt" "$TMP/api.ref" $([ $d = 0 ] && echo --noDupes) 2>/dev/null
            nl=$((nl + 1)); [ "$(python3 "$TMP/bases.py" "$TMP/api.out" "$TMP/api.ref")" = same ] || bad=$((bad + 1))
        done
    done
done
check "Lifter: the bases hal liftover gives, $nl source/target/copy-rule runs" test $bad -eq 0
root=$("$BIN/hal" stats "$A" --root)
nl=0; bad=0
for src in "${genomes[@]:1:3}"; do
    "$BIN/hal" stats "$A" --chromSizes "$src" | awk 'BEGIN{srand(5)} $2>100 {for (i=0;i<5;i++){s=int(rand()*($2-100)); printf "%s\t%d\t%d\n", $1, s, s+1+int(rand()*99)}}' >"$TMP/api.bed"
    for tgt in "${genomes[@]}"; do
        [ "$src" = "$tgt" ] && continue
        "$TMP/api" "$A" lift "$src" "$tgt" 1 "$root" <"$TMP/api.bed" >"$TMP/api.out"
        "$BIN/hal" liftover "$A" "$src" "$TMP/api.bed" "$tgt" "$TMP/api.ref" --coalescenceLimit "$root" 2>/dev/null
        nl=$((nl + 1)); [ "$(python3 "$TMP/bases.py" "$TMP/api.out" "$TMP/api.ref")" = same ] || bad=$((bad + 1))
    done
done
check "Lifter with a coalescence limit: the bases hal liftover gives, $nl runs" test $bad -eq 0
"$BIN/hal" stats "$A" --chromSizes "${genomes[1]}" | awk '{print $1"\t0\t10"}' >"$TMP/api1.bed"
check "Lifter takes the root as a coalescence limit" "$TMP/api" "$A" lift "${genomes[1]}" "$root" 1 "$root" <"$TMP/api1.bed"
refuses "Lifter refuses a coalescence limit below the common ancestor" \
    "$TMP/api" "$A" lift "${genomes[1]}" "$root" 1 "${genomes[1]}" <"$TMP/api1.bed"
leaf=$("$BIN/hal" stats "$A" | sed -n '/^GenomeName/,$p' | awk -F', ' '$2==0 {print $1; exit}')
seq=$("$BIN/hal" stats "$A" --chromSizes "$leaf" | sort -k2,2nr | head -1 | cut -f1)
check "ReferenceWalk: as many bases as hal maf --joinGap 0 aligns ($leaf $seq:100-2100)" \
    sh -c "test \"\$('$TMP/api' '$A' walk '$leaf' '$seq' 100 2100)\" = \"\$('$BIN/hal' maf '$A' /dev/null --refGenome '$leaf' --refSequence '$seq' --start 100 --length 2000 --joinGap 0 2>&1 | sed -n 's/.* rows, \([0-9]*\) aligned bases.*/\1/p')\""
refuses "Lifter refuses an interval outside the sequence" "$TMP/api" "$A" lift "$leaf" "$leaf" 1 <<<"$seq 0 999999999"
check "DnaReader: the bases hal fasta gives ($leaf $seq:50-3050)" \
    bash -c "cmp <('$TMP/api' '$A' dna '$leaf' '$seq' 50 3050) <('$BIN/hal' fasta '$A' '$leaf' --sequence '$seq' --start 50 --length 3000 --upper)"
nb=0; bad=0
for g in "${genomes[@]:1}"; do
    nb=$((nb + 1))
    bash -c "cmp -s <('$TMP/api' '$A' runs '$g' x) <('$BIN/hal' stats '$A' --runs '$g')" || bad=$((bad + 1))
    "$TMP/api" "$A" branchcheck "$g" x >/dev/null 2>&1 || bad=$((bad + 1))
done
check "BranchReader: scan as hal stats --runs; byParent (every copy, canonical) and parentOf as the scan implies ($nb branches)" test $bad -eq 0

echo "writing (hal3/hal3Writer.h) and hal merge:"
cat >"$TMP/w.cpp" <<'CPPEOF'
#include "hal3/hal3.h"
#include "hal3/hal3Writer.h"
#include <cstdio>
#include <cstring>
#include <string>
using namespace hal3::api;
/* a 3-genome alignment written from scratch: root R (two sequences) with children A and B;
 * A has a reversed run, B a duplication (two copies of one R stretch) */
static int build(const std::string &dir) {
    Fragment f(dir);
    std::vector<SequenceDef> r{{"r1", 40}, {"r2", 20}}, a{{"a1", 30}}, b{{"b1", 50}};
    std::string r1 = "ACGTACGTAAccggttAACCGGTTACGTNNNNACGTACGT", r2 = "TTTTGGGGCCCCAAAAGGGG";
    GenomeWriter wr(f.genomesDir(), "R", "", r, {});
    wr.addDna(r1.data(), 40);
    wr.addDna(r2.data(), 20);
    f.add(wr.finish());
    GenomeWriter wa(f.genomesDir(), "A", "R", a, r);
    wa.addRun(0, 0, 0, 5, 20, false);
    wa.addRun(0, 20, 1, 0, 10, true);
    std::string da(30, 'A');
    wa.addDna(da.data(), 30);
    f.add(wa.finish(), 0.1);
    GenomeWriter wb(f.genomesDir(), "B", "R", b, r);
    wb.addRun(0, 0, 0, 10, 15, false);
    wb.addRun(0, 30, 0, 10, 15, false);   /* the same R stretch again: a paralog */
    std::string db(50, 'c');
    wb.beginDna();
    wb.appendDna(db.data(), 20);
    wb.appendDna(db.data(), 30);
    wb.endDna();
    f.add(wb.finish(), 0.2);
    f.setMeta("made", "by the test");
    f.finish();
    return 0;
}
int main(int argc, char **argv) {
    std::string what = argv[1], dir = argv[2];
    try {
        if (what == "build") return build(dir);
        if (what == "outside") {   /* a run past the end of its parent sequence */
            GenomeWriter w(dir, "X", "R", {{"x", 10}}, {{"r", 5}});
            w.addRun(0, 0, 0, 0, 10, false);
        } else if (what == "twoParents") {   /* a child base aligned twice */
            GenomeWriter w(dir, "X", "R", {{"x", 10}}, {{"r", 50}});
            w.addRun(0, 0, 0, 0, 10, false);
            w.addRun(0, 5, 0, 20, 5, false);
            w.finish();
        } else if (what == "shortDna") {
            GenomeWriter w(dir, "X", "", {{"x", 10}}, {});
            w.addDna("ACGT", 4);
        } else if (what == "check") {   /* the built alignment reads back */
            auto aln = Alignment::open(dir);
            Lifter l(aln);
            std::vector<LiftPiece> p;
            l.lift(aln->genome("A"), 0, 20, 30, aln->genome("R"), true, p);   /* reversed onto r2 [0, 10) */
            if (p.size() != 1 || p[0].tgtSeq != 1 || p[0].tgtStart != 0 || p[0].length != 10 || !p[0].reversed) return 1;
            l.lift(aln->genome("R"), 0, 10, 25, aln->genome("B"), true, p);   /* both copies */
            if (p.size() != 2) return 1;
            DnaReader d(aln);
            std::string s;
            d.fetch(aln->genome("R"), 0, 8, 16, s);
            return s == "AAccggtt" && aln->meta().at("made") == "by the test" ? 0 : 1;
        }
    } catch (Error &e) {
        fprintf(stderr, "error (kind %d): %s\n", (int)e.kind(), e.what());
        return 1;
    }
    return 0;
}
CPPEOF
check "a program writing with hal3/hal3Writer.h builds" \
    ${CXX:-g++} -std=c++11 -O1 -I"$ROOT/format3/inc" "$TMP/w.cpp" -o "$TMP/w" \
    "$ROOT/lib/libHal3.a" "$TB/libtwobit64.a" "$LM/libliftmap.a" -lz -lpthread $curl
rm -rf "$TMP/wf"
check "GenomeWriter and Fragment: a 3-genome alignment from scratch validates, lifts (reversed, paralogs) and reads back" \
    sh -c "'$TMP/w' build '$TMP/wf' && '$BIN/hal' validate '$TMP/wf' >/dev/null && '$TMP/w' check '$TMP/wf'"
mkdir -p "$TMP/wbad"
refuses "GenomeWriter refuses a run outside its sequences" "$TMP/w" outside "$TMP/wbad"
refuses "GenomeWriter refuses a base with two parents" "$TMP/w" twoParents "$TMP/wbad"
refuses "GenomeWriter refuses DNA shorter than the sequence" "$TMP/w" shortDna "$TMP/wbad"
check "... and leaves no file behind" test -z "$(ls "$TMP/wbad")"
# split r7 at an internal genome into two fragments -- the tree above it (it a leaf
# there) and its subtree (it the root) -- and merge them back: the same alignment
A="$TMP/r7.hdf5"
for x in $("$BIN/hal" stats "$A" --genomes); do
    p=$("$BIN/hal" stats "$A" --parent "$x"); kids=$("$BIN/hal" stats "$A" --children "$x")
    [ -n "$p" ] && [ -n "$kids" ] && break
done
prune=(); for k in $(echo "$kids" | tr ',' ' '); do prune+=(--prune "$k"); done
rm -rf "$TMP/fr_top" "$TMP/fr_sub" "$TMP/mg.hal" "$TMP/mgd"
"$BIN/hal" update "$A" "$TMP/fr_top" --directory "${prune[@]}" >/dev/null 2>&1
"$BIN/hal" update "$A" "$TMP/fr_sub.hal" --extract "$x" >/dev/null 2>&1
same() {   # same ALIGNMENT: its manifest (but for the tree's text) and every member as r7's
    "$BIN/hal" unpack "$1" "$TMP/mgu" >/dev/null 2>&1 || cp -r "$1" "$TMP/mgu"
    grep -v '^tree' "$A/manifest" | cmp -s - <(grep -v '^tree' "$TMP/mgu/manifest") && diff -rq "$A/genomes" "$TMP/mgu/genomes" >/dev/null
    local r=$?; rm -rf "$TMP/mgu"; return $r
}
check "hal merge of r7 split at $x (a pack fragment and a directory fragment): r7 again, as a pack" \
    sh -c "'$BIN/hal' merge '$TMP/mg.hal' '$TMP/fr_top' '$TMP/fr_sub.hal' 2>/dev/null && '$BIN/hal' validate '$TMP/mg.hal' >/dev/null"
check "... every member and the manifest (but for the tree's text) as r7's" same "$TMP/mg.hal"
check "... and as a directory" sh -c "'$BIN/hal' merge --directory '$TMP/mgd' '$TMP/fr_sub.hal' '$TMP/fr_top' 2>/dev/null"
check "... the same" same "$TMP/mgd"
rm -rf "$TMP/mgx"; cp -r "$TMP/fr_top" "$TMP/fr_bad"
g=$("$BIN/hal" stats "$TMP/fr_bad" --genomes | tr ' ' '\n' | tail -1)
printf 'x' | dd of="$TMP/fr_bad/genomes/$g.hgn" bs=1 seek=100 conv=notrunc 2>/dev/null
refuses "hal merge refuses a fragment whose file differs from its manifest" "$BIN/hal" merge "$TMP/mgx" "$TMP/fr_bad" "$TMP/fr_sub.hal"
check "... and leaves nothing" test ! -e "$TMP/mgx"
refuses "hal merge refuses fragments with two roots" "$BIN/hal" merge "$TMP/mgx" "$TMP/fr_sub.hal" "$TMP/wf"
# fragments disagreeing on a metadata key (as Cactus subproblems each stamp their config):
# refused, unless --meta sets the key
rm -rf "$TMP/fr_m1" "$TMP/fr_m2"; cp -r "$TMP/fr_top" "$TMP/fr_m1"
"$BIN/hal" unpack "$TMP/fr_sub.hal" "$TMP/fr_m2" >/dev/null 2>&1
printf 'meta\tJOB\tone\n' >> "$TMP/fr_m1/manifest"; printf 'meta\tJOB\ttwo\n' >> "$TMP/fr_m2/manifest"
refuses "hal merge refuses fragments whose metadata disagree" "$BIN/hal" merge "$TMP/mgx" "$TMP/fr_m1" "$TMP/fr_m2"
check "... but --meta settles the key" \
    sh -c "'$BIN/hal' merge '$TMP/mgx' '$TMP/fr_m1' '$TMP/fr_m2' --meta JOB=all 2>/dev/null && '$BIN/hal' stats '$TMP/mgx' --metaData | grep -q 'JOB.*all'"
rm -rf "$TMP/mgx"
# hal merge --union: alignments of one tree holding different sequences of its genomes, as
# Minigraph-Cactus's chromosomes do (halMergeChroms).  wf with its leaves' sequences renamed is
# a second "chromosome", and that without B a third, which lacks a genome
U="$TMP/union"
rm -rf "$U"; mkdir -p "$U"
"$BIN/hal" update "$TMP/wf" "$U/un2.hal" --renameSequence A:a1=a2 --renameSequence B:b1=b2 --meta JOB=two >/dev/null 2>&1
"$BIN/hal" update "$U/un2.hal" "$U/un3.hal" --remove B --renameSequence A:a2=a3 >/dev/null 2>&1
un_in=("$TMP/wf" "$U/un2.hal" "$U/un3.hal")
check "hal merge --union of three, one without B: validates" \
    sh -c "'$BIN/hal' merge --union --threads 2 '$U/un.hal' ${un_in[*]} 2>'$U/un.log' && '$BIN/hal' validate '$U/un.hal' >/dev/null"
check "... each genome's sequences are every input's in turn, R's (it has children) renamed NAME_i" \
    test "$("$BIN/hal" stats "$U/un.hal" --sequences R)/$("$BIN/hal" stats "$U/un.hal" --sequences A)/$("$BIN/hal" stats "$U/un.hal" --sequences B)" \
    = "r1_0,r2_0,r1_1,r2_1,r1_2,r2_2/a1,a2,a3/b1,b2"
union_runs() {   # union_runs G: G's runs in every input, its parent's sequences named as the union names them
    local i=0 a
    for a in "${un_in[@]}"; do
        "$BIN/hal" stats "$a" --runs "$1" 2>/dev/null | awk -F'\t' -v i=$i 'BEGIN { OFS = "\t" } { split($4, p, ":"); $4 = p[1] "_" i ":" p[2]; print }'
        i=$((i + 1))
    done | sort
}
check "... A's runs (one reversed) are every input's" cmp <(union_runs A) <("$BIN/hal" stats "$U/un.hal" --runs A | sort)
check "... B's (a paralog) too, from the two inputs that have B" cmp <(union_runs B) <("$BIN/hal" stats "$U/un.hal" --runs B | sort)
check "... and so are the bases, R's under its new names" \
    cmp <(for a in "${un_in[@]}"; do "$BIN/hal" fasta "$a" R; done | grep -v '>') <("$BIN/hal" fasta "$U/un.hal" R | grep -v '>')
check "... A's, names and all" cmp <(for a in "${un_in[@]}"; do "$BIN/hal" fasta "$a" A; done) <("$BIN/hal" fasta "$U/un.hal" A)
check "... metadata the inputs agree on kept, JOB (only in one) left out and said so" \
    sh -c "'$BIN/hal' stats '$U/un.hal' --metaData | grep -q '^made' && ! '$BIN/hal' stats '$U/un.hal' --metaData | grep -q JOB && grep -q 'JOB differs' '$U/un.log'"
"$BIN/hal" merge --union "$U/un1.hal" "${un_in[@]}" >/dev/null 2>&1
check "... the same bytes on 1 thread" cmp "$U/un.hal" "$U/un1.hal"
"$BIN/hal" merge --union --directory "$U/und" "${un_in[@]}" >/dev/null 2>&1
"$BIN/hal" pack "$U/und" "$U/unp.hal" >/dev/null 2>&1
check "... as a directory, which packs to the same bytes" cmp "$U/un.hal" "$U/unp.hal"
"$BIN/hal" merge --union --exclude B "$U/unx.hal" "${un_in[@]}" >/dev/null 2>&1
check "--exclude B: R and A only" test "$("$BIN/hal" stats "$U/unx.hal" --genomes 2>&1)" = "R A"
check "... A's runs as with B" cmp <("$BIN/hal" stats "$U/un.hal" --runs A) <("$BIN/hal" stats "$U/unx.hal" --runs A)
rm -rf "$U/unx.hal"
refuses "--union refuses a leaf's sequence in two inputs (wf twice)" "$BIN/hal" merge --union "$U/unx.hal" "$TMP/wf" "$TMP/wf"
check "... and leaves nothing, not even its scratch directory" test ! -e "$U/unx.hal" -a ! -e "$U/unx.hal.union-tmp"
refuses "--union refuses roots of different names" "$BIN/hal" merge --union "$U/unx.hal" "$TMP/wf" "$TMP/fr_sub.hal"
refuses "--union refuses to leave out the root" "$BIN/hal" merge --union --exclude R "$U/unx.hal" "${un_in[@]}"
refuses "--union refuses to leave out a genome no input has" "$BIN/hal" merge --union --exclude Q "$U/unx.hal" "${un_in[@]}"
refuses "--union refuses to leave out a genome with children" "$BIN/hal" merge --union --exclude "$x" "$U/unx.hal" "$A" "$A"
refuses "--threads without --union is refused" "$BIN/hal" merge --threads 2 "$TMP/mgx" "$TMP/fr_top" "$TMP/fr_sub.hal"
rm -rf "$U"

echo "hal mutations (each branch, from its runs alone):"
# A branch with known mutations (mutsim, written with hal3Writer.h): a parent's pieces
# rearranged into a child -- an inversion, a transposition, a translocation, tandem and
# dispersed duplications (one with a different loss in each copy), a contig join, a
# fission, deleted and unaligned sequences, a deletion, an insertion and a replacement
# between pieces, a reversed sequence -- with random substitutions and indels in each
# piece.  The table, every junction, every parent stretch with other than one copy, the
# substitution matrix, the rearrangements and the duplicated stretches must be what it
# put there.
cat >"$TMP/mutsim.cpp" <<'CPPEOF'
/* A branch with known mutations, for hal mutations: a parent P (the root) and a child C
 * built from pieces of P -- an inversion, a transposition, a translocation, tandem and
 * dispersed duplications (one with a different deletion in each copy), a contig join, a
 * fission, deleted and unaligned sequences, deletions, insertions and a replacement
 * between pieces, a reversed sequence -- with random substitutions and indels inside each
 * piece (no indels in duplicated stretches); and a sibling D of C, which has some of C's
 * rearrangements and some of its own.  Writes the true alignment, and what hal mutations
 * must report: C's table row (from childBases on), every junction, the parent's stretches
 * with other than one copy, the substitution matrix, the rearrangements' lines and the
 * duplicated stretches; and P's joins that both C and D have. */
#include "hal3/hal3Writer.h"
#include <algorithm>
#include <cstdio>
#include <random>
#include <string>
#include <vector>
using namespace std;
using namespace hal3::api;

static mt19937_64 rng;
static long uni(long a, long b) { return uniform_int_distribution<long>(a, b)(rng); }   /* [a, b] */
static double unit() { return uniform_real_distribution<double>(0, 1)(rng); }

static char comp(char c) {
    switch (c) {
    case 'A': return 'T'; case 'C': return 'G'; case 'G': return 'C'; case 'T': return 'A';
    case 'a': return 't'; case 'c': return 'g'; case 'g': return 'c'; case 't': return 'a';
    default: return c;
    }
}
static char up(char c) { return (char)toupper((unsigned char)c); }
static char randBase() { char b = "ACGT"[uni(0, 3)]; return unit() < 0.3 ? (char)tolower(b) : b; }

struct Elem {   /* a child base: its parent base (pseq -1: inserted), as the child reads it */
    int pseq;
    long ppos;
    bool rev;
    char base;
};
struct Row {    /* a junction, as hal mutations --events writes it */
    long start, end;
    string type;
    int fs, ts;            /* -1: '.' */
    long fp, tp;
    bool frev, trev;
    long del;
    string rearr;          /* the rearrangement it is a line of, if any */
};
struct Site {   /* an indel inside a piece: child [cs, ce), parent gap [g0, g1) */
    int cseq, pseq;
    long cs, ce, g0, g1;
    bool rev;
};

static vector<string> P, pname, cname;
static vector<int> genomeOf;   /* each child sequence's genome: 0 C, 1 D */
static vector<vector<int>> copies;
static vector<vector<Elem>> C;
static vector<vector<Row>> rows;
static vector<Site> sites;
struct Range {   /* a duplicated stretch of the parent: no indels in or near it */
    int p;
    long lo, hi;
};
static vector<Range> dupRanges;
static bool nearDup(int p, long q) {
    for (const Range &r : dupRanges)
        if (r.p == p && q >= r.lo - 5 && q < r.hi + 5) return true;
    return false;
}
static long roomBeforeDup(int p, long q) {   /* bases a deletion at q may take */
    long room = 1L << 40;
    for (const Range &r : dupRanges)
        if (r.p == p && q < r.lo) room = min(room, r.lo - 5 - q - 1);
    return room;
}
static long expectedBlocks = 0;

/* A child sequence assembled piece by piece; each junction between pieces is given its
 * type by hand, the scenario's design. */
struct Child {
    int c;
    bool any = false;
    long novelRun = 0;
    int lastSeq = 0;
    long lastExit = 0;
    bool lastRev = false;
    string pendingType;
    Child(const string &name, int genome = 0) {
        c = (int)cname.size();
        cname.push_back(name);
        genomeOf.push_back(genome);
        C.emplace_back();
        rows.emplace_back();
    }
    void novel(long n) {
        for (long k = 0; k < n; k++) C[c].push_back(Elem{-1, 0, false, randBase()});
        novelRun += n;
    }
    /* [s, e) of parent sequence p, reversed or not; type: the junction before it */
    void piece(int p, long s, long e, bool rev, const string &type, const string &startType = "childEnd", const string &rearr = "") {
        long entry = rev ? e : s;
        long here = (long)C[c].size();
        if (!any) {
            long head = rev ? (long)P[p].size() - e : s;
            rows[c].push_back(Row{0, here, startType, -1, p, 0, entry, false, rev, startType == "childEnd" ? head : 0, rearr});
        } else {
            long del = 0;
            if (type == "deletion" || type == "replacement") del = lastRev ? lastExit - entry : entry - lastExit;
            if (type == "contigJoin")
                del = (lastRev ? lastExit : (long)P[lastSeq].size() - lastExit) + (rev ? (long)P[p].size() - entry : entry);
            rows[c].push_back(Row{here - novelRun, here, type, lastSeq, p, lastExit, entry, lastRev, rev, del, rearr});
        }
        /* the content, forward on the parent, with indels and substitutions at sites at
         * least 5 bases from the piece's ends and 3 aligned bases apart */
        vector<Elem> v;
        vector<Site> mine;
        long last = s;
        for (long q = s; q < e;) {
            if (q >= s + 5 && q < e - 5 && q - last >= 3 && unit() < 0.012) {
                double r = unit();
                if (r < 0.55) {   /* a substitution */
                    char b = P[p][q];
                    if (up(b) != 'N') {
                        char nb;
                        do nb = "ACGT"[uni(0, 3)]; while (nb == up(b));
                        v.push_back(Elem{p, q, false, unit() < 0.3 ? (char)tolower(nb) : nb});
                        q++;
                        last = q;
                        continue;
                    }
                } else if (!nearDup(p, q)) {
                    long lens[3] = {uni(1, 10), uni(11, 100), uni(101, 400)};
                    double w = unit();
                    auto len = [&]() { return w < 0.7 ? lens[0] : w < 0.95 ? lens[1] : lens[2]; };
                    long ins = 0, del = 0;
                    if (r < 0.7) ins = len();
                    else if (r < 0.9) del = len();
                    else { ins = uni(1, 20); del = uni(1, 20); }
                    del = min(min(del, e - 5 - q - 1), roomBeforeDup(p, q));
                    if (ins > 0 || del > 0) {
                        long x = (long)v.size();
                        for (long k = 0; k < ins; k++) v.push_back(Elem{-1, 0, false, randBase()});
                        mine.push_back(Site{c, p, x, x + ins, q, q + del, false});
                        q += del;
                        last = q;
                        v.push_back(Elem{p, q, false, P[p][q]});
                        q++;
                        continue;
                    }
                }
            }
            v.push_back(Elem{p, q, false, P[p][q]});
            q++;
        }
        const long n = (long)v.size();
        if (rev) {
            reverse(v.begin(), v.end());
            for (Elem &x : v) {
                x.base = comp(x.base);
                if (x.pseq >= 0) x.rev = true;
            }
            for (Site &st : mine) {
                long cs = n - st.ce, ce = n - st.cs;
                st.cs = cs;
                st.ce = ce;
                st.rev = true;
            }
        }
        for (Site &st : mine) {
            st.cs += here;
            st.ce += here;
            sites.push_back(st);
        }
        C[c].insert(C[c].end(), v.begin(), v.end());
        any = true;
        novelRun = 0;
        lastSeq = p;
        lastExit = rev ? s : e;
        lastRev = rev;
    }
    void end(const string &type = "childEnd", const string &rearr = "") {
        long here = (long)C[c].size();
        if (!any) {
            rows[c].push_back(Row{0, here, "unalignedSequence", -1, -1, 0, 0, false, false, 0, ""});
            return;
        }
        long tail = lastRev ? lastExit : (long)P[lastSeq].size() - lastExit;
        rows[c].push_back(Row{here - novelRun, here, type, lastSeq, -1, lastExit, 0, lastRev, false, type == "childEnd" ? tail : 0, rearr});
    }
};

int main(int argc, char **argv) {
    if (argc != 4 && !(argc == 5 && string(argv[4]) == "random")) {
        fprintf(stderr, "usage: mutsim SEED DIR TRUTH_PREFIX [random]\n");
        return 1;
    }
    /* random: the parent's pieces shuffled by random inversions, moves, duplications
     * (tandem, dispersed, of part of a piece) and losses, indels anywhere; D as C with a
     * few more -- no truth, for comparing implementations */
    const bool randomMode = argc == 5;
    rng.seed(strtoull(argv[1], nullptr, 10));
    const string dir = argv[2], out = argv[3];
    /* the parent: 13 sequences, soft-masked stretches, an N stretch in two */
    for (int i = 0; i < 14; i++) {
        pname.push_back("P" + to_string(i));
        string s((size_t)uni(4000, 9000), 'A');
        for (char &b : s) b = "ACGT"[uni(0, 3)];
        for (int k = 0; k < 4; k++) {
            long a = uni(0, (long)s.size() - 300), n = uni(20, 300);
            for (long j = a; j < a + n; j++) s[(size_t)j] = (char)tolower(s[(size_t)j]);
        }
        if (i == 1 || i == 12)
            for (long j = 1000; j < 1040; j++) s[(size_t)j] = 'N';
        P.push_back(s);
    }
    auto L = [&](int p) { return (long)P[p].size(); };
    auto cut = [&](int p, double f) { return (long)(L(p) * f); };
    /* the duplicated stretches each child sequence holds, by type, in order */
    vector<vector<string>> dupTypes;
    if (randomMode) {
        struct Seg {
            int p;
            long a, b;
            bool rev;
        };
        vector<Seg> segs;
        for (int p = 0; p < 14; p++) {
            vector<long> cuts = {0, L(p)};
            for (int k = (int)uni(2, 6); k > 0; k--) cuts.push_back(uni(200, L(p) - 200));
            sort(cuts.begin(), cuts.end());
            for (size_t i = 0; i + 1 < cuts.size(); i++)
                if (cuts[i + 1] - cuts[i] >= 60) segs.push_back(Seg{p, cuts[i], cuts[i + 1], false});
        }
        auto mutate = [&](vector<Seg> &v, int ops) {
            for (int op = ops; op > 0; op--) {
                const size_t i = (size_t)uni(0, (long)v.size() - 1), j = min(v.size(), i + (size_t)uni(1, 3));
                const double r = unit();
                if (r < 0.3) {          /* inversion of v[i, j) */
                    reverse(v.begin() + (long)i, v.begin() + (long)j);
                    for (size_t x = i; x < j; x++) v[x].rev = !v[x].rev;
                } else if (r < 0.5) {   /* move v[i, j) */
                    vector<Seg> m(v.begin() + (long)i, v.begin() + (long)j);
                    v.erase(v.begin() + (long)i, v.begin() + (long)j);
                    const size_t at = (size_t)uni(0, (long)v.size());
                    v.insert(v.begin() + (long)at, m.begin(), m.end());
                } else if (r < 0.65) {  /* tandem duplication */
                    v.insert(v.begin() + (long)i + 1, v[i]);
                } else if (r < 0.8) {   /* dispersed duplication */
                    const Seg x = v[i];
                    v.insert(v.begin() + uni(0, (long)v.size()), x);
                } else if (r < 0.9 && v[i].b - v[i].a >= 60) {   /* a copy of part of a piece, beside it */
                    Seg x = v[i];
                    const long a = uni(x.a, x.b - 30), b = uni(a + 20, x.b);
                    x.a = a;
                    x.b = b;
                    v.insert(v.begin() + (long)i + 1, x);
                } else if (v.size() > 10) {   /* a loss */
                    v.erase(v.begin() + (long)i);
                }
            }
        };
        auto layout = [&](const vector<Seg> &v, const string &prefix, int genome) {
            const size_t nseq = 4;
            size_t at = 0;
            for (size_t c = 0; c < nseq && at < v.size(); c++) {
                const size_t end = c + 1 == nseq ? v.size() : min(v.size(), at + (size_t)uni(1, (long)(v.size() / 2)));
                Child x(prefix + to_string(c), genome);
                if (unit() < 0.5) x.novel(uni(1, 50));
                for (; at < end; at++) {
                    if (unit() < 0.2) x.novel(uni(1, 30));
                    x.piece(v[at].p, v[at].a, v[at].b, v[at].rev, "?");
                }
                x.end("?");
            }
        };
        mutate(segs, (int)uni(10, 16));
        layout(segs, "C", 0);
        mutate(segs, (int)uni(1, 4));   /* D: C's arrangement and a few more, in sequences cut its own way */
        layout(segs, "D", 1);
        dupTypes.assign(C.size(), {});
    } else {
    dupRanges = {{4, cut(4, .4), cut(4, .6)}, {5, cut(5, .2), cut(5, .4)}, {13, cut(13, .4), cut(13, .6)}};
    {   /* an inversion: A -B C */
        Child x("C0");
        x.piece(0, 0, cut(0, .3), false, "");
        x.piece(0, cut(0, .3), cut(0, .6), true, "strandChange", "", "inversion");
        x.piece(0, cut(0, .6), L(0), false, "strandChange", "", "inversion");
        x.end();
        expectedBlocks += 3;
    }
    {   /* a transposition: A C B D */
        Child x("C1");
        x.piece(1, 0, cut(1, .25), false, "");
        x.piece(1, cut(1, .5), cut(1, .75), false, "forwardJump", "", "transposition");
        x.piece(1, cut(1, .25), cut(1, .5), false, "backwardJump", "", "transposition");
        x.piece(1, cut(1, .75), L(1), false, "forwardJump", "", "transposition");
        x.end();
        expectedBlocks += 4;
    }
    {   /* a translocation: P2 = A B, P3 = C D into A D and C B */
        Child x("C2");
        x.piece(2, 0, cut(2, .4), false, "");
        x.piece(3, cut(3, .5), L(3), false, "sequenceChange", "", "translocation");
        x.end();
        Child y("C3");
        y.piece(3, 0, cut(3, .5), false, "");
        y.piece(2, cut(2, .4), L(2), false, "sequenceChange", "", "translocation");
        y.end();
        expectedBlocks += 4;
    }
    {   /* a tandem duplication of [.4, .6) */
        Child x("C4");
        x.piece(4, 0, cut(4, .6), false, "");
        x.piece(4, cut(4, .4), L(4), false, "backwardJump");
        x.end();
        expectedBlocks += 1;
    }
    {   /* A B C D E into A B C B E: B dispersed, D deleted */
        Child x("C5");
        x.piece(5, 0, cut(5, .6), false, "");
        x.piece(5, cut(5, .2), cut(5, .4), false, "backwardJump");
        x.piece(5, cut(5, .8), L(5), false, "forwardJump");
        x.end();
        expectedBlocks += 1;
    }
    {   /* P6 and P7 joined, past 7 deleted bases at P6's end and 3 at P7's start */
        Child x("C6");
        x.piece(6, 0, L(6) - 7, false, "");
        x.piece(7, 3, L(7), false, "contigJoin", "", "contigJoin");
        x.end();
        expectedBlocks += 2;
    }
    {   /* P8 in two (a fission) */
        Child x("C7");
        x.piece(8, 0, cut(8, .45), false, "");
        x.end("childEndInside", "childBreak");
        Child y("C8");
        y.piece(8, cut(8, .45), L(8), false, "", "childEndInside", "childBreak");
        y.end();
        expectedBlocks += 2;
    }
    {   /* P9 deleted; an unaligned sequence */
        Child x("C9");
        x.novel(2000);
        x.end();
    }
    {   /* between pieces: a deletion, an insertion of 300, a replacement */
        Child x("C10");
        x.piece(10, 0, cut(10, .2), false, "");
        x.piece(10, cut(10, .35), cut(10, .5), false, "deletion");
        x.novel(300);
        x.piece(10, cut(10, .5), cut(10, .7), false, "insertion");
        x.novel(25);
        x.piece(10, cut(10, .75), L(10), false, "replacement");
        x.end();
        expectedBlocks += 1;
    }
    {   /* P11 reversed whole, between inserted bases */
        Child x("C11");
        x.novel(50);
        x.piece(11, 0, L(11), true, "");
        x.novel(20);
        x.end();
        expectedBlocks += 1;
    }
    {   /* P12 but 5 bases at its start and 9 at its end */
        Child x("C12");
        x.piece(12, 5, L(12) - 9, false, "");
        x.end();
        expectedBlocks += 1;
    }
    {   /* a tandem duplication of [.4, .6) with [.45, .47) lost from the first copy and
         * [.52, .55) from the second: forward jumps inside the duplication, so no
         * rearrangement and one tandem stretch */
        Child x("C13");
        x.piece(13, 0, cut(13, .45), false, "");
        x.piece(13, cut(13, .47), cut(13, .6), false, "forwardJump");
        x.piece(13, cut(13, .4), cut(13, .52), false, "backwardJump");
        x.piece(13, cut(13, .55), L(13), false, "forwardJump");
        x.end();
        expectedBlocks += 1;
    }
    dupTypes.assign(C.size(), {});
    dupTypes[4] = {"tandem"};
    dupTypes[5] = {"inPlace", "dispersed"};
    dupTypes[13] = {"tandem"};
    /* a sibling D: C's inversion, translocation and contig join (past other deleted ends)
     * again, an inversion at the points of C's transposition (other joins), one of its own,
     * and the rest of P whole.  The joins both have: the inversion's 2, the translocation's
     * 2, and the contig join */
    {
        Child d0("D0", 1);
        d0.piece(0, 0, cut(0, .3), false, "");
        d0.piece(0, cut(0, .3), cut(0, .6), true, "");
        d0.piece(0, cut(0, .6), L(0), false, "");
        d0.end();
        Child d1("D1", 1);
        d1.piece(1, 0, cut(1, .25), false, "");
        d1.piece(1, cut(1, .25), cut(1, .5), true, "");
        d1.piece(1, cut(1, .5), L(1), false, "");
        d1.end();
        Child d2("D2", 1);
        d2.piece(2, 0, cut(2, .4), false, "");
        d2.piece(3, cut(3, .5), L(3), false, "");
        d2.end();
        Child d3("D3", 1);
        d3.piece(3, 0, cut(3, .5), false, "");
        d3.piece(2, cut(2, .4), L(2), false, "");
        d3.end();
        Child d6("D6", 1);
        d6.piece(6, 0, L(6) - 2, false, "");
        d6.piece(7, 5, L(7), false, "");
        d6.end();
        Child d10("D10", 1);
        d10.piece(10, 0, cut(10, .1), false, "");
        d10.piece(10, cut(10, .1), cut(10, .2), true, "");
        d10.piece(10, cut(10, .2), L(10), false, "");
        d10.end();
        for (int p : {4, 5, 8, 9, 11, 12, 13}) {
            Child x("D" + to_string(p), 1);
            x.piece(p, 0, L(p), false, "");
            x.end();
        }
    }
    }

    /* copies of each parent base; the sites become junctions (a gap with a copy
     * elsewhere is a forward jump, not a deletion) */
    copies.resize(P.size());
    for (size_t p = 0; p < P.size(); p++) copies[p].assign(P[p].size(), 0);
    long aligned = 0;
    unsigned long pairs[5][5] = {};
    auto code = [](char b) { b = up(b); return b == 'A' ? 0 : b == 'C' ? 1 : b == 'G' ? 2 : b == 'T' ? 3 : 4; };
    for (size_t c = 0; c < C.size(); c++)
        for (const Elem &x : C[c])
            if (x.pseq >= 0 && !genomeOf[c]) {
                copies[(size_t)x.pseq][(size_t)x.ppos]++;
                aligned++;
                pairs[code(P[(size_t)x.pseq][(size_t)x.ppos])][code(x.rev ? comp(x.base) : x.base)]++;
            }
    for (const Site &st : sites) {
        if (genomeOf[(size_t)st.cseq]) continue;
        bool covered = false;
        for (long q = st.g0; q < st.g1; q++) covered |= copies[(size_t)st.pseq][(size_t)q] > 0;
        string type = st.g1 == st.g0 ? "insertion" : covered ? "forwardJump" : st.ce == st.cs ? "deletion" : "replacement";
        Row r{st.cs, st.ce, type, st.pseq, st.pseq, st.rev ? st.g1 : st.g0, st.rev ? st.g0 : st.g1, st.rev, st.rev,
              covered ? 0 : st.g1 - st.g0, ""};
        rows[(size_t)st.cseq].push_back(r);
    }

    /* the alignment */
    try {
        Fragment f(dir);
        vector<SequenceDef> pd;
        for (size_t p = 0; p < P.size(); p++) pd.push_back({pname[p], L((int)p)});
        GenomeWriter wp(f.genomesDir(), "P", "", pd, {});
        for (auto &s : P) wp.addDna(s.data(), (int64_t)s.size());
        f.add(wp.finish());
        for (int g = 0; g < 2; g++) {
            vector<size_t> mine;
            vector<SequenceDef> cd;
            for (size_t c = 0; c < C.size(); c++)
                if (genomeOf[c] == g) {
                    mine.push_back(c);
                    cd.push_back({cname[c], (int64_t)C[c].size()});
                }
            GenomeWriter wc(f.genomesDir(), g ? "D" : "C", "P", cd, pd);
            for (size_t k = 0; k < mine.size(); k++) {
                const vector<Elem> &v = C[mine[k]];
                for (size_t i = 0; i < v.size();) {
                    if (v[i].pseq < 0) { i++; continue; }
                    size_t j = i + 1;
                    while (j < v.size() && v[j].pseq == v[i].pseq && v[j].rev == v[i].rev &&
                           v[j].ppos == v[j - 1].ppos + (v[i].rev ? -1 : 1))
                        j++;
                    long ps = v[i].rev ? v[j - 1].ppos : v[i].ppos;
                    wc.addRun((uint32_t)k, (int64_t)i, (uint32_t)v[i].pseq, ps, (int64_t)(j - i), v[i].rev);
                    i = j;
                }
                string s;
                for (const Elem &x : v) s += x.base;
                wc.addDna(s.data(), (int64_t)s.size());
            }
            f.add(wc.finish(), g ? 0.15 : 0.1);
        }
        f.finish();
    } catch (Error &e) {
        fprintf(stderr, "mutsim: %s\n", e.what());
        return 1;
    }

    /* the truth */
    FILE *ev = fopen((out + ".events").c_str(), "w");
    long n[64] = {}, ins[64] = {}, dl[64] = {};
    vector<string> types = {"insertion", "deletion", "replacement", "forwardJump", "backwardJump", "strandChange",
                            "sequenceChange", "contigJoin", "childEnd", "childEndInside", "unalignedSequence"};
    long childBases = 0;
    for (size_t c = 0; c < C.size(); c++) {
        if (genomeOf[c]) continue;
        childBases += (long)C[c].size();
        sort(rows[c].begin(), rows[c].end(), [](const Row &a, const Row &b) { return a.start < b.start; });
        for (const Row &r : rows[c]) {
            size_t t = (size_t)(find(types.begin(), types.end(), r.type) - types.begin());
            n[t]++;
            ins[t] += r.end - r.start;
            dl[t] += r.del;
            fprintf(ev, "%s\t%ld\t%ld\t%s\tC", cname[c].c_str(), r.start, r.end, r.type.c_str());
            if (r.fs < 0) fprintf(ev, "\t.\t.\t.");
            else fprintf(ev, "\t%s\t%ld\t%c", pname[(size_t)r.fs].c_str(), r.fp, r.frev ? '-' : '+');
            if (r.ts < 0) fprintf(ev, "\t.\t.\t.");
            else fprintf(ev, "\t%s\t%ld\t%c", pname[(size_t)r.ts].c_str(), r.tp, r.trev ? '-' : '+');
            fprintf(ev, "\t%ld\t%ld\n", r.end - r.start, r.del);
        }
    }
    fclose(ev);
    FILE *pe = fopen((out + ".parent").c_str(), "w");
    long parentBases = 0, deleted = 0, dup = 0, gained = 0, deletedSeqs = 0;
    for (size_t p = 0; p < P.size(); p++) {
        const long len = L((int)p);
        parentBases += len;
        for (long i = 0; i < len;) {
            long j = i;
            int k = copies[p][(size_t)i];
            while (j < len && copies[p][(size_t)j] == k) j++;
            if (k == 0) deleted += j - i;
            if (k >= 2) { dup += j - i; gained += (j - i) * (k - 1); }
            if (k != 1) {
                string type = k > 1 ? "duplicated" : i == 0 && j == len ? "deletedSequence"
                                                   : i == 0 || j == len ? "deletedAtEnd" : "deleted";
                if (type == "deletedSequence") deletedSeqs++;
                fprintf(pe, "%s\t%ld\t%ld\t%s\tC\t%d\n", pname[p].c_str(), i, j, type.c_str(), k);
            }
            i = j;
        }
    }
    fclose(pe);
    FILE *su = fopen((out + ".subs").c_str(), "w");
    unsigned long m = 0, ts = 0, tv = 0, np = 0;
    for (int i = 0; i < 5; i++)
        for (int j = 0; j < 5; j++) {
            fprintf(su, "C\t%c\t%c\t%lu\n", "ACGTN"[i], "ACGTN"[j], pairs[i][j]);
            if (i == 4 || j == 4) np += pairs[i][j];
            else if (i == j) m += pairs[i][j];
            else if ((i == 0 || i == 2) == (j == 0 || j == 2)) ts += pairs[i][j];
            else tv += pairs[i][j];
        }
    fclose(su);
    /* the rearrangements' lines: each labelled junction, numbered by first appearance */
    struct Shape {
        const char *name, *shape;
        int ends, blocks, dcj;
    };
    const vector<Shape> shapes = {{"inversion", "cycle", 4, 3, 1}, {"transposition", "cycle", 6, 4, 2},
                                  {"translocation", "cycle", 4, 4, 1}, {"contigJoin", "path", 2, 2, 1},
                                  {"childBreak", "path", 2, 2, 1}};
    FILE *ra = fopen((out + ".rearr").c_str(), "w");
    vector<string> numbered;
    long dcj = 0, inversions = 0, translocations = 0, transpositions = 0;
    for (size_t c = 0; c < C.size(); c++)
        for (const Row &r : rows[c]) {
            if (r.rearr.empty() || genomeOf[c]) continue;
            const Shape &sh = *find_if(shapes.begin(), shapes.end(), [&](const Shape &x) { return r.rearr == x.name; });
            size_t num = (size_t)(find(numbered.begin(), numbered.end(), r.rearr) - numbered.begin());
            if (num == numbered.size()) {
                numbered.push_back(r.rearr);
                if (r.rearr != "contigJoin" && r.rearr != "childBreak") dcj += sh.dcj;
                inversions += r.rearr == "inversion";
                translocations += r.rearr == "translocation";
                transpositions += r.rearr == "transposition";
            }
            fprintf(ra, "%s\t%ld\t%ld\t%s\tC\t%zu\t%s\t%d\t%d\t%d\t0", cname[c].c_str(), r.start, r.end, sh.name, num, sh.shape,
                    sh.ends, sh.blocks, sh.dcj);
            if (r.fs < 0) fprintf(ra, "\t.\t.\t.");
            else fprintf(ra, "\t%s\t%ld\t%c", pname[(size_t)r.fs].c_str(), r.fp, r.frev ? '-' : '+');
            if (r.ts < 0) fprintf(ra, "\t.\t.\t.\n");
            else fprintf(ra, "\t%s\t%ld\t%c\n", pname[(size_t)r.ts].c_str(), r.tp, r.trev ? '-' : '+');
        }
    fclose(ra);
    /* the duplicated stretches: aligned bases of the duplicated ranges, consecutive in the
     * child (inserted bases between allowed), each piece a colinear stretch */
    FILE *du = fopen((out + ".dups").c_str(), "w");
    long tandem = 0, inPlace = 0, dispersed = 0;
    auto inDup = [&](const Elem &x) {
        for (const Range &r : dupRanges)
            if (x.pseq == r.p && x.ppos >= r.lo && x.ppos < r.hi) return true;
        return false;
    };
    for (size_t c = 0; c < C.size(); c++) {
        if (genomeOf[c]) continue;
        const vector<Elem> &v = C[c];
        size_t next = 0;
        for (size_t i = 0; i < v.size();) {
            if (v[i].pseq < 0 || !inDup(v[i])) { i++; continue; }
            size_t j = i, last = i;
            long lo = v[i].ppos, hi = v[i].ppos + 1, pieces = 1;
            int k = 0;
            for (; j < v.size() && (v[j].pseq < 0 || inDup(v[j])); j++) {
                if (v[j].pseq < 0) continue;
                if (j > i && !(v[j].pseq == v[last].pseq && v[j].ppos == v[last].ppos + 1 && j == last + 1)) pieces++;
                lo = min(lo, v[j].ppos);
                hi = max(hi, v[j].ppos + 1);
                k = max(k, copies[(size_t)v[j].pseq][(size_t)v[j].ppos]);
                last = j;
            }
            const string type = next < dupTypes[c].size() ? dupTypes[c][next] : "?";
            next++;
            tandem += type == "tandem";
            inPlace += type == "inPlace";
            dispersed += type == "dispersed";
            fprintf(du, "%s\t%zu\t%zu\t%s\tC\t%s\t%ld\t%ld\t+\t%d\t%ld\n", cname[c].c_str(), i, last + 1, type.c_str(),
                    pname[(size_t)v[i].pseq].c_str(), lo, hi, k, pieces);
            i = last + 1;
        }
    }
    fclose(du);
    FILE *tb = fopen((out + ".table").c_str(), "w");
    fprintf(tb, "%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%lu\t%lu\t%lu\t%lu", childBases, parentBases, aligned, childBases - aligned,
            deleted, dup, gained, m, ts, tv, np);
    fprintf(tb, "\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld", n[0], ins[0], n[1], dl[1], n[2], ins[2], dl[2]);
    fprintf(tb, "\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld", n[3], n[4], n[5], n[6], n[7], n[9], n[10], deletedSeqs);
    fprintf(tb, "\t%ld\t%ld\t%ld\t%ld\t0\t%ld\t0\t%ld\t%ld\t%ld\n", expectedBlocks, inversions, translocations, transpositions,
            dcj, tandem, inPlace, dispersed);
    fclose(tb);
    if (randomMode) return 0;
    /* P's joins that both children have: C's 8 joins (21 blocks on 13 sequences), D's 9 (22
     * on 13); the contig join's sides at P6's end and P7's start, past the deleted bases */
    FILE *an = fopen((out + ".anc").c_str(), "w");
    fprintf(an, "P\tC,D\t14\t8,9\t1\t4\n");
    fclose(an);
    FILE *aj = fopen((out + ".ajoins").c_str(), "w");
    const long a = cut(0, .3), b = cut(0, .6), t2 = cut(2, .4), t3 = cut(3, .5);
    fprintf(aj, "P0\t%ld\t%ld\tunsupportedJoin\tP\tP0\t%ld\t+\tP0\t%ld\t-\n", a, a, a, b);
    fprintf(aj, "P0\t%ld\t%ld\tunsupportedJoin\tP\tP0\t%ld\t-\tP0\t%ld\t+\n", a, a, a, b);
    fprintf(aj, "P2\t%ld\t%ld\tunsupportedJoin\tP\tP2\t%ld\t+\tP3\t%ld\t+\n", t2, t2, t2, t3);
    fprintf(aj, "P2\t%ld\t%ld\tunsupportedJoin\tP\tP2\t%ld\t-\tP3\t%ld\t-\n", t2, t2, t2, t3);
    fprintf(aj, "P6\t%ld\t%ld\tmissedJoin\tP\tP6\t%ld\t+\tP7\t0\t+\n", L(6), L(6), L(6));
    fclose(aj);
    return 0;
}
CPPEOF
check "the simulator builds (hal3/hal3Writer.h)" \
    ${CXX:-g++} -std=c++11 -O1 -I"$ROOT/format3/inc" "$TMP/mutsim.cpp" -o "$TMP/mutsim" \
    "$ROOT/lib/libHal3.a" "$TB/libtwobit64.a" "$LM/libliftmap.a" -lz -lpthread $curl
mok=0; mn=0; aok=0
for mseed in 1 2 3 4 5 6; do
    mn=$((mn + 1)); M="$TMP/ms$mseed"; rm -rf "$M"
    mthreads=(); [ $((mseed % 2)) -eq 0 ] && mthreads=(--threads 3 --chunk 997)   # pieces cut mid-sequence
    "$TMP/mutsim" $mseed "$M" "$M.t" && "$BIN/hal" mutations "$M" --genomes C "${mthreads[@]}" --events "$M.ev" --parentEvents "$M.pe" \
        --substitutions "$M.su" --spectra "$M.sp" --rearrangements "$M.re" --duplications "$M.du" >"$M.tab" 2>"$M.err" &&
        cut -f4- "$M.tab" | tail -n +2 | cmp -s - "$M.t.table" && tail -n +2 "$M.ev" | cmp -s - "$M.t.events" &&
        tail -n +2 "$M.pe" | cmp -s - "$M.t.parent" && tail -n +2 "$M.su" | cmp -s - "$M.t.subs" &&
        tail -n +2 "$M.re" | cmp -s - "$M.t.rearr" && tail -n +2 "$M.du" | cmp -s - "$M.t.dups" && mok=$((mok + 1))
    "$BIN/hal" mutations "$M" "${mthreads[@]}" --ancestors "$M.an" --ancestorJoins "$M.aj" >/dev/null 2>&1 &&
        tail -n +2 "$M.an" | cmp -s - "$M.t.anc" && tail -n +2 "$M.aj" | cmp -s - "$M.t.ajoins" && aok=$((aok + 1))
done
check "$mn simulated branches: the table, every junction, the parent's stretches, the substitutions, the rearrangements and the duplications, exactly" \
    test $mok -eq $mn
check "... and a sibling: the joins both children have that the parent lacks (an inversion's, a translocation's, a contig join past other deleted ends), exactly" \
    test $aok -eq $mn
M="$TMP/ms1"
check "... with $(grep -c . "$M.t.events") junctions in one of them, of $(cut -f4 "$M.t.events" | sort -u | wc -l) kinds" \
    test "$(cut -f4 "$M.t.events" | sort -u | wc -l)" -eq 11
check "... an inversion, a translocation and a transposition; 2 tandem, 1 in place and 1 dispersed duplications" \
    test "$(cut -f28-31,34-36 --output-delimiter=' ' "$M.t.table")" = "1 1 1 0 2 1 1"
check "--spectra: the events' indel lengths, counted" \
    cmp <(awk -F'\t' '$4 ~ /^(insertion|deletion|replacement)$/ {print $5 "\t" $4 "\t" $12 "\t" $13}' "$M.ev" | sort | uniq -c |
          awk '{print $2 "\t" $3 "\t" $4 "\t" $5 "\t" $1}' | sort) <(tail -n +2 "$M.sp" | sort)

# By other routes: the base counts and pairs from hal columns (each base against its
# parent's), the junctions from hal stats --runs by the definitions, and the blocks,
# duplicated stretches and rearrangements from them again, base by base
cat >"$TMP/mutcols.py" <<'PYEOF'
import sys, collections
cols, table, subs = sys.argv[1:4]
COMP = str.maketrans("ACGTacgt", "TGCAtgca")
rows, hdr = {}, None
for line in open(table):
    f = line.rstrip("\n").split("\t")
    if hdr is None:
        hdr = f
        continue
    rows[f[0]] = dict(zip(hdr, f))
children = collections.defaultdict(list)
for g, r in rows.items(): children[r["parent"]].append(g)
n = collections.defaultdict(collections.Counter)   # genome -> aligned, deleted, ...
pairs = collections.Counter()
code = lambda b: b if b in "ACGT" else "N"
for line in open(cols):
    es = [e.split("|") for e in line.rstrip("\n").split("\t")[2:]]
    gs = [e[0].split(".", 1)[0] for e in es]
    kids = collections.defaultdict(collections.Counter)
    for i, e in enumerate(es):
        if e[4] == "-" or gs[i] not in rows: continue
        j = int(e[4])
        kids[j][gs[i]] += 1
        n[gs[i]]["alignedBases"] += 1
        pb, cb = es[j][3].upper(), e[3].upper()
        if es[j][2] == "-": pb, cb = pb.translate(COMP), cb.translate(COMP)
        pairs[(gs[i], code(pb), code(cb))] += 1
    for j in range(len(es)):
        for g in children.get(gs[j], ()):
            k = kids[j][g]
            if k == 0: n[g]["deletedBases"] += 1
            elif k > 1:
                n[g]["duplicatedBases"] += 1
                n[g]["gainedCopies"] += k - 1
bad = [g for g in rows for key in ("alignedBases", "deletedBases", "duplicatedBases", "gainedCopies")
       if int(rows[g][key]) != n[g][key]]
for line in open(subs):
    f = line.rstrip("\n").split("\t")
    if f[0] != "genome" and int(f[3]) != pairs[(f[0], f[1], f[2])]: bad.append(f[0])
print("ok" if rows and not bad else "DIFFERENT " + " ".join(sorted(set(bad))))
PYEOF
cat >"$TMP/mutruns.py" <<'PYEOF'
import sys, collections
runsf, cstats, pstats, events, genome = sys.argv[1:6]
def sizes(path):   # hal stats --sequenceStats
    out = collections.OrderedDict()
    for line in open(path):
        f = line.strip().split(", ")
        if len(f) > 1 and f[1].isdigit(): out[f[0]] = int(f[1])
    return out
csize, psize = sizes(cstats), sizes(pstats)
runs, cover = collections.defaultdict(list), collections.defaultdict(list)
for line in open(runsf):
    c, s, e, ps, _, st = line.rstrip("\n").split("\t")
    p, pp = ps.rsplit(":", 1)
    s, e, pp = int(s), int(e), int(pp)
    runs[c].append((s, e, p, pp, st == "-"))
    cover[p].append((pp, pp + e - s))
prefix = {}   # parent sequence -> bases with a copy, before each position
for p, iv in cover.items():
    d = [0] * (psize[p] + 1)
    for a, b in iv:
        d[a] += 1
        d[b] -= 1
    pre, run = [0], 0
    for x in range(psize[p]):
        run += d[x]
        pre.append(pre[-1] + (run > 0))
    prefix[p] = pre
copied = lambda p, lo, hi: p in prefix and prefix[p][hi] > prefix[p][lo]
exit_ = lambda r: (r[2], r[3] if r[4] else r[3] + r[1] - r[0], "-" if r[4] else "+")
entry = lambda r: (r[2], r[3] + r[1] - r[0] if r[4] else r[3], "-" if r[4] else "+")
def past(side):    # the parent bases past side, in its direction: how many; none copied?
    p, pos, st = side
    lo, hi = (0, pos) if st == "-" else (pos, psize[p])
    return hi - lo, not copied(p, lo, hi)
def before(side):
    p, pos, st = side
    lo, hi = (pos, psize[p]) if st == "-" else (0, pos)
    return hi - lo, not copied(p, lo, hi)
out = []
def row(c, s, e, t, f, to, dl):
    j = lambda x: "\t".join(map(str, x)) if x else ".\t.\t."
    out.append("%s\t%d\t%d\t%s\t%s\t%s\t%s\t%d\t%d" % (c, s, e, t, genome, j(f), j(to), e - s, dl))
for c, L in csize.items():
    if L == 0: continue
    m = []
    for r in sorted(runs.get(c, [])):   # a run stored in pieces is one run
        if m:
            q = m[-1]
            if r[0] == q[1] and r[2] == q[2] and r[4] == q[4] and (r[3] + r[1] - r[0] == q[3] if r[4] else r[3] == q[3] + q[1] - q[0]):
                m[-1] = (q[0], r[1], q[2], r[3] if r[4] else q[3], q[4])
                continue
        m.append(r)
    if not m:
        row(c, 0, L, "unalignedSequence", None, None, 0)
        continue
    k, clear = before(entry(m[0]))
    row(c, 0, m[0][0], "childEnd" if clear else "childEndInside", None, entry(m[0]), k if clear else 0)
    for r1, r2 in zip(m, m[1:]):
        f, t, s, e, dl = exit_(r1), entry(r2), r1[1], r2[0], 0
        if f[0] == t[0] and f[2] == t[2]:
            d = f[1] - t[1] if f[2] == "-" else t[1] - f[1]
            lo = t[1] if f[2] == "-" else f[1]
            if d < 0: ty = "backwardJump"
            elif d > 0 and copied(f[0], lo, lo + d): ty = "forwardJump"
            else:
                ty = "insertion" if d == 0 else "deletion" if s == e else "replacement"
                dl = d
        elif f[0] == t[0]: ty = "strandChange"
        else:
            (k1, c1), (k2, c2) = past(f), before(t)
            ty, dl = ("contigJoin", k1 + k2) if c1 and c2 else ("sequenceChange", 0)
        row(c, s, e, ty, f, t, dl)
    k, clear = past(exit_(m[-1]))
    row(c, m[-1][1], L, "childEnd" if clear else "childEndInside", exit_(m[-1]), None, k if clear else 0)
got = [l.rstrip("\n") for l in open(events) if not l.startswith("#") and l.split("\t")[4] == genome]
print("ok" if out and got == out else "DIFFERENT %d %d" % (len(got), len(out)))
PYEOF
cat >"$TMP/mutgraph.py" <<'PYEOF'
import sys, collections
runsf, cstats, pstats, blocksf, dupsf, rearrf, genome = sys.argv[1:8]
def sizes(path):
    out = collections.OrderedDict()
    for line in open(path):
        f = line.strip().split(", ")
        if len(f) > 1 and f[1].isdigit(): out[f[0]] = int(f[1])
    return out
csize, psize = sizes(cstats), sizes(pstats)
pidx = {p: i for i, p in enumerate(psize)}
runs = collections.defaultdict(list)
k = {p: [0] * n for p, n in psize.items()}          # copies of each parent base
for line in open(runsf):
    c, s, e, ps, _, st = line.rstrip("\n").split("\t")
    p, pp = ps.rsplit(":", 1)
    s, e, pp = int(s), int(e), int(pp)
    runs[c].append((s, e, p, pp, st == "-"))
    kp = k[p]
    for x in range(pp, pp + e - s): kp[x] += 1
for c in runs: runs[c].sort()
# stretches skipped by a forward jump inside a duplication
skip = {p: [False] * n for p, n in psize.items()}
for c, rs in runs.items():
    for r1, r2 in zip(rs, rs[1:]):
        if r1[2] != r2[2] or r1[4] != r2[4]: continue
        p, rev = r1[2], r1[4]
        lo, hi = (r2[3] + r2[1] - r2[0], r1[3]) if rev else (r1[3] + r1[1] - r1[0], r2[3])
        if hi <= lo or not any(k[p][x] for x in range(lo, hi)): continue   # not a forward jump
        if lo > 0 and hi < psize[p] and k[p][lo - 1] >= 2 and k[p][hi] >= 2:
            for x in range(lo, hi): skip[p][x] = True
cls = {p: [0 if k[p][x] == 0 else 1 if k[p][x] == 1 and not skip[p][x] else 2 for x in range(n)] for p, n in psize.items()}
single = {}
for p, v in cls.items():
    pre = [0]
    for x in v: pre.append(pre[-1] + (x == 1))
    single[p] = pre
hasSingle = lambda p, lo, hi: hi > lo and single[p][hi] > single[p][lo]
# pieces in child order: (cseq, cs, ce, dup, p, ps, pe, rev, k)
blocks, dupLines = [], []
for c in csize:
    pieces = []
    for s, e, p, pp, rev in runs.get(c, []):
        n = e - s
        st = []   # parent stretches by class, merged, parent order
        for x in range(pp, pp + n):
            d = cls[p][x] == 2
            if st and st[-1][2] == d: st[-1][1] = x + 1; st[-1][3] = max(st[-1][3], k[p][x])
            else: st.append([x, x + 1, d, k[p][x]])
        if rev: st.reverse()
        for lo, hi, d, kk in st:
            cs = s + (pp + n - hi) if rev else s + (lo - pp)
            pieces.append((cs, cs + hi - lo, d, p, lo, hi, rev, kk))
    block, dup, dupBefore = None, None, False
    def chains(a, b):
        if a["p"] != b[3] or a["rev"] != b[6]: return False
        if not a["rev"]: return b[4] >= a["pe"] and not hasSingle(a["p"], a["pe"], b[4])
        return b[5] <= a["ps"] and not hasSingle(a["p"], b[5], a["ps"])
    def closeDup(left, right):
        iv = dup["iv"]
        srt = sorted((pidx[p], a, b) for p, a, b, r in iv)
        if any(srt[i][0] == srt[i - 1][0] and srt[i][1] < srt[i - 1][2] for i in range(1, len(srt))): t = "tandem"
        else:
            ok = left is not None and right is not None
            before = None
            if ok: before = left["ps"] if left["rev"] else left["pe"]
            for p, a, b, r in iv:
                if not ok: break
                ok = p == left["p"] and r == left["rev"] and (b <= before if r else a >= before)
                before = a if r else b
            if ok: ok = right[5] <= iv[-1][1] if left["rev"] else iv[-1][2] <= right[4]
            t = "inPlace" if ok else "dispersed"
        one = len(set(p for p, a, b, r in iv)) == 1
        span = "%s\t%d\t%d" % (iv[0][0], min(a for p, a, b, r in iv), max(b for p, a, b, r in iv)) if one else ".\t.\t."
        strand = ("-" if iv[0][3] else "+") if len(set(r for p, a, b, r in iv)) == 1 else "."
        dupLines.append("%s\t%d\t%d\t%s\t%s\t%s\t%s\t%d\t%d" % (c, dup["cs"], dup["ce"], t, genome, span, strand, dup["k"], len(iv)))
    for pc in pieces:
        cs, ce, d, p, ps, pe, rev, kk = pc
        if d:
            if dup: dup["ce"] = ce; dup["k"] = max(dup["k"], kk); dup["iv"].append((p, ps, pe, rev))
            else: dup = {"cs": cs, "ce": ce, "k": kk, "iv": [(p, ps, pe, rev)]}
            continue
        if block and chains(block, pc):
            if dup: closeDup(block, pc); dup = None
            block["ce"] = ce
            if rev: block["ps"] = ps
            else: block["pe"] = pe
            continue
        nb = {"c": c, "cs": cs, "ce": ce, "p": p, "ps": ps, "pe": pe, "rev": rev, "before": False, "after": False}
        if dup:
            closeDup(None, None); dup = None
            if block: block["after"] = True
            nb["before"] = True
        if block: blocks.append(block)
        block = nb
    if dup:
        closeDup(None, None)
        if block: block["after"] = True
    if block: blocks.append(block)
# the adjacency graph
n = len(blocks)
left = lambda i: 2 * i + 1 if blocks[i]["rev"] else 2 * i
right = lambda i: 2 * i if blocks[i]["rev"] else 2 * i + 1
cp, pp_ = [-1] * (2 * n), [-1] * (2 * n)
for i in range(n - 1):
    if blocks[i]["c"] == blocks[i + 1]["c"]:
        cp[right(i)], cp[left(i + 1)] = left(i + 1), right(i)
order = sorted(range(n), key=lambda i: (pidx[blocks[i]["p"]], blocks[i]["ps"]))
for a, b in zip(order, order[1:]):
    if blocks[a]["p"] == blocks[b]["p"]: pp_[2 * a + 1], pp_[2 * b] = 2 * b, 2 * a + 1
comp, comps = [-1] * (2 * n), []
def info(vs, cycle, mixed):
    bs = set(v // 2 for v in vs)
    ps = set(blocks[b]["p"] for b in bs); cs = set(blocks[b]["c"] for b in bs); revs = set(blocks[b]["rev"] for b in bs)
    x = len(vs)
    t, ev = "complex", True
    if cycle:
        dcj = x // 2 - 1
        if x == 4 and len(ps) == 1 and len(cs) == 1: t = "inversion"
        elif x == 4 and len(ps) == 2 and len(cs) == 2: t = "translocation"
        elif x == 6 and len(ps) == 1 and len(cs) == 1 and len(revs) == 1: t = "transposition"
    else:
        dcj = (x - 1) // 2 if mixed else x // 2
    return {"type": t, "cycle": cycle, "ends": x, "blocks": len(bs), "dcj": dcj, "event": ev, "near": False, "num": -1}
for v in range(2 * n):
    if comp[v] >= 0 or (cp[v] >= 0 and pp_[v] >= 0): continue
    vs, cur, viaChild = [], v, cp[v] >= 0
    startParentEnd, arrivedChild = viaChild, False
    while True:
        comp[cur] = len(comps); vs.append(cur)
        nx = cp[cur] if viaChild else pp_[cur]
        if nx < 0: break
        arrivedChild = viaChild; cur = nx; viaChild = not viaChild
    if len(vs) == 1:
        comps.append({"ends": 1}); continue
    endParentEnd = arrivedChild
    ci = info(vs, False, startParentEnd != endParentEnd)
    if len(vs) == 2 and startParentEnd and endParentEnd: ci["type"], ci["event"] = "contigJoin", False
    elif len(vs) == 2 and not startParentEnd and not endParentEnd: ci["type"], ci["event"] = "childBreak", False
    comps.append(ci)
for v in range(2 * n):
    if comp[v] >= 0: continue
    vs, cur, viaChild = [], v, True
    while True:
        comp[cur] = len(comps); vs.append(cur)
        cur = cp[cur] if viaChild else pp_[cur]; viaChild = not viaChild
        if cur == v: break
    comps.append(info(vs, True, False))
for i, b in enumerate(blocks):
    if b["before"]: comps[comp[left(i)]]["near"] = True
    if b["after"]: comps[comp[right(i)]]["near"] = True
lines, num = [], [0]
def side(b, exit):
    if b is None: return ".\t.\t."
    pos = b["ps"] if b["rev"] == exit else b["pe"]
    return "%s\t%d\t%s" % (b["p"], pos, "-" if b["rev"] else "+")
def line(end, c, s, e, frm, to):
    ci = comps[comp[end]]
    if ci["ends"] < 2: return
    if ci["num"] < 0: ci["num"] = num[0]; num[0] += 1
    lines.append("%s\t%d\t%d\t%s\t%s\t%d\t%s\t%d\t%d\t%d\t%d\t%s\t%s" % (c, s, e, ci["type"], genome, ci["num"],
                 "cycle" if ci["cycle"] else "path", ci["ends"], ci["blocks"], ci["dcj"], 1 if ci["near"] else 0, side(frm, True), side(to, False)))
for i, b in enumerate(blocks):
    if i == 0 or blocks[i - 1]["c"] != b["c"]: line(left(i), b["c"], 0, b["cs"], None, b)
    if i + 1 < n and blocks[i + 1]["c"] == b["c"]: line(right(i), b["c"], b["ce"], blocks[i + 1]["cs"], b, blocks[i + 1])
    else: line(right(i), b["c"], b["ce"], csize[b["c"]], b, None)
blockLines = ["%s\t%d\t%d\t%s\t%s\t%d\t%d\t%s" % (b["c"], b["cs"], b["ce"], genome, b["p"], b["ps"], b["pe"], "-" if b["rev"] else "+") for b in blocks]
mine = lambda path, col: [l.rstrip("\n") for l in open(path) if not l.startswith("#") and l.split("\t")[col] == genome]
bad = [w for w, got, want in (("blocks", mine(blocksf, 3), blockLines), ("duplications", mine(dupsf, 4), dupLines),
                              ("rearrangements", mine(rearrf, 4), lines)) if got != want]
print("ok" if not bad else "DIFFERENT " + " ".join(bad))
PYEOF
cat >"$TMP/mutjoins.py" <<'PYEOF'
import sys, collections
table, sizesf, blocksf, ancf, joinsf = sys.argv[1:6]
parent, order = {}, []
for i, line in enumerate(open(table)):
    f = line.rstrip("\n").split("\t")
    if i: parent[f[0]] = f[1]; order.append(f[0])
size = collections.defaultdict(collections.OrderedDict)   # genome -> sequence -> length, in order
for line in open(sizesf):
    g, s, n = line.rstrip("\n").split("\t")
    size[g][s] = int(n)
blocks = collections.defaultdict(list)
for line in open(blocksf):
    if line.startswith("#"): continue
    c, cs, ce, g, p, ps, pe, st = line.rstrip("\n").split("\t")
    blocks[g].append((c, p, int(ps), int(pe), st == "-"))
def joins(g):   # (sequence index, position, block on the right) twice, the lesser first
    bs, sz = blocks[g], size[parent[g]]
    idx = {s: i for i, s in enumerate(sz)}
    first, last = {}, {}
    for i, (c, p, ps, pe, rev) in enumerate(bs):
        if p not in first or ps < bs[first[p]][2]: first[p] = i
        if p not in last or pe > bs[last[p]][3]: last[p] = i
    def half(i, low):
        c, p, ps, pe, rev = bs[i]
        return (idx[p], 0 if first[p] == i else ps, True) if low else (idx[p], sz[p] if last[p] == i else pe, False)
    return set(tuple(sorted((half(i, bs[i][4]), half(i + 1, not bs[i + 1][4]))))
               for i in range(len(bs) - 1) if bs[i][0] == bs[i + 1][0])
kids = collections.defaultdict(list)
for g in order: kids[parent[g]].append(g)
anc, aj = [], []
for P in dict.fromkeys(parent[g] for g in order):
    if len(kids[P]) < 2: continue
    js = [joins(g) for g in kids[P]]
    names = list(size[P])
    atEnd = lambda h: h[1] == (0 if h[2] else size[P][names[h[0]]])
    missed = 0
    for a, b in sorted(set.intersection(*js)):
        m = atEnd(a) and atEnd(b)
        missed += m
        aj.append("%s\t%d\t%d\t%s\t%s\t%s\t%d\t%s\t%s\t%d\t%s" % (names[a[0]], a[1], a[1], "missedJoin" if m else "unsupportedJoin",
                  P, names[a[0]], a[1], "-" if a[2] else "+", names[b[0]], b[1], "+" if b[2] else "-"))
    anc.append("%s\t%s\t%d\t%s\t%d\t%d" % (P, ",".join(kids[P]), len(names), ",".join(str(len(j)) for j in js), missed,
                                       len(set.intersection(*js)) - missed))
got = lambda path: [l.rstrip("\n") for l in open(path)][1:]
print("ok" if got(ancf) == anc and got(joinsf) == aj else "DIFFERENT %d %d" % (len(got(joinsf)), len(aj)))
PYEOF
mancsizes() {   # mancsizes TABLE ALN: every parent's sequence sizes, for mutjoins.py
    for g in $(tail -n +2 "$1" | cut -f2 | sort -u); do "$BIN/hal" stats "$2" --chromSizes "$g" | sed "s/^/$g\t/"; done >"$TMP/manc.sizes"
}
mruns() {   # mruns ALN GENOME: the branch's runs and both genomes' sequences, for the scripts
    "$BIN/hal" stats "$1" --runs "$2" >"$TMP/mr.runs"
    "$BIN/hal" stats "$1" --sequenceStats "$2" >"$TMP/mr.cs"
    "$BIN/hal" stats "$1" --sequenceStats "$("$BIN/hal" stats "$1" --parent "$2")" >"$TMP/mr.ps"
}
# random siblings (mutsim random): the parent's pieces shuffled by random inversions, moves,
# duplications (tandem, dispersed, of part of a piece) and losses, indels anywhere; the
# sibling with a few more
mok=0; mn=0
for mseed in 1 2 3 4 5 6 7 8; do
    mn=$((mn + 1)); M="$TMP/mr$mseed"; rm -rf "$M"
    "$TMP/mutsim" $mseed "$M" "$M.t" random && "$BIN/hal" mutations "$M" --threads 2 --chunk 1500 --events "$M.ev" \
        --substitutions "$M.su" --blocks "$M.bl" --duplications "$M.du" --rearrangements "$M.re" --ancestors "$M.an" \
        --ancestorJoins "$M.aj" >"$M.tab" 2>/dev/null || continue
    "$BIN/hal" columns "$M" "$M.cols" --leafInsertions >/dev/null 2>&1
    mancsizes "$M.tab" "$M"
    mres=""
    for mg in C D; do
        mruns "$M" $mg
        mres="$mres $(python3 "$TMP/mutgraph.py" "$TMP/mr.runs" "$TMP/mr.cs" "$TMP/mr.ps" "$M.bl" "$M.du" "$M.re" $mg) $(python3 "$TMP/mutruns.py" "$TMP/mr.runs" "$TMP/mr.cs" "$TMP/mr.ps" "$M.ev" $mg)"
    done
    [ "$mres $(python3 "$TMP/mutcols.py" "$M.cols" "$M.tab" "$M.su") $(python3 "$TMP/mutjoins.py" "$M.tab" "$TMP/manc.sizes" "$M.bl" "$M.an" "$M.aj")" = " ok ok ok ok ok ok" ] &&
        mok=$((mok + 1))
done
check "$mn random siblings: blocks, duplications, rearrangements, junctions, base counts and the joins both have, as the scripts find them" test $mok -eq $mn
M="$TMP/r7.hdf5"
"$BIN/hal" mutations "$M" --events "$TMP/mr7.ev" --parentEvents "$TMP/mr7.pe" --substitutions "$TMP/mr7.su" \
    --blocks "$TMP/mr7.bl" --duplications "$TMP/mr7.du" --rearrangements "$TMP/mr7.re" --ancestors "$TMP/mr7.an" \
    --ancestorJoins "$TMP/mr7.aj" >"$TMP/mr7.tab" 2>/dev/null
"$BIN/hal" columns "$M" "$TMP/mr7.cols" --leafInsertions >/dev/null 2>&1
check "r7 (halRandGen: duplications everywhere), every branch: aligned, deleted, duplicated bases, copies gained and pairs as hal columns has them" \
    test "$(python3 "$TMP/mutcols.py" "$TMP/mr7.cols" "$TMP/mr7.tab" "$TMP/mr7.su")" = ok
mok=0; mn=0
for mg in $(tail -n +2 "$TMP/mr7.tab" | cut -f1); do
    mn=$((mn + 1))
    mruns "$M" "$mg"
    [ "$(python3 "$TMP/mutruns.py" "$TMP/mr.runs" "$TMP/mr.cs" "$TMP/mr.ps" "$TMP/mr7.ev" "$mg")" = ok ] && mok=$((mok + 1))
done
check "r7, $mn branches: every junction as the runs give it, line for line" test $mok -eq $mn
mancsizes "$TMP/mr7.tab" "$M"
check "r7, $(($(wc -l <"$TMP/mr7.an") - 1)) ancestors: the joins all their children have, as the blocks give them" \
    test "$(python3 "$TMP/mutjoins.py" "$TMP/mr7.tab" "$TMP/manc.sizes" "$TMP/mr7.bl" "$TMP/mr7.an" "$TMP/mr7.aj")" = ok
check "r7: the junctions' inserted bases and the parent's stretches add up to the table's" \
    test "$(awk -F'\t' 'FNR == 1 {f++} f == 1 && FNR > 1 {i[$5] += $12}
                         f == 2 && FNR > 1 {if ($6 == 0) d[$5] += $3 - $2; else {u[$5] += $3 - $2; c[$5] += ($3 - $2) * ($6 - 1)}}
                         f == 3 && FNR > 1 && ($7 != i[$1] + 0 || $8 != d[$1] + 0 || $9 != u[$1] + 0 || $10 != c[$1] + 0) {bad++}
                         END {print bad + 0}' "$TMP/mr7.ev" "$TMP/mr7.pe" "$TMP/mr7.tab")" = 0
check "--threads 3 with small pieces: the same table and files" \
    bash -c "'$BIN/hal' mutations '$M' --threads 3 --chunk 3001 --events '$TMP/mr7t.ev.gz' --parentEvents '$TMP/mr7t.pe' --substitutions '$TMP/mr7t.su' \
                 --blocks '$TMP/mr7t.bl' --duplications '$TMP/mr7t.du' --rearrangements '$TMP/mr7t.re' --ancestors '$TMP/mr7t.an' \
                 --ancestorJoins '$TMP/mr7t.aj' |
             cmp -s - '$TMP/mr7.tab' && gzip -dc '$TMP/mr7t.ev.gz' | cmp -s - '$TMP/mr7.ev' && cmp -s '$TMP/mr7t.pe' '$TMP/mr7.pe' &&
             cmp -s '$TMP/mr7t.su' '$TMP/mr7.su' && cmp -s '$TMP/mr7t.bl' '$TMP/mr7.bl' && cmp -s '$TMP/mr7t.du' '$TMP/mr7.du' &&
             cmp -s '$TMP/mr7t.re' '$TMP/mr7.re' && cmp -s '$TMP/mr7t.an' '$TMP/mr7.an' && cmp -s '$TMP/mr7t.aj' '$TMP/mr7.aj'"
mgs=($(tail -n +2 "$TMP/mr7.tab" | cut -f1))
check "--genomes: those branches' rows, in the alignment's order" \
    cmp <("$BIN/hal" mutations "$M" --genomes "${mgs[4]},${mgs[1]}") <(sed -n "1p;3p;6p" "$TMP/mr7.tab")
check "--ancestors: only ancestors all of whose children's branches are done" \
    test "$("$BIN/hal" mutations "$M" --genomes "${mgs[1]}" --ancestors "$TMP/mr7g.an" >/dev/null && wc -l <"$TMP/mr7g.an")" = 1
refuses "--genomes with the root" "$BIN/hal" mutations "$M" --genomes "$("$BIN/hal" stats "$M" --root)"
refuses "--genomes with a genome not there" "$BIN/hal" mutations "$M" --genomes nonesuch
refuses "--threads 0" "$BIN/hal" mutations "$M" --threads 0

echo "open files (a directory alignment's members share a pool of descriptors):"
# the same output with the open-file limit below two per genome, and with a pool of 2
# on 3 threads (every read waiting on, or opening past, a full pool)
ng=${#genomes[@]}
"$BIN/hal" maf "$A" "$TMP/fd0.maf" --refGenome "$leaf" --threads 3 --chunk 5000 2>/dev/null
"$BIN/hal" maf "$A" "$TMP/fdu0.maf" --universal --leafInsertions --threads 3 --chunk 5000 2>/dev/null
check "$ng genomes (.hgn and .2bit each) under ulimit -n $((ng + 6)): hal maf, --universal, validate as unlimited" \
    bash -c "ulimit -n $((ng + 6)) && '$BIN/hal' maf '$A' '$TMP/fd1.maf' --refGenome '$leaf' --threads 3 --chunk 5000 2>/dev/null && '$BIN/hal' maf '$A' '$TMP/fdu1.maf' --universal --leafInsertions --threads 3 --chunk 5000 2>/dev/null && '$BIN/hal' validate '$A' >/dev/null 2>&1 && cmp -s '$TMP/fd0.maf' '$TMP/fd1.maf' && cmp -s '$TMP/fdu0.maf' '$TMP/fdu1.maf'"
check "a pool of 2 files on 3 threads: hal maf and --universal as unlimited" \
    bash -c "HAL3_MAX_OPEN_FILES=2 '$BIN/hal' maf '$A' '$TMP/fd2.maf' --refGenome '$leaf' --threads 3 --chunk 5000 2>/dev/null && HAL3_MAX_OPEN_FILES=2 '$BIN/hal' maf '$A' '$TMP/fdu2.maf' --universal --leafInsertions --threads 3 --chunk 5000 2>/dev/null && cmp -s '$TMP/fd0.maf' '$TMP/fd2.maf' && cmp -s '$TMP/fdu0.maf' '$TMP/fdu2.maf'"

if [ $fails -eq 0 ]; then echo "ALL PASS (0 failures)"; else echo "FAILURES ($fails)"; fi
exit $((fails > 0))
