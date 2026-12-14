#!/usr/bin/env bash
export LC_ALL=C          # keep awk output with decimal points
subs="01 02 06 15"  
bins="40"
recons="d1_r5 d0p01_r0p05 d0p1_r0p5 d0p05_r0p25" # regularisation parameters
deriv="../derivatives"
base_n=10                # baseline = last <base_n> volumes; set base_n=0 to use the whole run

while [ $# -gt 0 ]; do
    case "$1" in
        --subs) subs="$2"; shift 2;;
        --bins) bins="$2"; shift 2;;
        --recon) recons="$2"; shift 2;;
        *) echo "unknown option: $1" >&2; exit 2;;
    esac
done

for sub in ${subs}; do
    rdir="${deriv}/sub-${sub}/reg"

    for acq in ${bins}; do
    for recon in ${recons}; do
        # Baseline volumes (1-based, inclusive)
        if (( base_n > 0 )); then
            base_end=${acq}
            base_start=$(( acq - base_n + 1 ))
            (( base_start < 1 )) && base_start=1
        else
            base_start=1; base_end=0     # 0 = up to the last volume (handled in awk)
        fi

        pfx="${rdir}/sub-${sub}_GRE_phase-binned_${recon}_bins-${acq}_bold"  # again, to be adapted for IDEA
        ts="${pfx}_Schaefer_timeseries.txt"
        psc="${pfx}_200Schaefer_psc.txt"
        id="sub-${sub}, bins = ${acq}, recon = ${recon}"

        if [ ! -s "${ts}" ]; then echo "${id}: missing ${ts}; skipped" >&2; continue; fi
        echo "PSC: ${id} (baseline volumes ${base_start}-${base_end})"

        awk -v b0="${base_start}" -v b1="${base_end}" '
            NF && $1 !~ /^#/ { n_rows++; for (j = 1; j <= NF; j++) x[n_rows, j] = $j; nf = NF }
            END {
                if (b1 == 0 || b1 > n_rows) b1 = n_rows
                if (b0 < 1) b0 = 1
                if (b0 > b1) { print "error: empty baseline window " b0 "-" b1 > "/dev/stderr"; exit 1 }
                for (j = 1; j <= nf; j++) {
                    s = 0; n = 0
                    for (i = b0; i <= b1; i++) { s += x[i, j]; n++ }
                    m[j] = s / n
                }
                for (i = 1; i <= n_rows; i++) {
                    line = ""
                    for (j = 1; j <= nf; j++) {
                        v = (m[j] == 0) ? "nan" : sprintf("%.6f", 100 * (x[i, j] - m[j]) / m[j])
                        line = line (j > 1 ? " " : "") v
                    }
                    print line
                }
            }' "${ts}" > "${psc}.tmp" && mv -f "${psc}.tmp" "${psc}" || { rm -f "${psc}.tmp"; echo "  FAILED" >&2; }
    done
    done
done
