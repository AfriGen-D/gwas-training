# Build a PLINK 2 phenotype or covariate file for the samples in a .fam file.
#
#   awk -f match_samples.awk -v table=FILE [-v cols=A,B] [-v pheno=1] \
#       [-v pcfile=FILE -v npcs=4] samples.fam > out.txt
#
# Samples are matched on the exact IID. Columns are picked by name (or by
# column number / range, e.g. 3-4); without "cols" every column from the third
# on is used. With pheno=1 a case/control column coded 0/1 is rewritten to
# PLINK's 1 = control, 2 = case. npcs appends principal components.

function fail(msg) { print "ERROR: " msg > "/dev/stderr"; failed = 1; exit 1 }

function lookup(map, id,    n, half) {
    if (id in map) return id
    # plink's --double-id writes SAMPLE as SAMPLE_SAMPLE
    n = length(id)
    if (n % 2 == 1) {
        half = substr(id, 1, (n - 1) / 2)
        if (id == half "_" half && half in map) return half
    }
    return ""
}

BEGIN {
    if (table != "") {
        if ((getline line < table) <= 0) fail("cannot read " table)
        sub(/\r$/, "", line); sub(/^#/, "", line)
        ncol = split(line, name)
        if (cols == "") {
            for (i = 3; i <= ncol; i++) pick[++npick] = i
        } else {
            nwant = split(cols, want, ",")
            for (w = 1; w <= nwant; w++) {
                found = 0
                for (i = 3; i <= ncol; i++)
                    if (name[i] == want[w]) { pick[++npick] = i; found = 1 }
                if (!found && want[w] ~ /^[0-9]+(-[0-9]+)?$/) {
                    split(want[w] "-" want[w], range, "-")
                    if (want[w] ~ /-/) split(want[w], range, "-")
                    for (i = range[1]; i <= range[2]; i++)
                        if (i >= 3 && i <= ncol) { pick[++npick] = i; found = 1 }
                }
                if (!found) {
                    have = ""
                    for (i = 3; i <= ncol; i++) have = have " " name[i]
                    fail("column '" want[w] "' is not in " table ". Columns there:" have)
                }
            }
        }
        while ((getline line < table) > 0) {
            sub(/\r$/, "", line)
            if (split(line, f) < 2) continue
            row[f[2]] = line
            if (example == "") example = f[2]
        }
    }
    if (npcs > 0) {
        if ((getline line < pcfile) <= 0) fail("cannot read " pcfile)
        sub(/^#/, "", line)
        n = split(line, h)
        for (i = 1; i <= n; i++) {
            if (h[i] == "IID") iidcol = i
            if (h[i] == "PC1") pc1 = i
        }
        if (!iidcol || !pc1) fail("no IID/PC1 columns in " pcfile)
        if (npcs > n - pc1 + 1) npcs = n - pc1 + 1
        while ((getline line < pcfile) > 0) {
            split(line, f)
            values = ""
            for (i = 0; i < npcs; i++) values = values " " f[pc1 + i]
            pcs[f[iidcol]] = values
        }
    }
}

{
    total++
    if (first == "") first = $2
    id = $2
    if (table != "") {
        id = lookup(row, $2)
        if (id == "") next
    }
    if (npcs > 0 && !($2 in pcs)) next
    kept++
    out_fid[kept] = $1; out_iid[kept] = $2
    split(row[id], f)
    for (p = 1; p <= npick; p++) {
        v = f[pick[p]]
        out[kept, p] = (v == "" || v == "-9") ? "NA" : v
    }
}

END {
    if (failed) exit 1
    if (!kept) fail("No sample IDs from the VCF (e.g. '" first "') matched any in the phenotype or covariate file (e.g. '" example "').")

    # Recode 0/1 case/control: PLINK would read 0 as missing and 1 as control
    if (pheno) {
        for (p = 1; p <= npick; p++) {
            zero = one = other = 0
            for (i = 1; i <= kept; i++) {
                v = out[i, p]
                if (v == "NA") continue
                if (v == "0") zero++; else if (v == "1") one++; else other++
            }
            if (zero && one && !other) {
                for (i = 1; i <= kept; i++)
                    if (out[i, p] != "NA") out[i, p] = out[i, p] + 1
                print "Recoded " name[pick[p]] " from 0/1 to 1 = control, 2 = case (" zero " controls, " one " cases)" > "/dev/stderr"
            }
        }
    }

    header = "#FID\tIID"
    for (p = 1; p <= npick; p++) header = header "\t" name[pick[p]]
    for (i = 1; i <= npcs; i++) header = header "\tGenPC" i
    print header
    for (i = 1; i <= kept; i++) {
        line = out_fid[i] "\t" out_iid[i]
        for (p = 1; p <= npick; p++) line = line "\t" out[i, p]
        if (npcs > 0) {
            m = split(pcs[out_iid[i]], f)
            for (j = 1; j <= m; j++) line = line "\t" f[j]
        }
        print line
    }
    print "Matched " kept + 0 " of " total " samples" > "/dev/stderr"
}
