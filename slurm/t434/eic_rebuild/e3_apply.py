"""Apply the ENCODE3 re-extension (PI ruling D260) inside the table chain.

D260 recounted 870 uniform histone rows at their ENCODE3 published fragment length into their
own store (`measurements_ext_e3`), with their own extension table (`ext_encode3.tsv`). The chain
regenerates its extension table and its counts store from scratch, so without this step it
would put those rows back to the ENCODE4 length.

merge: the chain's extension table, with every recounted row replaced by its ENCODE3 row.
link:  point each recounted row of the chain's store at its ENCODE3 directory, but only when that
       directory's overlap gate passed against the counts.h5 the measurement holds NOW (sha256
       equal) and its extsize equals the merged table's. Any other recounted row is put on the
       recount list, so the chain recounts it with the merged table. This is what catches a
       measurement whose read set changed after D260 ran (C25M22, reversed by D263).
       The extsize test reads the counts themselves, not only provenance.json: the counts.h5
       in the directory must hash to the sha256 its provenance records, and its own
       `ext_shift` / `ext_extsize` attributes must equal the merged table's row. provenance.json
       alone is a declaration; a directory whose counts.h5 was swapped would pass it.
verify: after the tables are built, every row of ext.tsv must name the shift and extsize its
       counts.h5 (the measurements.tsv `counts_path`) was counted with, read from the h5
       attributes. Exit 1 on any disagreement or any row it cannot read.

    python3 e3_apply.py merge <ext.tsv> <ext_encode3.tsv> <recount.txt> <out ext.tsv>
    python3 e3_apply.py link <merged ext.tsv> <recount.txt> <e3 store> <measurements> \
        <chain store> <need_ext.txt>
    python3 e3_apply.py verify <tables dir>
"""
import csv
import hashlib
import json
import os
import sys


def ids(path):
    return [ln.strip() for ln in open(path) if ln.strip() and not ln.startswith("#")]


def read_tsv(path):
    with open(path) as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        return rd.fieldnames, list(rd)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def merge(ext, e3, recount, out):
    cols, rows = read_tsv(ext)
    e3cols, e3rows = read_tsv(e3)
    if cols != e3cols:
        sys.exit("the chain's extension table and ext_encode3.tsv do not share a column order")
    want = set(ids(recount))
    e3by = {r["measurement_id"]: r for r in e3rows if r["measurement_id"] in want}
    missing = want - set(e3by)
    if missing:
        sys.exit(f"{len(missing)} recounted ids have no row in {e3}, e.g. {sorted(missing)[:3]}")
    n = 0
    with open(out + ".tmp", "w") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            if r["measurement_id"] in e3by:
                r, n = e3by[r["measurement_id"]], n + 1
            w.writerow(r)
    os.replace(out + ".tmp", out)
    print(f"ext table {out}: {n} rows take the ENCODE3 length; "
          f"{len(want) - n} recounted ids are not in this table")


def h5_ext(path):
    """(shift, extsize) as the counter wrote them into the h5 file's attributes."""
    import h5py
    with h5py.File(path, "r") as h:
        return int(h.attrs["ext_shift"]), int(h.attrs["ext_extsize"])


def link(ext, recount, store, meas, chain, need):
    table = {r["measurement_id"]: r for r in read_tsv(ext)[1]}
    extsize = {k: r["extsize"] for k, r in table.items()}
    need_ids = set(ids(need))
    linked, recount_here, absent = [], [], 0
    for mid in ids(recount):
        if mid not in extsize:
            absent += 1
            continue
        dest = os.path.join(chain, mid)
        src = os.path.join(store, mid)
        ok, why = False, ""
        try:
            prov = json.load(open(os.path.join(src, "provenance.json")))
            ref = prov["outputs"]["counts.h5"]["overlap_gate"]["reference_sha256"]
            cur = sha256(os.path.join(meas, mid, "counts.h5"))
            counts = os.path.join(src, "counts.h5")
            own = sha256(counts) == prov["outputs"]["counts.h5"]["sha256"]
            want = (int(table[mid]["shift"]), int(extsize[mid]))
            got = h5_ext(counts)
            ok = (prov.get("gate_passed") is True and ref == cur and own
                  and str(prov["ext"]["extsize"]) == extsize[mid] and got == want)
            why = "" if ok else (f"gate {prov.get('gate_passed')}, reference "
                                 f"{'equal' if ref == cur else 'differs'}, counts.h5 "
                                 f"{'matches' if own else 'DIFFERS FROM'} its provenance, "
                                 f"extsize provenance {prov['ext']['extsize']} / counts.h5 "
                                 f"{got[1]} (shift {got[0]}) vs table {extsize[mid]} "
                                 f"(shift {want[0]})")
        except (OSError, KeyError, ValueError) as e:
            why = f"no usable ENCODE3 directory ({type(e).__name__})"
        if ok:
            if os.path.islink(dest):
                os.unlink(dest)
            if os.path.isdir(dest):
                sys.exit(f"{dest} is a real directory; refusing to replace it")
            os.symlink(src, dest)
            need_ids.discard(mid)
            linked.append(mid)
        else:
            if os.path.islink(dest):
                os.unlink(dest)
            need_ids.add(mid)
            recount_here.append((mid, why))
    with open(need + ".tmp", "w") as fh:
        fh.writelines(m + "\n" for m in sorted(need_ids))
    os.replace(need + ".tmp", need)
    print(f"ENCODE3 store: {len(linked)} rows linked to {store}; {len(recount_here)} recounted "
          f"here; {absent} recounted ids are not in these tables")
    for mid, why in recount_here:
        print(f"  RECOUNT {mid}: {why}")


def verify(tables):
    ext = {r["measurement_id"]: r for r in read_tsv(os.path.join(tables, "ext.tsv"))[1]}
    meas = read_tsv(os.path.join(tables, "measurements.tsv"))[1]
    bad, ok = [], 0
    for r in meas:
        mid, path = r["measurement_id"], r["counts_path"]
        if mid not in ext:
            bad.append(f"{mid}: no row in ext.tsv")
            continue
        try:
            got = h5_ext(path[3:] if path.startswith("h5:") else path)
        except (OSError, KeyError) as e:
            bad.append(f"{mid}: cannot read ext attributes of {path} ({type(e).__name__})")
            continue
        want = (int(ext[mid]["shift"]), int(ext[mid]["extsize"]))
        if got != want:
            bad.append(f"{mid}: ext.tsv shift/extsize {want}, counts.h5 counted at {got}")
        else:
            ok += 1
    for mid in sorted(set(ext) - {r["measurement_id"] for r in meas}):
        bad.append(f"{mid}: in ext.tsv but not in measurements.tsv")
    print(f"ext.tsv vs counts.h5: {ok} rows agree, {len(bad)} do not")
    for b in bad:
        print(f"  MISMATCH {b}")
    if bad:
        sys.exit(1)


if __name__ == "__main__":
    {"merge": merge, "link": link, "verify": verify}[sys.argv[1]](*sys.argv[2:])
